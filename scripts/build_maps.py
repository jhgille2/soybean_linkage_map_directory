"""Harmonise the raw sources in data/raw/ into the tables under data/maps/ and data/markers/.

Outputs
  data/markers/marker_positions.tsv.gz   one row per marker: positions on Wm82 gnm1/2/4/5/6
  data/maps/markers.tsv.gz               one row per marker per map (all maps, common columns)
  data/maps/maps.tsv                     one row per map: provenance, licence, counts
  data/crossovers/ma2023_breakpoints.tsv.gz  crossover breakpoints per RIL (Ma et al. 2023)
  data/crossovers/ma2023_lines.tsv       breakpoints per RIL per chromosome
  data/reference/chromosomes.tsv         chromosome lengths per assembly + classical LG names
  data/reference/heterochromatin_song2016.tsv  Song et al. 2016 Table 4 (Wm82.a2.v1)
  data/reference/hotspots_mcconaughy2023.tsv   recombination hotspots (G3 2023 Table S1)
  data/reference/genome_windows_100kb.tsv.gz   N / repeat (soft-masked) / GC per 100 kb

    python scripts/build_maps.py
"""
from __future__ import annotations

import gzip
import re
from collections import defaultdict

import numpy as np
import pandas as pd

from common import (ASSEMBLIES, CHROM_TO_LG, CHROMS, CONFIG, DATA, RAW, lift, load_yaml,
                    norm_chrom, write_tsv)

ASMS = list(ASSEMBLIES)
SHORT = {a: a.split(".")[1] for a in ASMS}           # Wm82.gnm2 -> gnm2
MARKER_SETS = ["consensus40", "1536_USLP1", "SoySNP50K", "SoySNP6K", "SoySSR", "BARCSOYSSR"]


# ----------------------------------------------------------------------------- reference

def chromosome_table() -> pd.DataFrame:
    rows = []
    for asm in ASMS:
        f = RAW / "genome_profiles" / f"{asm}.chromosome_lengths.tsv"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t")
        d["chromosome"] = d.seqid.map(norm_chrom)
        rows.append(d)
    d = pd.concat(rows)
    out = d.pivot(index="chromosome", columns="assembly", values="length_bp")
    out.columns = [f"length_{SHORT[c]}" for c in out.columns]
    # Wm82.a2.v1 lengths are also the chromosome ends in Ma et al. 2023 Table S3
    if "length_gnm2" not in out:
        ma = pd.read_excel(RAW / "ma2023_600k" / "PBI-21-606-s001.xlsx", header=1)
        ma["chromosome"] = ma["Chr."].map(norm_chrom)
        out["length_gnm2"] = ma.groupby("chromosome")["Enda"].max().astype(int)
    out = out[[f"length_{SHORT[a]}" for a in ASMS if f"length_{SHORT[a]}" in out]]
    out.insert(0, "classical_lg", [CHROM_TO_LG[c] for c in out.index])
    out = out.reset_index()
    rep = d.assign(rep=d.softmasked_bp / (d.length_bp - d.n_bp)).pivot(
        index="chromosome", columns="assembly", values="rep")
    for a in rep.columns:
        out[f"repeat_frac_{SHORT[a]}"] = out.chromosome.map(rep[a]).round(4)
    return out


def genome_windows() -> pd.DataFrame:
    parts = []
    for asm in ASMS:
        f = RAW / "genome_profiles" / f"{asm}.windows_100kb.tsv.gz"
        if f.exists():
            parts.append(pd.read_csv(f, sep="\t"))
    d = pd.concat(parts)
    d.insert(1, "chromosome", d.seqid.map(norm_chrom))
    acgt = (d.end - d.start - d.n_bp).clip(lower=1)
    d["repeat_frac"] = (d.softmasked_bp / acgt).round(4)
    d["gc_frac"] = (d.gc_bp / acgt).round(4)
    return d.drop(columns=["seqid"])


def heterochromatin_table() -> pd.DataFrame:
    """Song et al. 2016 Table 4 (Wm82.a2.v1), parsed from the article XML."""
    x = (RAW / "song2016" / "PMC4704267.fulltext.xml").read_text()
    t = re.search(r'<table-wrap [^>]*id="Tab4".*?</table-wrap>', x, re.S).group(0)
    rows = []
    for r in re.findall(r"<tr>(.*?)</tr>", t, re.S):
        cells = [re.sub("<[^>]+>", "", c).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S)]
        if cells and re.match(r"Chr\d+", cells[0]):
            lo, hi = (float(v) for v in cells[1].split("-"))
            rows.append({"chromosome": norm_chrom(cells[0]), "assembly": "Wm82.gnm2",
                         "heterochromatin_start_bp": int(lo * 1e6), "heterochromatin_end_bp": int(hi * 1e6),
                         "source": "Song et al. 2016 BMC Genomics 17:33, Table 4"})
    return pd.DataFrame(rows)


def hotspot_table() -> pd.DataFrame:
    d = pd.read_excel(RAW / "hotspots_g3_2023_figshare" / "Table S1.xlsx")
    d.columns = ["chromosome", "hotspot_snp", "pos_gnm2", "chromatin", "rate_cM_per_Mb",
                 "left_pos_gnm2", "right_pos_gnm2", "size_bp", "size_kb", "population", "common_hotspot"]
    d["chromosome"] = d.chromosome.map(norm_chrom)
    d["chromatin"] = d.chromatin.map({"E": "euchromatin", "H": "heterochromatin"}).fillna(d.chromatin)
    d["population"] = d.population.map({"WE": "Song2016_EW", "WP": "Song2016_WP"}).fillna(d.population)
    d["common_hotspot"] = d.common_hotspot.notna().map({True: "yes", False: ""})
    return d.drop(columns=["size_kb"])


# ----------------------------------------------------------------------------- markers

def parse_gff(path) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            rows.append((f[0], int(f[3]), int(f[4]), attrs.get("Name", ""), attrs.get("alias", ""),
                         attrs.get("genetic_location", ""), attrs.get("map", "")))
    return pd.DataFrame(rows, columns=["seqid", "start", "end", "name", "alias", "genetic_location", "map"])


def marker_positions() -> tuple[pd.DataFrame, dict]:
    """Marker -> chromosome/position on every assembly, from the SoyBase marker GFF3s."""
    recs: dict[str, dict] = defaultdict(dict)
    aliases: dict[str, set] = defaultdict(set)
    sets: dict[str, set] = defaultdict(set)
    gff_cache = {}
    for d in sorted((RAW / "lis_markers").iterdir()):
        if not d.is_dir():
            continue
        m = re.match(r"Wm82\.(gnm\d)\.mrk\.(.+)$", d.name)
        gnm, mset = m.group(1), m.group(2)
        gff = next(d.glob("*.gff3.gz"))
        g = parse_gff(gff)
        gff_cache[(gnm, mset)] = g
        for row in g.itertuples(index=False):
            name = row.name
            sets[name].add(mset)
            if row.alias:
                for a in row.alias.split(","):
                    aliases[name].add(a)
            r = recs[name]
            chrom = norm_chrom(row.seqid.split(".")[-1]) or row.seqid.split(".")[-1]
            # SSRs: use the start coordinate; SNPs: start == end
            if f"chrom_{gnm}" not in r:
                r[f"chrom_{gnm}"] = chrom
                r[f"pos_{gnm}"] = row.start
    # Song et al. 2016 Table S1: ss id <-> BARC_1.01 SNP id, a1/a2 positions for all 60,800 SNPs
    s1 = pd.read_excel(RAW / "song2016" / "12864_2015_2344_MOESM1_ESM.xls", header=1)
    for row in s1.itertuples(index=False):
        ss = f"ss{int(row[0])}"
        aliases[ss].add(str(row[1]))
        sets[ss].add("SoySNP50K")
        r = recs[ss]
        if "chrom_gnm1" not in r:
            r["chrom_gnm1"], r["pos_gnm1"] = norm_chrom(row[2]) or row[2], int(row[3])
        if "chrom_gnm2" not in r and pd.notna(row[5]):
            r["chrom_gnm2"], r["pos_gnm2"] = norm_chrom(str(row[4]).strip()) or str(row[4]).strip(), int(row[5])
    rows = []
    for name, r in recs.items():
        mtype = "SSR" if re.match(r"(Sat|Satt|Sct|Sctt|BARCSOYSSR|SOYGPATR|SOY|SOYHSP|AW|AI|BE|CA)", name, re.I) \
            and "SoySNP50K" not in sets[name] else "SNP"
        if sets[name] & {"SoySSR", "BARCSOYSSR"}:
            mtype = "SSR"
        rows.append({"marker": name, "aliases": ";".join(sorted(aliases[name] - {name})),
                     "marker_type": mtype, "marker_sets": ";".join(s for s in MARKER_SETS if s in sets[name]),
                     **{k: r.get(k) for a in ASMS for k in (f"chrom_{SHORT[a]}", f"pos_{SHORT[a]}")}})
    df = pd.DataFrame(rows)
    for a in ASMS:
        df[f"pos_{SHORT[a]}"] = df[f"pos_{SHORT[a]}"].astype("Int64")
    df = df.sort_values(["chrom_gnm2", "pos_gnm2", "marker"], na_position="last").reset_index(drop=True)
    return df, gff_cache


def build_lookup(pos: pd.DataFrame) -> dict[str, int]:
    """lower-case marker name or alias -> row index in marker_positions."""
    lk: dict[str, int] = {}
    for i, (m, al) in enumerate(zip(pos.marker, pos.aliases)):
        lk.setdefault(m.lower(), i)
    for i, (m, al) in enumerate(zip(pos.marker, pos.aliases)):
        for a in (al.split(";") if isinstance(al, str) and al else []):
            lk.setdefault(a.lower(), i)
    return lk


def attach_positions(df: pd.DataFrame, pos: pd.DataFrame, lk: dict) -> pd.DataFrame:
    """Add pos_<gnm> for markers whose physical chromosome matches the map's chromosome."""
    def find(name: str):
        n = name.lower()
        if n in lk:
            return lk[n]
        n2 = re.sub(r"_\d+$", "", n)            # LIS RFLP names like A053_2 (locus copy suffix)
        return lk.get(n2) if n2 != n and n2.startswith(("sat", "sct", "soy")) else None
    idx = [find(str(m)) for m in df.marker]
    df["anchored_marker"] = [pos.marker.iat[i] if i is not None else "" for i in idx]
    for a in ASMS:
        g = SHORT[a]
        ch = np.array([pos[f"chrom_{g}"].iat[i] if i is not None else None for i in idx], object)
        p = np.array([pos[f"pos_{g}"].iat[i] if i is not None else pd.NA for i in idx], object)
        ok = ch == df.chromosome.to_numpy()
        df[f"pos_{g}"] = pd.array(np.where(ok, p, pd.NA), dtype="Int64")
    on = df[[f"pos_{SHORT[a]}" for a in ASMS]].notna().any(axis=1)
    df["anchor_status"] = np.where(on, "anchored", np.where(df.anchored_marker != "", "other_chromosome", "unanchored"))
    return df


# ----------------------------------------------------------------------------- maps

def lg_name_to_chrom(lg: str):
    """'A1', 'D1a+Q', 'A2.1', 'A1_1997', 'C2-2' -> chromosome (None for 'D1', 'U10a', 'L1' ...)."""
    c = norm_chrom(lg)
    if c:
        return c
    base = re.split(r"[+._ -]", lg)[0]
    return norm_chrom(base)


def lis_map(map_id: str, meta: dict, pos: pd.DataFrame, lk: dict) -> pd.DataFrame:
    d = RAW / "lis_maps" / meta["lis_collection"]
    lg = pd.read_csv(next(d.glob("*.lg.tsv.gz")), sep="\t")
    lg = lg.rename(columns={lg.columns[0]: "linkage_group", lg.columns[1]: "length"})
    mk = pd.read_csv(next(d.glob("*.mrk.tsv.gz")), sep="\t")
    mk.columns = ["marker", "linkage_group", "cM"]
    mk["linkage_group"] = mk.linkage_group.str.replace(f"^{re.escape(map_id)}_", "", regex=True)
    lg["linkage_group"] = lg.linkage_group.str.replace(f"^{re.escape(map_id)}_", "", regex=True)
    given = dict(zip(lg.linkage_group, lg["chromosome"])) if "chromosome" in lg else {}
    # chromosome of each linkage group: data-store column, else its classical name, else the
    # chromosome holding >= 70% (and >= 3) of its sequence-anchored markers
    gnm2 = mk.marker.astype(str).str.lower().map(lambda n: pos.chrom_gnm2.iat[lk[n]] if n in lk else None)
    chrom = {}
    for name, g in mk.assign(c=gnm2).groupby("linkage_group"):
        c = norm_chrom(given.get(name))
        if c is None and meta.get("lg_naming") != "nonclassical":
            c = lg_name_to_chrom(name)
        if c is None:
            v = g.c.dropna()
            v = v[v.isin(CHROMS)]
            if len(v) >= 3 and v.value_counts(normalize=True).iloc[0] >= 0.7:
                c = v.value_counts().index[0]
        chrom[name] = c
    mk["chromosome"] = mk.linkage_group.map(chrom)
    mk["marker_type"] = ""
    # drop isolated positions > 100 cM beyond the rest of their linkage group (data-store
    # errors, e.g. a 'Gm13:37520547' pseudo-marker at 1028 cM in GmComposite2003 F)
    bad = pd.Series(False, index=mk.index)
    for _, g in mk.groupby("linkage_group"):
        v = g.cM.sort_values()
        while len(v) > 1 and v.iloc[-1] - v.iloc[-2] > 100:
            bad[v.index[-1]] = True
            v = v.iloc[:-1]
    for r in mk[bad].itertuples():
        print(f"  {map_id}: dropped {r.marker} at {r.cM} cM (isolated outlier on {r.linkage_group})")
    return mk[~bad].copy()


def consensus40_map(gff: pd.DataFrame) -> pd.DataFrame:
    g = gff[gff.genetic_location != ""].copy()
    loc = g.genetic_location.str.extract(r"^(?P<chrom>[^:]+):(?P<cM>[-\d.]+)cM")
    lg = g["map"].str.split(":").str[-1]
    return pd.DataFrame({"marker": g.name, "linkage_group": lg, "cM": loc.cM.astype(float),
                         "chromosome": loc.chrom.map(norm_chrom),
                         "marker_type": np.where(g.name.str.match(r"(?i)sat|sct|soy"), "SSR", "SNP")})


def song2016_maps() -> dict[str, pd.DataFrame]:
    s1 = pd.read_excel(RAW / "song2016" / "12864_2015_2344_MOESM1_ESM.xls", header=1)
    s1.columns = [c.strip() for c in s1.columns]
    out = {}
    for mid, lgc, cmc in (("Song2016_WP", "WP Linkage Group", "WP linkage position"),
                          ("Song2016_EW", "EW Linkage Group", "EW linkage position")):
        d = s1[s1[lgc].notna()]
        out[mid] = pd.DataFrame({"marker": "ss" + d["ss ID"].astype(int).astype(str),
                                 "linkage_group": d[lgc].astype(int).astype(str),
                                 "cM": d[cmc].astype(float),
                                 "chromosome": d[lgc].astype(int).map(lambda i: f"Gm{i:02d}"),
                                 "marker_type": "SNP"})
    return out


# ----------------------------------------------------------------------------- Ma et al. 2023

def ma2023(cfg: dict, chroms: pd.DataFrame, pos: pd.DataFrame) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    """Crossover breakpoints from per-RIL genotype blocks, and a cM grid per population."""
    m = pd.read_excel(RAW / "ma2023_600k" / "PBI-21-606-s001.xlsx", header=1)
    m = m[m["Chr."].notna()].copy()
    m.columns = ["population", "chr", "start", "end", "length", "genotype", "line"]
    m["chromosome"] = m["chr"].map(norm_chrom)
    names = {v["population"]: k for k, v in cfg["populations"].items()}
    m["map_id"] = m.population.str.replace("×", "x").str.strip().map(names)
    assert m.map_id.notna().all(), set(m.population[m.map_id.isna()])
    t = cfg["generations_selfed"]
    expansion = 2 * (1 - 0.5 ** t)
    # Artefact segments: an interior block (< 2 Mb) flanked by the same genotype on both sides whose exact
    # boundaries recur in >= 10% of a population's lines. Real double crossovers never share both
    # flanking marker intervals across that many lines; these are allele-coding or assembly
    # problems (e.g. Gm04 11.30-11.88 Mb is flipped in every line of several populations). Such
    # blocks are treated as missing, so a real crossover there falls into the surrounding interval.
    m = m[m.genotype != "U"].sort_values(["map_id", "line", "chromosome", "start"]).reset_index(drop=True)
    prev = m.groupby(["map_id", "line", "chromosome"]).genotype.shift(1)
    nxt = m.groupby(["map_id", "line", "chromosome"]).genotype.shift(-1)
    interior = (prev == nxt) & prev.notna() & (m.genotype != prev)
    nlines = m.groupby("map_id").line.nunique()
    cnt = m[interior].groupby(["map_id", "chromosome", "start", "end"]).line.nunique().reset_index(name="n_lines")
    cnt["frac_lines"] = cnt.n_lines / cnt.map_id.map(nlines)
    art = cnt[(cnt.frac_lines >= 0.10) & (cnt.end - cnt.start < 2_000_000)].copy()
    key = set(zip(art.map_id, art.chromosome, art.start, art.end))
    drop = [k in key for k in zip(m.map_id, m.chromosome, m.start, m.end)]
    m = m[~np.array(drop)]
    art = art.rename(columns={"start": "start_bp_gnm2", "end": "end_bp_gnm2"})
    art["start_bp_gnm2"] = art.start_bp_gnm2.astype(int); art["end_bp_gnm2"] = art.end_bp_gnm2.astype(int)
    art["frac_lines"] = art.frac_lines.round(3)
    write_tsv(art, DATA / "crossovers" / "ma2023_artefact_segments.tsv")
    bps, lines = [], []
    for (mid, line, ch), g in m.groupby(["map_id", "line", "chromosome"], sort=False):
        g = g.sort_values("start")
        if g.empty:
            continue
        # merge runs of equal genotype
        geno, st, en = g.genotype.to_numpy(), g.start.to_numpy(), g.end.to_numpy()
        n = 0.0
        for i in range(1, len(geno)):
            if geno[i] == geno[i - 1]:
                continue
            w = 1.0 if {geno[i], geno[i - 1]} == {"A", "B"} else 0.5
            bps.append((mid, line, ch, int(en[i - 1]), int(st[i]), geno[i - 1], geno[i], w))
            n += w
        lines.append((mid, line, ch, n, int(g.start.min()), int(g.end.max())))
    bp = pd.DataFrame(bps, columns=["map_id", "line", "chromosome", "left_bp_gnm2", "right_bp_gnm2",
                                    "genotype_left", "genotype_right", "weight"])
    bp["mid_bp_gnm2"] = ((bp.left_bp_gnm2 + bp.right_bp_gnm2) // 2).astype(int)
    ln = pd.DataFrame(lines, columns=["map_id", "line", "chromosome", "breakpoints", "first_bp", "last_bp"])
    # cM grid: cumulative breakpoints / (lines with data x expansion), every 250 kb
    grids = {}
    clen = dict(zip(chroms.chromosome, chroms.length_gnm2))
    for mid, g in bp.groupby("map_id"):
        rows = []
        for ch in CHROMS:
            nlines = ln[(ln.map_id == mid) & (ln.chromosome == ch)].line.nunique()
            if nlines == 0:
                continue
            x = np.arange(0, clen[ch] + 250_000, 250_000)
            x[-1] = min(x[-1], clen[ch])
            gg = g[g.chromosome == ch].sort_values("mid_bp_gnm2")
            cum = np.concatenate([[0], np.cumsum(gg.weight.to_numpy())])
            k = np.searchsorted(gg.mid_bp_gnm2.to_numpy(), x, side="right")
            cm = 100 * cum[k] / (nlines * expansion)
            for xi, ci in zip(x, cm):
                rows.append({"marker": f"{ch}_{int(xi):09d}", "linkage_group": ch, "cM": round(float(ci), 4),
                             "chromosome": ch, "marker_type": "grid", "pos_gnm2": int(xi)})
        grids[mid] = pd.DataFrame(rows)
    bp = bp[["map_id", "line", "chromosome", "left_bp_gnm2", "right_bp_gnm2", "mid_bp_gnm2",
             "genotype_left", "genotype_right", "weight"]]
    return grids, bp, ln


def lift_grid(df: pd.DataFrame, pos: pd.DataFrame) -> pd.DataFrame:
    """Lift gnm2 grid positions to the other assemblies via collinear SoySNP50K anchors."""
    for a in ASMS:
        g = SHORT[a]
        if g == "gnm2":
            continue
        out = np.full(len(df), np.nan)
        for ch in CHROMS:
            anc = pos[(pos.chrom_gnm2 == ch) & (pos[f"chrom_{g}"] == ch) & pos.pos_gnm2.notna()
                      & pos[f"pos_{g}"].notna() & pos.marker_sets.str.contains("SoySNP50K")]
            if len(anc) < 10:
                continue
            src, dst = anc.pos_gnm2.astype(float).to_numpy(), anc[f"pos_{g}"].astype(float).to_numpy()
            # keep the collinear majority (drop anchors that break monotonicity, either orientation)
            o = np.argsort(src); src, dst = src[o], dst[o]
            if np.corrcoef(src, dst)[0, 1] < 0:
                continue
            from common import pava
            keep = np.abs(dst - pava(dst)) < 2e5
            sel = (df.chromosome == ch).to_numpy()
            out[sel] = lift(df.pos_gnm2.to_numpy(float)[sel], src[keep], dst[keep])
        df[f"pos_{g}"] = pd.array(np.round(out), dtype="Int64")
    return df


# ----------------------------------------------------------------------------- main

COLS = ["map_id", "linkage_group", "chromosome", "marker", "marker_type", "cM", "anchored_marker",
        "anchor_status"] + [f"pos_{SHORT[a]}" for a in ASMS]


def main() -> None:
    cfg = load_yaml(CONFIG / "maps.yaml")
    print("reference tables")
    chroms = chromosome_table()
    write_tsv(chroms, DATA / "reference" / "chromosomes.tsv")
    write_tsv(genome_windows(), DATA / "reference" / "genome_windows_100kb.tsv.gz")
    write_tsv(heterochromatin_table(), DATA / "reference" / "heterochromatin_song2016.tsv")
    write_tsv(hotspot_table(), DATA / "reference" / "hotspots_mcconaughy2023.tsv")

    print("marker positions")
    pos, gffs = marker_positions()
    write_tsv(pos, DATA / "markers" / "marker_positions.tsv.gz")
    lk = build_lookup(pos)

    print("maps")
    maps: dict[str, pd.DataFrame] = {}
    for mid, meta in cfg["maps"].items():
        if meta["source_id"] == "lis_maps":
            maps[mid] = lis_map(mid, meta, pos, lk)
    maps["GmConsensus40"] = consensus40_map(gffs[("gnm2", "consensus40")])
    maps.update(song2016_maps())
    for mid, df in maps.items():
        df.insert(0, "map_id", mid)
        maps[mid] = attach_positions(df, pos, lk)
    grids, bp, ln = ma2023(cfg["ma2023"], chroms, pos)
    for mid, df in grids.items():
        df.insert(0, "map_id", mid)
        df["anchored_marker"] = ""
        df["anchor_status"] = "grid"
        maps[mid] = lift_grid(df, pos)
    write_tsv(bp, DATA / "crossovers" / "ma2023_breakpoints.tsv.gz")
    write_tsv(ln, DATA / "crossovers" / "ma2023_lines.tsv")

    allm = pd.concat([m[COLS] for m in maps.values()], ignore_index=True)
    allm = allm.sort_values(["map_id", "chromosome", "linkage_group", "cM", "marker"], kind="stable")
    write_tsv(allm, DATA / "maps" / "markers.tsv.gz")

    # map catalogue
    rows = []
    ma = cfg["ma2023"]
    for mid, df in maps.items():
        meta = dict(cfg["maps"].get(mid) or {**{k: v for k, v in ma.items() if k != "populations"},
                                             **ma["populations"][mid]})
        if mid in ln.map_id.values:
            meta["n_individuals"] = int(ln[ln.map_id == mid].line.nunique())
        n_lg = df.linkage_group.nunique()
        lgl = df.groupby("linkage_group").cM.agg(lambda s: s.max() - s.min())
        rows.append({
            "map_id": mid, "map_type": meta.get("map_type", ""), "population": meta.get("population", ""),
            "species_cross": meta.get("species_cross", ""), "population_type": meta.get("population_type", ""),
            "n_individuals": meta.get("n_individuals", ""), "marker_system": meta.get("marker_system", ""),
            "mapping_function": meta.get("mapping_function", ""),
            "n_markers": int((df.marker_type != "grid").sum()) if (df.marker_type != "grid").any() else 0,
            "n_linkage_groups": n_lg, "n_chromosomes": df.chromosome.nunique(),
            "total_cM": round(float(lgl.sum()), 2),
            "n_anchored": int((df.anchor_status == "anchored").sum()),
            "in_consensus": meta.get("in_consensus", "no"),
            "publication": meta.get("publication", ""), "doi": meta.get("doi", ""),
            "licence": meta.get("licence", ""), "source_id": meta.get("source_id", ""),
            "lis_collection": meta.get("lis_collection", ""),
            "coordinate_source": meta.get("coordinate_source", ""), "notes": meta.get("notes", ""),
        })
    cat = pd.DataFrame(rows)
    order = {"population": 1, "composite": 0, "crossover_estimate": 2}
    cat = cat.sort_values(["in_consensus", "map_type", "map_id"], key=lambda s: s.map(order) if s.name == "map_type" else s,
                          ascending=[False, True, True])
    write_tsv(cat, DATA / "maps" / "maps.tsv")


if __name__ == "__main__":
    main()
