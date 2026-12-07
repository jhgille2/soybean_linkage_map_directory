"""Derived tables built from data/maps/ (run scripts/build_maps.py first).

Outputs (data/derived/)
  map_chromosome_summary.tsv      per map x linkage group: length, markers, spacing, gaps, cM/Mb, order QC
  map_summary.tsv                 per map: totals across linkage groups
  gaps.tsv                        every interval >= 5 cM between adjacent marker positions
  chromosome_cM_by_map.tsv        chromosome lengths (cM) in every high-density map, side by side
  marey_knots_gnm2.tsv.gz         monotone genetic-vs-physical fit per consensus map x chromosome
  consensus_map.tsv.gz            every marker from every map placed on the physical-anchored consensus
  recombination_windows_<asm>_1Mb.tsv     consensus recombination rate in 1-Mb windows (+ genome context)
  recombination_windows_<asm>_100kb.tsv.gz   same at 100 kb
  recombination_windows_by_map_gnm2_1Mb.tsv.gz  per-map rates in 1-Mb windows (population differences)
  chromosome_recombination_summary.tsv   per chromosome: cM, cM/Mb, crossovers per meiosis, suppressed region
  ma2023_crossover_summary.tsv    breakpoints per RIL and crossovers per meiosis, per population x chromosome
  simulation/genetic_map_<asm>.tsv     HapMap-style map (chrom, pos, rate, cM) at 100 kb, for simulators
  simulation/soysnp50k_consensus_cM.tsv.gz  SoySNP50K / SoySNP6K markers with consensus cM

    python scripts/build_derived.py
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import (ASSEMBLIES, CHROMS, CONFIG, DATA, PRIMARY_ASSEMBLY, fit_marey, lift, load_yaml,
                    marey_eval, pava, write_tsv)

OUT = DATA / "derived"
SHORT = {a: a.split(".")[1] for a in ASSEMBLIES}
GAP_MIN = 5.0
SUPPRESSED_FRAC = 0.25      # window rate < 25% of the chromosome mean = recombination-suppressed


def load() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    mk = pd.read_csv(DATA / "maps" / "markers.tsv.gz", sep="\t", dtype={"linkage_group": str}, low_memory=False)
    maps = pd.read_csv(DATA / "maps" / "maps.tsv", sep="\t")
    chroms = pd.read_csv(DATA / "reference" / "chromosomes.tsv", sep="\t")
    return mk, maps, chroms


# ----------------------------------------------------------------------------- per-map summaries

def map_summaries(mk: pd.DataFrame, maps: pd.DataFrame):
    rows, gaps = [], []
    real = mk[mk.marker_type != "grid"]
    for (mid, lg), g in real.groupby(["map_id", "linkage_group"], sort=False):
        g = g.sort_values("cM")
        cm = g.cM.to_numpy()
        upos = np.unique(np.round(cm, 3))
        d = np.diff(upos)
        anc = g[g.pos_gnm2.notna()]
        span = (anc.pos_gnm2.max() - anc.pos_gnm2.min()) / 1e6 if len(anc) >= 2 else np.nan
        rho = anc.pos_gnm2.corr(anc.cM, method="spearman") if len(anc) >= 5 else np.nan
        length = cm.max() - cm.min()
        rows.append({
            "map_id": mid, "linkage_group": lg, "chromosome": g.chromosome.iat[0] if g.chromosome.notna().any() else "",
            "n_markers": len(g), "n_unique_positions": len(upos), "start_cM": cm.min(), "end_cM": cm.max(),
            "length_cM": round(length, 3),
            "mean_spacing_cM": round(d.mean(), 3) if len(d) else np.nan,
            "median_spacing_cM": round(float(np.median(d)), 3) if len(d) else np.nan,
            "max_gap_cM": round(d.max(), 3) if len(d) else np.nan,
            "n_gaps_ge5cM": int((d >= 5).sum()), "n_gaps_ge10cM": int((d >= 10).sum()),
            "markers_per_cM": round(len(g) / length, 3) if length > 0 else np.nan,
            "n_anchored_gnm2": len(anc),
            "anchored_span_Mb_gnm2": round(span, 3) if span == span else np.nan,
            "cM_per_Mb": round(length / span, 3) if span and span > 1 and len(anc) >= 10 else np.nan,
            "spearman_cM_vs_gnm2": round(abs(rho), 4) if rho == rho else np.nan,
        })
        if len(d):
            # adjacent distinct positions -> flanking markers
            first = g.groupby(np.round(g.cM, 3)).marker.first()
            for i in np.flatnonzero(d >= GAP_MIN):
                gaps.append({"map_id": mid, "linkage_group": lg, "chromosome": rows[-1]["chromosome"],
                             "left_marker": first.loc[upos[i]], "left_cM": upos[i],
                             "right_marker": first.loc[upos[i + 1]], "right_cM": upos[i + 1],
                             "gap_cM": round(d[i], 3)})
    per_lg = pd.DataFrame(rows)
    # grid maps (crossover estimates): length only
    for (mid, lg), g in mk[mk.marker_type == "grid"].groupby(["map_id", "linkage_group"]):
        per_lg = pd.concat([per_lg, pd.DataFrame([{
            "map_id": mid, "linkage_group": lg, "chromosome": g.chromosome.iat[0],
            "start_cM": 0.0, "end_cM": g.cM.max(), "length_cM": round(g.cM.max(), 3),
            "anchored_span_Mb_gnm2": round(g.pos_gnm2.max() / 1e6, 3),
            "cM_per_Mb": round(g.cM.max() / (g.pos_gnm2.max() / 1e6), 3)}])], ignore_index=True)
    per_map = per_lg.groupby("map_id").agg(
        n_linkage_groups=("linkage_group", "nunique"),
        n_chromosomes=("chromosome", lambda s: s[s.astype(bool) & s.notna()].nunique()),
        n_markers=("n_markers", "sum"), total_cM=("length_cM", "sum"),
        max_gap_cM=("max_gap_cM", "max"), n_gaps_ge10cM=("n_gaps_ge10cM", "sum"),
        n_anchored_gnm2=("n_anchored_gnm2", "sum")).reset_index()
    per_map["mean_spacing_cM"] = (per_map.total_cM / per_map.n_markers.replace(0, np.nan)).round(3)
    per_map = maps[["map_id", "map_type", "marker_system", "population", "n_individuals"]].merge(per_map, on="map_id")
    per_map["total_cM"] = per_map.total_cM.round(2)
    return per_lg, per_map, pd.DataFrame(gaps)


# ----------------------------------------------------------------------------- Marey fits

def consensus_maps(maps: pd.DataFrame) -> pd.DataFrame:
    c = maps[maps.in_consensus == "yes"].copy()
    med = c.n_individuals.median()
    c["weight"] = c.n_individuals.fillna(med)
    c["gmax_only"] = ~c.species_cross.str.contains("soja", case=False, na=False)
    return c


def fit_all(mk: pd.DataFrame, cmaps: pd.DataFrame, clen: dict) -> tuple[pd.DataFrame, dict, pd.DataFrame]:
    knots_rows, fits, qc = [], {}, []
    for mid in cmaps.map_id:
        for ch in CHROMS:
            g = mk[(mk.map_id == mid) & (mk.chromosome == ch) & mk.pos_gnm2.notna()]
            if len(g) < 10:
                continue
            # keep the linkage group with most anchored markers (maps can split a chromosome)
            lg = g.linkage_group.value_counts().index[0]
            g = g[g.linkage_group == lg]
            tol = 2.0 if g.marker_type.iat[0] == "grid" else 5.0
            kb, kc, keep, flipped = fit_marey(g.pos_gnm2.to_numpy(float), g.cM.to_numpy(float), outlier_cm=tol)
            kc = kc - kc.min()
            raw = g.cM.max() - g.cM.min()
            # a fit that loses > 15% of the map's cM range means the map's marker order disagrees
            # with the assembly over a large block (e.g. GmConsensus40 on Gm13 0-21 Mb, the region
            # Song et al. 2016 re-oriented); such a chromosome is left out of the consensus
            used = kc[-1] >= 0.85 * raw
            if used:
                fits[(mid, ch)] = (kb, kc)
            qc.append({"map_id": mid, "chromosome": ch, "n_markers": len(g), "n_outliers_removed": int((~keep).sum()),
                       "flipped": flipped, "first_bp": int(kb[0]), "last_bp": int(kb[-1]),
                       "map_cM_range": round(float(raw), 3), "fit_cM_span": round(float(kc[-1]), 3),
                       "used_in_consensus": "yes" if used else "no"})
            for b, c in zip(kb, kc):
                knots_rows.append((mid, ch, int(b), round(float(c), 4)))
    knots = pd.DataFrame(knots_rows, columns=["map_id", "chromosome", "pos_gnm2", "cM"])
    return knots, fits, pd.DataFrame(qc)


CLEN: dict = {}
GRID = 50_000   # consensus is built on a 50-kb grid of gnm2 positions
_CACHE: dict = {}


def consensus_grid(fits: dict, cmaps: pd.DataFrame, ch: str, subset: str):
    """Consensus Marey function of one chromosome on a 50-kb grid.

    In every grid interval the consensus rate is the weighted mean (weight = number of lines)
    of the rates of the maps whose marker span covers that interval; where no map covers it
    (chromosome ends) every map's linearly extrapolated terminal rate is used. The consensus
    cM is the cumulative sum. Averaging rates rather than cumulative cM keeps a map that
    covers only part of a chromosome from distorting the rest.
    """
    key = (ch, subset)
    if key in _CACHE:
        return _CACHE[key]
    sel = cmaps if subset == "all" else cmaps[cmaps.gmax_only]
    L = CLEN[ch]
    x = np.append(np.arange(0, L, GRID), L).astype(float)
    rates, ins, ws = [], [], []
    for mid, w in zip(sel.map_id, sel.weight):
        if (mid, ch) not in fits:
            continue
        kb, kc = fits[(mid, ch)]
        y, inside = marey_eval(kb, kc, x)
        rates.append(np.diff(y)); ins.append(inside[:-1] & inside[1:]); ws.append(w)
    rates, ins, ws = np.array(rates), np.array(ins), np.array(ws)[:, None]
    cov = (ws * ins).sum(axis=0)
    r_cov = (ws * ins * rates).sum(axis=0) / np.where(cov > 0, cov, 1)
    r_all = (ws * rates).sum(axis=0) / ws.sum()
    r = np.clip(np.where(cov > 0, r_cov, r_all), 0, None)
    out = (x, np.concatenate([[0.0], np.cumsum(r)]), ins.sum(axis=0), rates, ins)
    _CACHE[key] = out
    return out


def consensus_function(fits: dict, cmaps: pd.DataFrame, ch: str, x: np.ndarray, subset: str = "all"):
    """Consensus cM at gnm2 positions x; also the number of maps covering each position."""
    gx, gy, ncov, _, _ = consensus_grid(fits, cmaps, ch, "all" if subset == "all" else "gmax")
    y = np.interp(x, gx, gy)
    c = ncov[np.clip(np.searchsorted(gx, x, side="right") - 1, 0, len(ncov) - 1)]
    return y, c


# ----------------------------------------------------------------------------- windows

def to_gnm2(asm: str, ch: str, x: np.ndarray, anchors: pd.DataFrame) -> np.ndarray:
    if asm == PRIMARY_ASSEMBLY:
        return x.astype(float)
    g = SHORT[asm]
    a = anchors[(anchors.chrom_gnm2 == ch) & (anchors[f"chrom_{g}"] == ch)]
    src, dst = a[f"pos_{g}"].to_numpy(float), a.pos_gnm2.to_numpy(float)
    o = np.argsort(src); src, dst = src[o], dst[o]
    keep = np.abs(dst - pava(dst)) < 2e5
    src, dst = src[keep], dst[keep]
    y = lift(x, src, dst)
    # beyond the outermost anchors: shift by the terminal offset
    y = np.where(x < src[0], dst[0] - (src[0] - x), y)
    y = np.where(x > src[-1], dst[-1] + (x - src[-1]), y)
    return y


def windows(asm: str, step: int, fits, cmaps, clen_asm: dict, anchors, gwin, het) -> pd.DataFrame:
    rows = []
    for ch in CHROMS:
        L = clen_asm[ch]
        edges = np.append(np.arange(0, L, step), L).astype(float)
        e2 = np.clip(to_gnm2(asm, ch, edges, anchors), 0, None)
        e2 = np.maximum.accumulate(e2)
        y_all, cover = consensus_function(fits, cmaps, ch, e2, "all")
        y_max, _ = consensus_function(fits, cmaps, ch, e2, "gmax")
        # per-map rates for the min/max range (covered intervals only)
        gx, _, _, grates, gins = consensus_grid(fits, cmaps, ch, "all")
        n_maps = grates.shape[0]
        mb = np.diff(edges) / 1e6
        cm_maps = np.concatenate([np.zeros((n_maps, 1)), np.cumsum(np.where(gins, grates, np.nan), axis=1)], axis=1)
        pm = []
        for i in range(n_maps):
            f = np.interp(e2, gx, np.nan_to_num(cm_maps[i], nan=-1))
            ok = np.interp(e2, gx, np.concatenate([[1], gins[i].astype(float)])) > 0.999
            r_i = np.diff(np.interp(e2, gx, np.concatenate([[0], np.cumsum(grates[i])])))
            r_i = np.where(ok[:-1] & ok[1:], r_i, np.nan) / mb
            pm.append(r_i)
        pm = np.array(pm)
        d = pd.DataFrame({
            "assembly": asm, "chromosome": ch, "start": edges[:-1].astype(int), "end": edges[1:].astype(int),
            "start_gnm2": np.round(e2[:-1]).astype(int), "end_gnm2": np.round(e2[1:]).astype(int),
            "cM_start": np.round(y_all[:-1], 4), "cM_end": np.round(y_all[1:], 4),
            "rate_cM_per_Mb": np.round(np.diff(y_all) / mb, 4),
            "rate_gmax_only_cM_per_Mb": np.round(np.diff(y_max) / mb, 4),
            "rate_min_map": np.round(np.nanmin(pm, axis=0), 4) if n_maps else np.nan,
            "rate_max_map": np.round(np.nanmax(pm, axis=0), 4) if n_maps else np.nan,
            "n_maps": n_maps,
            "n_maps_covering": np.minimum(cover[:-1], cover[1:]).astype(int),
        })
        rows.append(d)
    out = pd.concat(rows, ignore_index=True)
    out["extrapolated"] = np.where(out.n_maps_covering == 0, "yes", "")
    # genome context from 100-kb composition windows
    gw = gwin[gwin.assembly == asm]
    if len(gw):
        gw = gw.assign(bin=(gw.start // step) * step)
        agg = gw.groupby(["chromosome", "bin"]).agg(n_bp=("n_bp", "sum"), soft=("softmasked_bp", "sum"),
                                                    gc=("gc_bp", "sum"), tot=("end", "max"), st=("start", "min"))
        agg["acgt"] = (agg.tot - agg.st - agg.n_bp).clip(lower=1)
        agg = agg.reset_index()
        agg["repeat_frac"] = (agg.soft / agg.acgt).round(4)
        agg["gc_frac"] = (agg.gc / agg.acgt).round(4)
        agg["n_frac"] = (agg.n_bp / (agg.tot - agg.st)).round(4)
        out = out.merge(agg[["chromosome", "bin", "repeat_frac", "gc_frac", "n_frac"]],
                        left_on=["chromosome", "start"], right_on=["chromosome", "bin"], how="left").drop(columns="bin")
    else:
        out["repeat_frac"] = out["gc_frac"] = out["n_frac"] = np.nan
    if True:  # Song et al. 2016 regions are on gnm2; use each window's gnm2-equivalent midpoint
        h = het.set_index("chromosome")
        mid = (out.start_gnm2 + out.end_gnm2) / 2
        lo = out.chromosome.map(h.heterochromatin_start_bp); hi = out.chromosome.map(h.heterochromatin_end_bp)
        out["song2016_region"] = np.where((mid >= lo) & (mid <= hi), "heterochromatin", "euchromatin")
    # recombination-suppressed region: largest run of windows with rate < 25% of chromosome mean
    out["suppressed"] = ""
    for ch, g in out.groupby("chromosome"):
        mean = (g.cM_end.max() - g.cM_start.min()) / (g.end.max() / 1e6)
        low = (g.rate_cM_per_Mb < SUPPRESSED_FRAC * mean).to_numpy()
        lo_i, hi_i = longest_run(low, allow_gap=max(1, int(2e6 // step)))
        if lo_i is not None:
            out.loc[g.index[lo_i:hi_i + 1], "suppressed"] = "yes"
    return out


def longest_run(mask: np.ndarray, allow_gap: int = 1):
    """Index range of the longest run of True, bridging False gaps up to allow_gap long."""
    best, cur_start, last_true, gap = (None, None, -1), None, None, 0
    best_len = 0
    for i, m in enumerate(mask):
        if m:
            if cur_start is None:
                cur_start = i
            last_true, gap = i, 0
        elif cur_start is not None:
            gap += 1
            if gap > allow_gap:
                if last_true - cur_start + 1 > best_len:
                    best_len, best = last_true - cur_start + 1, (cur_start, last_true, 0)
                cur_start, gap = None, 0
    if cur_start is not None and last_true - cur_start + 1 > best_len:
        best = (cur_start, last_true, 0)
    return best[0], best[1]


# ----------------------------------------------------------------------------- main

def main() -> None:
    mk, maps, chroms = load()
    cfg = load_yaml(CONFIG / "maps.yaml")  # noqa: F841  (kept for future weighting options)
    print("map summaries")
    per_lg, per_map, gaps = map_summaries(mk, maps)
    write_tsv(per_lg, OUT / "map_chromosome_summary.tsv")
    write_tsv(per_map, OUT / "map_summary.tsv")
    write_tsv(gaps, OUT / "gaps.tsv")

    print("Marey fits and consensus")
    clen = {a: dict(zip(chroms.chromosome, chroms[f"length_{SHORT[a]}"])) for a in ASSEMBLIES
            if f"length_{SHORT[a]}" in chroms}
    cmaps = consensus_maps(maps)
    CLEN.update(clen[PRIMARY_ASSEMBLY])
    knots, fits, qc = fit_all(mk, cmaps, clen[PRIMARY_ASSEMBLY])
    write_tsv(knots, OUT / "marey_knots_gnm2.tsv.gz")
    write_tsv(qc, OUT / "marey_fit_qc.tsv")
    write_tsv(cmaps[["map_id", "population", "species_cross", "n_individuals", "weight", "gmax_only"]]
              .assign(gmax_only=lambda d: d.gmax_only.map({True: "yes", False: "no"})),
              OUT / "consensus_inputs.tsv")

    # chromosome lengths by map (cM): Marey span for high-density maps, LG length otherwise
    wide = per_lg[per_lg.chromosome.isin(CHROMS)].groupby(["chromosome", "map_id"]).length_cM.max().unstack()
    keep = [m for m in cmaps.map_id if m in wide.columns] + [m for m in ("GmComposite2003", "GmComposite1999") if m in wide.columns]
    wide = wide[keep].round(2)
    tot = wide.sum().to_frame().T; tot.index = ["Total"]
    wide = pd.concat([wide, tot]).reset_index().rename(columns={"index": "chromosome"})
    write_tsv(wide, OUT / "chromosome_cM_by_map.tsv")

    anchors = pd.read_csv(DATA / "markers" / "marker_positions.tsv.gz", sep="\t", low_memory=False)
    anchors = anchors[anchors.marker_sets.fillna("").str.contains("SoySNP50K") & anchors.pos_gnm2.notna()]
    gwin = pd.read_csv(DATA / "reference" / "genome_windows_100kb.tsv.gz", sep="\t")
    het = pd.read_csv(DATA / "reference" / "heterochromatin_song2016.tsv", sep="\t")

    print("windows")
    win1 = {}
    for asm in clen:
        w1 = windows(asm, 1_000_000, fits, cmaps, clen[asm], anchors, gwin, het)
        w100 = windows(asm, 100_000, fits, cmaps, clen[asm], anchors, gwin, het)
        win1[asm] = w1
        write_tsv(w1, OUT / f"recombination_windows_{SHORT[asm]}_1Mb.tsv")
        write_tsv(w100, OUT / f"recombination_windows_{SHORT[asm]}_100kb.tsv.gz")
        sim = w100[["chromosome", "start", "end", "rate_cM_per_Mb", "cM_start"]].copy()
        sim.columns = ["chromosome", "start_bp", "end_bp", "rate_cM_per_Mb", "cM_at_start"]
        sim["rate_per_bp_per_generation"] = (sim.rate_cM_per_Mb * 1e-8).map(lambda v: float(f"{v:.4g}"))
        write_tsv(sim, OUT / "simulation" / f"genetic_map_{SHORT[asm]}.tsv")

    # per-map windows (gnm2): population differences
    rows = []
    for (mid, ch), (kb, kc) in fits.items():
        L = clen[PRIMARY_ASSEMBLY][ch]
        e = np.append(np.arange(0, L, 1_000_000), L).astype(float)
        y, inside = marey_eval(kb, kc, e)
        r = np.diff(y) / (np.diff(e) / 1e6)
        rows.append(pd.DataFrame({"map_id": mid, "chromosome": ch, "start": e[:-1].astype(int), "end": e[1:].astype(int),
                                  "rate_cM_per_Mb": np.round(r, 4),
                                  "inside_marker_span": np.where(inside[:-1] & inside[1:], "yes", "no")}))
    write_tsv(pd.concat(rows, ignore_index=True), OUT / "recombination_windows_by_map_gnm2_1Mb.tsv.gz")

    print("consensus marker map")
    consensus_marker_table(mk, fits, cmaps)
    print("chromosome summary")
    chromosome_summary(win1[PRIMARY_ASSEMBLY], per_lg, cmaps, chroms, het)
    crossover_summary()


def consensus_marker_table(mk: pd.DataFrame, fits, cmaps) -> None:
    """Place every marker of every map on the consensus (gnm2 Marey) scale."""
    real = mk[mk.marker_type != "grid"].copy()
    real["pos_used"] = real.pos_gnm2.astype(float)
    real["placement"] = np.where(real.pos_used.notna(), "sequence", "")
    # interpolate the physical position of unanchored markers from anchored neighbours in the same map/LG
    for (mid, lg), g in real.groupby(["map_id", "linkage_group"]):
        a = g[g.placement == "sequence"].sort_values("cM")
        if len(a) < 2 or a.chromosome.isna().all():
            continue
        if a.pos_used.corr(a.cM, method="spearman") < 0:
            a = a.assign(pos_used=a.pos_used.max() - a.pos_used)  # placeholder orientation, fixed below
            continue  # orientation-reversed LGs are rare; leave unplaced rather than guess
        iso = pava(a.pos_used.to_numpy())
        u = g[(g.placement == "") & (g.cM >= a.cM.min()) & (g.cM <= a.cM.max())]
        if len(u):
            real.loc[u.index, "pos_used"] = np.interp(u.cM, a.cM, iso).round()
            real.loc[u.index, "placement"] = "interpolated"
    real = real[real.placement != ""]
    out = []
    for ch, g in real.groupby("chromosome"):
        if ch not in CHROMS:
            continue
        x = g.pos_used.to_numpy(float)
        y_all, _ = consensus_function(fits, cmaps, ch, x, "all")
        y_max, _ = consensus_function(fits, cmaps, ch, x, "gmax")
        out.append(g.assign(consensus_cM=np.round(y_all, 3), consensus_gmax_cM=np.round(y_max, 3)))
    o = pd.concat(out)
    agg = o.groupby(["marker", "chromosome"]).agg(
        pos_gnm2=("pos_used", "median"), placement=("placement", lambda s: "sequence" if (s == "sequence").any() else "interpolated"),
        consensus_cM=("consensus_cM", "median"), consensus_gmax_cM=("consensus_gmax_cM", "median"),
        marker_type=("marker_type", "first"), n_maps=("map_id", "nunique"),
        maps=("map_id", lambda s: ";".join(sorted(set(s)))),
        **{f"pos_{g}": (f"pos_{g}", "first") for g in ("gnm1", "gnm4", "gnm5", "gnm6")}).reset_index()
    agg["pos_gnm2"] = agg.pos_gnm2.round().astype("Int64")
    for g in ("gnm1", "gnm4", "gnm5", "gnm6"):
        agg[f"pos_{g}"] = agg[f"pos_{g}"].astype("Int64")
    agg = agg.sort_values(["chromosome", "consensus_cM", "pos_gnm2"])
    write_tsv(agg, OUT / "consensus_map.tsv.gz")

    # simulation helper: SoySNP50K / 6K markers with consensus cM on every assembly
    pos = pd.read_csv(DATA / "markers" / "marker_positions.tsv.gz", sep="\t", low_memory=False)
    s = pos[pos.marker_sets.fillna("").str.contains("SoySNP50K|SoySNP6K") & pos.chrom_gnm2.isin(CHROMS)].copy()
    rows = []
    for ch, g in s.groupby("chrom_gnm2"):
        x = g.pos_gnm2.to_numpy(float)
        y, _ = consensus_function(fits, cmaps, ch, x, "all")
        rows.append(g.assign(consensus_cM=np.round(y, 4)))
    s = pd.concat(rows)
    cols = ["marker", "aliases", "marker_sets", "chrom_gnm2", "pos_gnm2", "consensus_cM"] + \
           [c for g in ("gnm1", "gnm4", "gnm5", "gnm6") for c in (f"chrom_{g}", f"pos_{g}")]
    s = s[cols].rename(columns={"chrom_gnm2": "chromosome"}).sort_values(["chromosome", "pos_gnm2"])
    write_tsv(s, OUT / "simulation" / "soysnp50k_consensus_cM.tsv.gz")


def chromosome_summary(w: pd.DataFrame, per_lg: pd.DataFrame, cmaps, chroms, het) -> None:
    rows = []
    hm = het.set_index("chromosome")
    by_map = per_lg[per_lg.map_id.isin(cmaps.map_id) & per_lg.chromosome.isin(CHROMS)]
    for ch, g in w.groupby("chromosome"):
        L = g.end.max()
        cm = g.cM_end.max()
        sup = g[g.suppressed == "yes"]
        lens = by_map[by_map.chromosome == ch].groupby("map_id").length_cM.max()
        heu = g[g.song2016_region == "euchromatin"]; hhe = g[g.song2016_region == "heterochromatin"]
        rows.append({
            "chromosome": ch, "classical_lg": chroms.set_index("chromosome").classical_lg[ch],
            "length_Mb_gnm2": round(L / 1e6, 3), "consensus_cM": round(cm, 2),
            "consensus_gmax_only_cM": round(float(np.nansum(g.rate_gmax_only_cM_per_Mb * (g.end - g.start) / 1e6)), 2),
            "mean_cM_per_Mb": round(cm / (L / 1e6), 3),
            "crossovers_per_meiosis": round(cm / 100, 3),
            "map_cM_min": round(lens.min(), 2), "map_cM_median": round(lens.median(), 2), "map_cM_max": round(lens.max(), 2),
            "n_maps": len(lens),
            "suppressed_start_bp": int(sup.start.min()) if len(sup) else "",
            "suppressed_end_bp": int(sup.end.max()) if len(sup) else "",
            "suppressed_frac_physical": round((sup.end.max() - sup.start.min()) / L, 3) if len(sup) else "",
            "suppressed_frac_cM": round((sup.cM_end.max() - sup.cM_start.min()) / cm, 3) if len(sup) else "",
            "song2016_heterochromatin_start_bp": int(hm.heterochromatin_start_bp[ch]),
            "song2016_heterochromatin_end_bp": int(hm.heterochromatin_end_bp[ch]),
            "euchromatin_cM_per_Mb": round((heu.cM_end - heu.cM_start).sum() / ((heu.end - heu.start).sum() / 1e6), 3),
            "heterochromatin_cM_per_Mb": round((hhe.cM_end - hhe.cM_start).sum() / ((hhe.end - hhe.start).sum() / 1e6), 3),
        })
    d = pd.DataFrame(rows)
    tot = {"chromosome": "Genome", "length_Mb_gnm2": round(d.length_Mb_gnm2.sum(), 3),
           "consensus_cM": round(d.consensus_cM.sum(), 2), "consensus_gmax_only_cM": round(d.consensus_gmax_only_cM.sum(), 2),
           "mean_cM_per_Mb": round(d.consensus_cM.sum() / d.length_Mb_gnm2.sum(), 3),
           "crossovers_per_meiosis": round(d.consensus_cM.sum() / 100, 3)}
    d = pd.concat([d, pd.DataFrame([tot])], ignore_index=True)
    write_tsv(d, OUT / "chromosome_recombination_summary.tsv")


def crossover_summary() -> None:
    ln = pd.read_csv(DATA / "crossovers" / "ma2023_lines.tsv", sep="\t")
    cfg = load_yaml(CONFIG / "maps.yaml")["ma2023"]
    exp = 2 * (1 - 0.5 ** cfg["generations_selfed"])
    per = ln.groupby(["map_id", "chromosome"]).breakpoints.agg(["count", "mean", "std", "max"]).reset_index()
    per.columns = ["map_id", "chromosome", "n_lines", "breakpoints_mean", "breakpoints_sd", "breakpoints_max"]
    per["crossovers_per_meiosis"] = per.breakpoints_mean / exp
    g = ln.groupby(["map_id", "line"]).breakpoints.sum().groupby("map_id").agg(["count", "mean", "std", "max"]).reset_index()
    g.columns = ["map_id", "n_lines", "breakpoints_mean", "breakpoints_sd", "breakpoints_max"]
    g["chromosome"] = "Genome"
    g["crossovers_per_meiosis"] = g.breakpoints_mean / exp
    out = pd.concat([per, g], ignore_index=True)
    for c in ("breakpoints_mean", "breakpoints_sd", "crossovers_per_meiosis"):
        out[c] = out[c].round(3)
    write_tsv(out.sort_values(["map_id", "chromosome"]), OUT / "ma2023_crossover_summary.tsv")


if __name__ == "__main__":
    main()
