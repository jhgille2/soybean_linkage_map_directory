"""Write data/catalog.json (machine-readable index of every table) and data/SUMMARY.md.

    python scripts/build_catalog.py
"""
from __future__ import annotations

import datetime as dt
import json

import pandas as pd

from common import DATA, ROOT, load_yaml


def fmt(v, nd=1):
    return "" if pd.isna(v) else (f"{v:,.{nd}f}" if isinstance(v, float) else f"{v:,}")


def main() -> None:
    schema = load_yaml(ROOT / "schema" / "tables.yaml")["tables"]
    tables = []
    for name, t in schema.items():
        for path in [t["path"]] + t.get("also", []):
            d = pd.read_csv(ROOT / path, sep="\t", low_memory=False)
            tables.append({"name": name if path == t["path"] else f"{name}:{path.rsplit('/', 1)[-1].split('.')[0]}",
                           "path": path, "rows": len(d), "primary_key": t.get("primary_key", ""),
                           "description": " ".join(t["description"].split()), "columns": list(d.columns)})
    maps = pd.read_csv(DATA / "maps" / "maps.tsv", sep="\t")
    chrom = pd.read_csv(DATA / "derived" / "chromosome_recombination_summary.tsv", sep="\t")
    g = chrom[chrom.chromosome == "Genome"].iloc[0]
    cat = {"title": "Soybean linkage map directory",
           "built": dt.date.today().isoformat(),
           "primary_assembly": "Wm82.gnm2 (Wm82.a2.v1)",
           "assemblies": ["Wm82.gnm1", "Wm82.gnm2", "Wm82.gnm4", "Wm82.gnm5", "Wm82.gnm6"],
           "n_maps": len(maps), "consensus_genome_cM": float(g.consensus_cM),
           "consensus_mean_cM_per_Mb": float(g.mean_cM_per_Mb), "tables": tables}
    (DATA / "catalog.json").write_text(json.dumps(cat, indent=1) + "\n")
    print("  wrote data/catalog.json")

    L = ["# Summary", "",
         f"Built {cat['built']} by `scripts/build_catalog.py`. All numbers below are generated; do not edit by hand.", "",
         f"- Maps: **{len(maps)}** ({(maps.in_consensus == 'yes').sum()} used in the consensus)",
         f"- Consensus genome length: **{g.consensus_cM:,.0f} cM** over {g.length_Mb_gnm2:,.0f} Mb of Wm82.a2.v1 "
         f"(**{g.mean_cM_per_Mb:.2f} cM/Mb**, ≈ {g.crossovers_per_meiosis:.1f} crossovers per meiosis); "
         f"G. max x G. max maps only: {g.consensus_gmax_only_cM:,.0f} cM", "",
         "## Maps", "",
         "| map_id | type | population | markers / lines | total cM | marker system |", "|---|---|---|---|---|---|"]
    for r in maps.itertuples():
        size = f"{r.n_markers:,} markers" if r.n_markers else f"{int(r.n_individuals)} RILs"
        L.append(f"| {r.map_id} | {r.map_type} | {r.population} | {size} | {r.total_cM:,.1f} | {r.marker_system} |")
    L += ["", "## Chromosomes (consensus, Wm82.a2.v1)", "",
          "| chr | LG | Mb | cM | cM/Mb | range across maps (cM) | suppressed block (Mb) | % of bp / % of cM | euchromatin / heterochromatin cM/Mb |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in chrom[chrom.chromosome != "Genome"].itertuples():
        L.append(f"| {r.chromosome} | {r.classical_lg} | {r.length_Mb_gnm2:.1f} | {r.consensus_cM:.1f} | {r.mean_cM_per_Mb:.2f} | "
                 f"{r.map_cM_min:.0f}-{r.map_cM_max:.0f} | {r.suppressed_start_bp / 1e6:.0f}-{r.suppressed_end_bp / 1e6:.0f} | "
                 f"{100 * float(r.suppressed_frac_physical):.0f}% / {100 * float(r.suppressed_frac_cM):.0f}% | "
                 f"{r.euchromatin_cM_per_Mb:.2f} / {r.heterochromatin_cM_per_Mb:.2f} |")
    L += ["", "## Tables", "", "| table | rows | path |", "|---|---|---|"]
    for t in tables:
        L.append(f"| {t['name']} | {t['rows']:,} | [`{t['path']}`]({t['path'].replace('data/', '', 1)}) |")
    (DATA / "SUMMARY.md").write_text("\n".join(L) + "\n")
    print("  wrote data/SUMMARY.md")


if __name__ == "__main__":
    main()
