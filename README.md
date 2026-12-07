# Soybean linkage map directory

Public **soybean (_Glycine max_) genetic linkage maps** from several marker systems
(RFLP, SSR, RAPD, GoldenGate SNP, SoySNP50K and the 600K SNP array), stored in one
harmonised tabular format with provenance, licences and citations, and anchored
to the physical sequence of every Williams 82 reference assembly (Wm82.a1, a2, a4,
assembly 5 and a6). From them the repository builds **ready-to-use derived tables**: a
consolidated consensus map, per-map and per-chromosome summaries, gap statistics and
recombination-rate tables in physical windows that can be fed directly to simulators.

The first use case is **simulating soybean recombination realistically**: how many cM
each chromosome has, how the rate varies along it, how strongly the large
pericentromeric regions are suppressed, and how much these differ between crosses.

- Counts, map list and per-chromosome numbers: [`data/SUMMARY.md`](data/SUMMARY.md)
- Machine-readable index of every table: [`data/catalog.json`](data/catalog.json)
- Column definitions: [`schema/tables.yaml`](schema/tables.yaml)
- Guide for AI agents (which table answers which question, caveats): [`AGENTS.md`](AGENTS.md)
- How the consensus and rates are computed: [`docs/METHODS.md`](docs/METHODS.md)
- Recipes for msprime, SLiM, AlphaSimR and others: [`docs/SIMULATION.md`](docs/SIMULATION.md)

![Recombination landscape](figures/recombination_landscape_gnm2.png)

## Headline numbers

From [`data/derived/chromosome_recombination_summary.tsv`](data/derived/chromosome_recombination_summary.tsv)
(consensus of 11 high-density maps, Wm82.a2.v1):

- Genome: **≈ 2,530 cM** over 949 Mb, **2.66 cM/Mb** on average, ≈ 25 crossovers per meiosis
  (about 1.0 to 1.65 per chromosome). Individual maps range from 2,200 to 2,720 cM.
- The rate is bimodal. Euchromatic arms (47% of the sequence) average **≈ 5.1 cM/Mb** and carry
  ≈ 91% of all crossovers; the pericentromeric heterochromatin (53%) averages **≈ 0.47 cM/Mb**.
  Every chromosome has one large suppressed block (rate < 25% of its mean) covering 28 to 59% of
  its length but only 2 to 8% of its cM.
- Chromosome genetic length hardly follows physical length (r ≈ 0.1 across chromosomes): do not
  scale cM by Mb.
- Crosses differ: per-chromosome lengths vary by up to 2x between populations
  ([`chromosome_cM_by_map.tsv`](data/derived/chromosome_cM_by_map.tsv); part of that is sampling
  noise in populations of about 100 RILs), and the consensus built from _G. max_ x _G. max_ crosses
  only is about 3% longer (2,597 cM) than the one including the two _G. soja_ crosses.

## What is in it

| Folder | Contents |
|---|---|
| [`data/maps/`](data/maps/) | `maps.tsv`: one row per map (37 maps) with population, marker system, size, licence, citation. `markers.tsv.gz`: every marker position of every map, with physical positions on five assemblies. |
| [`data/markers/`](data/markers/) | `marker_positions.tsv.gz`: 106k markers (SoySNP50K, SoySNP6K, GmConsensus 4.0 / USLP 1.0, SoySSR, BARCSOYSSR) with positions on Wm82 gnm1, gnm2, gnm4, gnm5, gnm6. Doubles as a coordinate converter between assembly versions. |
| [`data/crossovers/`](data/crossovers/) | Per-RIL crossover breakpoints for eight populations (1,243 RILs, 600K array; Ma et al. 2023), plus genotype blocks flagged as artefacts. |
| [`data/reference/`](data/reference/) | Chromosome lengths per assembly, 100-kb sequence composition (repeat, GC, gaps), heterochromatin boundaries (Song et al. 2016), 451 recombination hotspots (McConaughy et al. 2023). |
| [`data/derived/`](data/derived/) | Consensus map, summaries, gaps, Marey fits, recombination-rate windows (1 Mb and 100 kb) on every assembly, per-population rate windows, crossover-count summaries. |
| [`data/derived/simulation/`](data/derived/simulation/) | Simulator-ready genetic maps (rate per bp per generation) for each assembly, and SoySNP50K/6K SNPs with consensus cM. |
| [`data/raw/`](data/raw/) | The downloaded source files, unmodified, each folder with a `FETCH_LOG.tsv` (URL, date, SHA-256). |

## Maps included

| Map(s) | Marker system | Population | Source |
|---|---|---|---|
| Song2016_WP, Song2016_EW | SoySNP50K (21,478 and 11,922 SNPs) | Williams 82 x PI 479752 (_G. soja_), 1,083 RILs; Essex x Williams 82, 922 RILs | Song et al. 2016 BMC Genomics, CC BY 4.0 |
| Ma2023_* (8 maps) | 600K SoySNP array, crossovers per RIL | 8 RIL populations (landraces, cultivars, one _G. soja_), 88 to 296 RILs each | Ma et al. 2023 Plant Biotechnol J, CC BY-NC-ND 4.0 |
| GmConsensus40 | GoldenGate SNPs + SSRs (4,254 loci) | integrated from several RIL populations | Hyten et al. 2010 Crop Sci, via SoyBase |
| GmComposite1999, GmComposite2003 | RFLP / SSR / RAPD / AFLP (+ some SNPs) | integrated reference maps | Cregan et al. 1999; Song et al. 2004, via SoyBase |
| 24 other SoyBase maps | RFLP, SSR, RAPD | individual mapping populations (partial maps) | SoyBase / LegumeInfo Data Store |

Full list with citations: [`data/maps/maps.tsv`](data/maps/maps.tsv) and [`data/SUMMARY.md`](data/SUMMARY.md).

## Quick start

```python
import pandas as pd
# consensus recombination rate in 1-Mb windows of Wm82.a4.v1
w = pd.read_csv("data/derived/recombination_windows_gnm4_1Mb.tsv", sep="\t")
# simulator input (rate per bp per generation, 100-kb steps) on Wm82.a2.v1
m = pd.read_csv("data/derived/simulation/genetic_map_gnm2.tsv", sep="\t")
# genetic positions for SoySNP50K SNPs
snp = pd.read_csv("data/derived/simulation/soysnp50k_consensus_cM.tsv.gz", sep="\t")
```

```r
library(readr)
w <- read_tsv("data/derived/recombination_windows_gnm2_1Mb.tsv")
```

## Rebuilding

```bash
pip install -r requirements.txt
python scripts/build.py              # rebuilds every table from data/raw/ (≈ 1 minute), then validates
python scripts/fetch_sources.py      # re-downloads data/raw/ (also the "Fetch raw sources" GitHub Action)
```

Scripts: `fetch_sources.py` (downloads, driven by [`config/sources.yaml`](config/sources.yaml)),
`build_maps.py` (harmonises maps; curated metadata in [`config/maps.yaml`](config/maps.yaml)),
`build_derived.py` (consensus, summaries, windows), `build_catalog.py`, `plot_landscape.py`,
`validate.py` (checks every table against [`schema/tables.yaml`](schema/tables.yaml)). The
validate workflow rebuilds everything on each pull request and fails if a committed table differs
from what the scripts produce.

## Adding a map

1. Add the download to `config/sources.yaml` and run the fetch workflow (or `fetch_sources.py`).
2. Add metadata (population, marker system, licence, citation, `in_consensus`) to `config/maps.yaml`.
3. Add a parser in `scripts/build_maps.py` that returns `marker, linkage_group, cM, chromosome, marker_type`;
   physical positions are attached automatically for SoySNP50K / 6K, consensus40 SNPs and SoyBase SSRs.
4. `python scripts/build.py`.

Candidates not yet included are listed in [`docs/METHODS.md`](docs/METHODS.md#maps-not-included).

## Licences and citation

Each source keeps its own licence, recorded per map in `maps.tsv` (`licence`) and summarised in
[`docs/METHODS.md`](docs/METHODS.md#licences). In short: Song et al. 2016 and McConaughy et al. 2023
are CC BY 4.0; SoyBase / LegumeInfo data are public; **Ma et al. 2023 is CC BY-NC-ND 4.0**, so its
raw supplement is kept unmodified and the tables derived from it (breakpoints, `Ma2023_*` maps, and
the consensus, which includes them) are for non-commercial use with citation. Cite the original
publications of any map you use. No licence has been chosen yet for the scripts themselves.
