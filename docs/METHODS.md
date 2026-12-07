# Methods

Everything here is implemented in `scripts/build_maps.py` and `scripts/build_derived.py` and can
be re-run with `python scripts/build.py`.

## 1. Sources and harmonisation

| Source (data/raw/) | What it gives | How it is parsed |
|---|---|---|
| `lis_maps` | 26 SoyBase legacy maps (`*.lg.tsv.gz`, `*.mrk.tsv.gz`) from the LegumeInfo/SoyBase Data Store | marker, linkage group, cM as published. Isolated positions more than 100 cM beyond the rest of their group are dropped (one in GmComposite2003). |
| `lis_markers` | SoyBase marker GFF3 files on Wm82 gnm1/2/4/5/6: GmConsensus 4.0 (`consensus40`, includes the genetic position of each marker), USLP 1.0, SoySNP50K, SoySNP6K, SoySSR, BARCSOYSSR | GmConsensus 4.0 map from the `genetic_location` attribute; all files feed `marker_positions.tsv.gz` |
| `song2016` | Song et al. 2016 Additional file 1 (60,800 SoySNP50K SNPs with Glyma1.01 and Wm82.a2 positions and WP / EW linkage positions); article XML for Table 4 (heterochromatin) | two population maps; ss id ↔ BARC_1.01 id aliases |
| `ma2023_600k` | Ma et al. 2023 Table S3: genotype blocks (A, B, X, U) along each chromosome for each of 1,243 RILs in eight populations, Wm82.a2.v1 | crossover breakpoints and crossover-based cM (section 2) |
| `hotspots_g3_2023*` | McConaughy et al. 2023 Table S1 (451 hotspots in WP and EW) | copied to `data/reference/` |
| `genome_profiles` | chromosome lengths and 100-kb composition computed while streaming the LIS genome FASTA files (the FASTA is not kept) | `data/reference/` |

**Chromosome assignment.** A linkage group gets a chromosome from (in order) the data-store
`chromosome` column, its classical name (A1 … O, tolerant of suffixes such as `A2.1`, `D1a+Q`,
`K_1997`), or the chromosome holding ≥ 70% (and ≥ 3) of its sequence-anchored markers. The
USDA-ARS RFLP map uses the pre-1999 letter names (A … X), which are not the classical groups, so
only the marker vote is used there. Groups that cannot be assigned keep an empty `chromosome`.

**Physical anchoring.** Markers are matched by name or alias (case-insensitive) to
`marker_positions.tsv.gz`. A position is kept only when the marker's sequence chromosome matches its
linkage group's chromosome (`anchor_status = other_chromosome` otherwise). Most RFLP, RAPD and
older SSR markers have no sequence position, so the legacy maps are mostly unanchored.

## 2. Crossover-based maps from Ma et al. (2023)

For every RIL and chromosome the genotype blocks are ordered, missing (U) blocks dropped and runs of
the same genotype merged. Each change of genotype is a breakpoint: weight 1 for A↔B, 0.5 when one
side is heterozygous (X). The breakpoint position is the midpoint between the flanking blocks.

**Artefact blocks.** Some short blocks are flanked by the opposite genotype on both sides with
exactly the same boundaries in many lines, e.g. Gm04 11.30–11.88 Mb flips in 40–50% of the lines of
several populations. A real double crossover cannot recur like that, so any block < 2 Mb whose exact
boundaries are flanked by the opposite genotype in ≥ 10% of a population's lines is treated as
missing. These blocks are listed in `data/crossovers/ma2023_artefact_segments.tsv`; several recur
across populations, which points to Wm82.a2.v1 assembly or array-annotation problems in those places.

**cM from breakpoints.** RILs were advanced by nine generations of selfing. By Haldane & Waddington
(1931), a selfed RIL accumulates `2(1 − 2^−9) ≈ 1.996` breakpoints per Morgan per meiosis, so the
cM at position x is `100 × (breakpoint weights left of x) / (lines × 1.996)`. This is evaluated on a
250-kb grid (`marker_type = grid`). The resulting map lengths (2,199–2,724 cM) are close to the
2,213–2,841 cM the authors report from R/qtl bin maps.

## 3. Marey functions

For each consensus input map and chromosome (the linkage group with most anchored markers), cM is
regressed on Wm82.a2.v1 position by isotonic (monotone non-decreasing) regression after orienting
the map to increase with bp. Markers > 5 cM from the fit (2 cM for grid maps) are removed
iteratively (at most the worst 5% per round). The fit is stored as knots (`marey_knots_gnm2`) and
interpolated linearly. A fit whose span loses > 15% of the map's own cM range means the marker
order disagrees with the assembly over a large block; that chromosome is left out of the consensus
(`marey_fit_qc.used_in_consensus = no`). This happens once: GmConsensus40 on Gm13, whose order over
0–21 Mb runs opposite to Wm82.a2.v1, in the region Song et al. (2016) re-oriented when building Wm82.a2.

## 4. Physical-anchored consensus

Maps in the consensus (`consensus_inputs.tsv`): Song2016_WP, Song2016_EW, GmConsensus40 and the eight
Ma2023 populations. The legacy SoyBase maps are not used: few of their markers are anchored, and
their populations largely overlap GmConsensus 4.0.

On a 50-kb grid of each Wm82.a2.v1 chromosome, the consensus **rate** in each interval is the
weighted mean of the rates of the maps whose marker span covers the interval (weight = number of
lines; GmConsensus40, which has no single population size, gets the median weight). The consensus
cM is the cumulative sum. Averaging rates rather than cumulative cM keeps a map that covers only
part of a chromosome (e.g. Essex x Williams 82 covers only 0.2–12.4 Mb of Gm14) from distorting
the rest. Intervals no map covers would use every map's linearly extrapolated terminal rate and be flagged
`extrapolated = yes`; in practice the crossover-based maps run from end to end of every chromosome,
so the outermost few hundred kb rest on those eight maps alone (see `n_maps_covering`). A second consensus uses
only _G. max_ x _G. max_ maps (`*_gmax_only`).

Why not LPmerge or another order-based merge? Those need shared markers between maps and resolve
order conflicts statistically, while here almost every high-density marker already has a sequence
position. Anchoring each map to the assembly and averaging rates gives one order (the assembly's),
handles maps with no shared markers (crossover-based maps), and makes the result directly usable in
physical coordinates.

**Consensus map of markers** (`consensus_map.tsv.gz`): a sequence-anchored marker gets the consensus
cM at its position. An unanchored marker lying between anchored markers of its own map gets a
position interpolated from them (by cM), then the consensus cM there (`placement = interpolated`).
Unanchored markers outside the anchored span of their map, or in maps with fewer than two anchored
markers, are not placed.

## 5. Windows on other assemblies

Window edges on gnm1/gnm4/gnm5/gnm6 are converted to Wm82.a2.v1 by linear interpolation through
SoySNP50K SNPs that lie on the same chromosome in both assemblies, after dropping anchors that break
collinearity (> 200 kb from an isotonic fit). The consensus is then evaluated at the converted edges
(`start_gnm2`, `end_gnm2` are reported). Genetic lengths therefore agree across assemblies, and
windows inside sequence that is new or rearranged in a later assembly inherit the rate of the
flanking anchored sequence.

## 6. Summaries

- `map_chromosome_summary`: length = max − min cM; spacing statistics over distinct positions;
  `cM_per_Mb` = length / anchored physical span (≥ 10 anchored markers over > 1 Mb);
  `spearman_cM_vs_gnm2` = |Spearman ρ| of cM vs position (order agreement).
- `gaps`: intervals ≥ 5 cM between adjacent distinct positions.
- `chromosome_recombination_summary`: the **suppressed block** is the longest run of 1-Mb windows
  with consensus rate < 25% of the chromosome's mean rate, bridging dips of up to 2 Mb. It agrees
  closely with Song et al. (2016) heterochromatin, which is also given.
- `ma2023_crossover_summary`: breakpoints per RIL and implied crossovers per meiosis.

## 7. Known limitations

- All maps come from RILs or F2s, which average male and female meioses: **no sex-specific soybean
  maps were found**, and none are included.
- Crossover interference is not estimated here. Maps built with Kosambi assume some interference;
  simulators that place crossovers independently (Haldane) reproduce the cM per chromosome but
  over-produce close double crossovers.
- Hotspot-scale (< 100 kb) structure is only resolved by the hotspot table and the 600K data;
  the 100-kb consensus is an interpolation.
- Legacy maps have inconsistent linkage-group naming and few anchors, and the population / citation
  of most small SoyBase maps is not recorded in the data store (marked as inferred in `config/maps.yaml`).

## Maps not included

| Map | Why not (yet) |
|---|---|
| SoyNAM composite and 39 family maps (Song et al. 2017 Plant Genome, SoyNAM6K) | Licence CC BY-NC-ND and the supplements are only on the publisher site; would add 39 _G. max_ populations. Good next addition if redistribution is acceptable. |
| Other published biparental GBS / SNP maps (many QTL papers) | Not in a public machine-readable form found so far; add through `config/sources.yaml`. |
| LD-based (population-genetic) recombination maps from resequencing panels | Different quantity (historical, scaled by Ne); worth adding as a separate table. |

## Licences

| Source | Licence |
|---|---|
| SoyBase / LegumeInfo Data Store (legacy maps, GmConsensus 4.0, marker GFF3s, genome FASTA) | public data, licence "Open" in the data-store READMEs |
| Song et al. 2016 BMC Genomics 17:33 | CC BY 4.0 (article); CC0 for data |
| McConaughy et al. 2023 G3 13:jkad075 | CC BY 4.0 |
| Ma et al. 2023 Plant Biotechnol J 21:606 | CC BY-NC-ND 4.0: supplement kept unmodified; breakpoints, Ma2023 maps and the consensus derived from them are factual summaries for non-commercial use with citation |
