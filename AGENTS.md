# Guide for AI agents and scripts

This repository is a **data store of soybean genetic linkage maps** plus tables derived from them.
Everything is plain TSV (some gzip-compressed), so it can be read with pandas, R, or `zcat | awk`.
Use it to answer questions about soybean genetic map lengths, marker positions, recombination
rates along the genome, and to parameterise recombination in simulations.

## Start here

1. `data/catalog.json`: every table with path, row count, primary key, columns and a description.
2. `schema/tables.yaml`: definition of every column. Read it before interpreting a column.
3. `data/SUMMARY.md`: list of maps and per-chromosome headline numbers.
4. `docs/METHODS.md` (how derived numbers were computed) and `docs/SIMULATION.md` (simulator recipes).

## Which table answers which question

| Question | Table | Key columns |
|---|---|---|
| Which maps exist, what population / marker system / licence / citation? | `data/maps/maps.tsv` | `map_id`, `map_type`, `population`, `marker_system`, `licence`, `doi` |
| Where is marker X in map Y (cM) and in the genome (bp)? | `data/maps/markers.tsv.gz` | `map_id`, `marker`, `cM`, `pos_gnm1..pos_gnm6` |
| Physical position of a marker on any Wm82 assembly; convert between assembly versions | `data/markers/marker_positions.tsv.gz` | `marker`, `aliases`, `chrom_gnmN`, `pos_gnmN` |
| One consensus genetic position for a marker | `data/derived/consensus_map.tsv.gz` | `marker`, `pos_gnm2`, `consensus_cM` |
| cM of each chromosome, cM/Mb, crossovers per meiosis, pericentromere | `data/derived/chromosome_recombination_summary.tsv` | `consensus_cM`, `mean_cM_per_Mb`, `suppressed_start_bp/end_bp` |
| Recombination rate along a chromosome | `data/derived/recombination_windows_<gnmN>_1Mb.tsv` or `_100kb.tsv.gz` | `start`, `end`, `rate_cM_per_Mb`, `cM_start` |
| Genetic map file for msprime / SLiM | `data/derived/simulation/genetic_map_<gnmN>.tsv` | `rate_per_bp_per_generation` |
| Genetic positions of SoySNP50K / 6K SNPs | `data/derived/simulation/soysnp50k_consensus_cM.tsv.gz` | `marker` (ss id), `consensus_cM` |
| How do crosses differ? | `data/derived/chromosome_cM_by_map.tsv`, `recombination_windows_by_map_gnm2_1Mb.tsv.gz`, `ma2023_crossover_summary.tsv` | |
| Map quality: lengths, densities, gaps | `data/derived/map_summary.tsv`, `map_chromosome_summary.tsv`, `gaps.tsv` | |
| Individual crossovers in RILs | `data/crossovers/ma2023_breakpoints.tsv.gz` | `map_id`, `line`, `mid_bp_gnm2` |
| Recombination hotspots | `data/reference/hotspots_mcconaughy2023.tsv` | `pos_gnm2`, `rate_cM_per_Mb` |
| Chromosome lengths, repeat / GC content | `data/reference/chromosomes.tsv`, `genome_windows_100kb.tsv.gz` | |

## Identifiers and conventions

- **Chromosomes** are always `Gm01`..`Gm20`. Classical linkage groups (A1, A2, B1, B2, C1, C2, D1a,
  D1b, D2, E, F, G, H, I, J, K, L, M, N, O) are in `data/reference/chromosomes.tsv` (`classical_lg`);
  e.g. D1a = Gm01, G = Gm18.
- **Assemblies**: `gnm1` = Glyma1.01 (Wm82.a1), `gnm2` = Wm82.a2.v1 (primary; native coordinates
  of most sources), `gnm4` = Wm82.a4.v1, `gnm5` = Wm82 assembly 5 (LegumeInfo naming), `gnm6` =
  Wm82.a6.v1 (Williams 82 ISU-01). Columns are suffixed accordingly (`pos_gnm4`).
- **SoySNP50K SNPs** are keyed by ss id (`ss715578923`); the `BARC_1.01_Gm01_29658_A_G` style ids
  are in `aliases`. GmConsensus 4.0 SNPs use `BARC-0xxxxx-xxxxx`; SSRs use `Satt`, `Sat_`, `Sct_`,
  `BARCSOYSSR_NN_NNNN`.
- `map_id` joins `maps.tsv` to every other table.
- Window tables are 0-based half-open `[start, end)`; marker positions are as in the source GFF3 (1-based).
- cM in `markers.tsv.gz` are each map's own scale. Only `consensus_*` columns are on the common scale.

## Caveats to tell users

- **Licences differ by map** (`maps.tsv` → `licence`). Ma et al. 2023 data are CC BY-NC-ND 4.0; the
  consensus includes them, so flag non-commercial use and citation when recommending the consensus.
- The legacy SoyBase maps (RFLP / RAPD / early SSR) are mostly not anchored to the genome, some are
  partial, and their population and publication are often not recorded (`notes` says "Inferred").
- `Ma2023_*` maps are **estimates made here** from published crossover breakpoints (not maps the
  authors published as marker positions); they are grids of points every 250 kb.
- Consensus genetic distances depend on the input maps and weights (`consensus_inputs.tsv`). Give
  the range across maps (`rate_min_map`, `rate_max_map`, `chromosome_cM_by_map.tsv`) when precision matters.
- No sex-specific maps and no interference estimates are included (none found for soybean).
- Some short Wm82.a2.v1 segments behave like assembly or allele-coding errors in several
  populations (`data/crossovers/ma2023_artefact_segments.tsv`).

## Changing the data

- New source: add it to `config/sources.yaml`, run `python scripts/fetch_sources.py --only <id>` (or the
  "Fetch raw sources" workflow), add metadata to `config/maps.yaml` and a parser in `scripts/build_maps.py`.
- Rebuild and validate: `python scripts/build.py`. New or changed columns must be documented in
  `schema/tables.yaml` (`scripts/validate.py` fails otherwise). Do not edit derived tables by hand.
