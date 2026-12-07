# Using these maps to simulate soybean recombination

## Which table to use

| Need | Table |
|---|---|
| Genetic length of each chromosome (cM, Morgans, crossovers per meiosis) | `data/derived/chromosome_recombination_summary.tsv` (`consensus_cM`, `crossovers_per_meiosis`) |
| Rate along each chromosome for a coalescent / forward simulator | `data/derived/simulation/genetic_map_<assembly>.tsv` (100-kb steps, `rate_per_bp_per_generation`) |
| Coarser landscape, with spread across maps and genome context | `data/derived/recombination_windows_<assembly>_1Mb.tsv` |
| Genetic positions for SoySNP50K / SoySNP6K markers (e.g. founder haplotypes on a chip) | `data/derived/simulation/soysnp50k_consensus_cM.tsv.gz` |
| Genetic position of any physical position | interpolate `cM_start` of the 100-kb windows, or the knots in `marey_knots_gnm2.tsv.gz` |
| Population-specific landscape (a particular cross) | `data/derived/recombination_windows_by_map_gnm2_1Mb.tsv.gz` |
| Variation between crosses (sensitivity analysis) | `rate_min_map` / `rate_max_map` in the window tables; `chromosome_cM_by_map.tsv` |
| Fine-scale hotspots | `data/reference/hotspots_mcconaughy2023.tsv` |

Pick the assembly your genotypes are on: `gnm2` = Wm82.a2.v1 (native coordinates of most sources),
`gnm4` = Wm82.a4.v1, `gnm6` = Wm82.a6.v1, `gnm1` = Glyma1.01, `gnm5` = Wm82 assembly 5. Genetic
lengths are the same on every assembly; only the coordinates change.

Two consensus versions are given: all 11 maps (default columns), and _G. max_ x _G. max_ maps
only (`*_gmax_only*`, about 3% longer), which fits elite-breeding simulations better.

## Biology worth reproducing

- ≈ 25 crossovers per meiosis genome-wide; 1.0–1.65 per chromosome. Chromosome cM barely tracks
  physical length.
- Strong pericentromeric suppression: about half of each chromosome (the `suppressed` block,
  28–59% of bp) carries 2–8% of its cM. Arms average ≈ 5 cM/Mb, pericentromeres ≈ 0.5 cM/Mb.
- Variation between crosses is real but moderate at the genome level (2,200–2,720 cM across maps);
  per chromosome it can be up to 2x, partly sampling noise in ~100-RIL populations.
- Soybean is selfing. A simulator that models selfing explicitly (SLiM, AlphaSimR) needs only the
  meiotic map below. A coalescent model of a selfing population uses an effective rate of about
  `r × (1 − F)` with `F = s / (2 − s)` for selfing rate `s` (Nordborg 2000): for s ≈ 0.99 the
  effective rate is ~2% of the meiotic rate.
- No sex-specific (male vs female) maps exist for soybean; these maps average both.
- Crossover interference is not estimated here (see docs/METHODS.md).

## msprime (Python)

```python
import math, numpy as np, pandas as pd, msprime

m = pd.read_csv("data/derived/simulation/genetic_map_gnm2.tsv", sep="\t")

# one chromosome
c = m[m.chromosome == "Gm01"]
rate_map = msprime.RateMap(position=np.append(c.start_bp, c.end_bp.iloc[-1]),
                           rate=c.rate_per_bp_per_generation.to_numpy())

# all 20 chromosomes in one genome: join them with a log(2) "breakpoint" over 1 bp
# (the multiple-chromosome recipe from the msprime documentation)
pos, rate, off = [0.0], [], 0.0
for ch, c in m.groupby("chromosome", sort=True):
    if rate:
        pos.append(off + 1); rate.append(math.log(2)); off += 1
    pos += list(off + c.end_bp.to_numpy()); rate += list(c.rate_per_bp_per_generation)
    off += c.end_bp.iloc[-1]
genome = msprime.RateMap(position=pos, rate=rate)
ts = msprime.sim_ancestry(samples=20, population_size=10_000, recombination_rate=genome,
                          sequence_length=genome.sequence_length, random_seed=1)
```

## SLiM (Eidos)

Write the rate map once (Python), then read it in SLiM:

```python
m = pd.read_csv("data/derived/simulation/genetic_map_gnm2.tsv", sep="\t")
c = m[m.chromosome == "Gm01"]
pd.DataFrame({"end": c.end_bp - 1, "rate": c.rate_per_bp_per_generation}).to_csv("Gm01_rates.tsv", sep="\t", index=False)
```

```
initialize() {
    lines = readFile("Gm01_rates.tsv")[1:];
    ends  = asInteger(sapply(lines, "strsplit(applyValue, '\t')[0];"));
    rates = asFloat(sapply(lines, "strsplit(applyValue, '\t')[1];"));
    initializeRecombinationRate(rates, ends);   // ends are 0-based, inclusive
    ...
}
1 early() { sim.addSubpop("p1", 1000); p1.setSelfingRate(0.99); }
```

For several chromosomes in one SLiM genome, concatenate them and insert a 1-bp interval with
rate 0.5 between chromosomes (or use the multi-chromosome support of recent SLiM versions).

## AlphaSimR (R)

AlphaSimR places loci on a genetic map in **Morgans**. To use real SoySNP50K positions:

```r
library(readr); library(AlphaSimR)
snp <- read_tsv("data/derived/simulation/soysnp50k_consensus_cM.tsv.gz")
snp <- snp[!is.na(snp$pos_gnm2), ]
snp <- snp[order(snp$chromosome, snp$consensus_cM, snp$pos_gnm2), ]
genMap <- lapply(split(snp, snp$chromosome), function(d) {
  x <- d$consensus_cM / 100; names(x) <- d$marker; x })
# haplotypes: a list (one matrix per chromosome, rows = haplotypes, columns = genMap order)
# founders <- newMapPop(genMap, haplotypes)
# SP <- SimParam$new(founders)
```

For quick uniform-rate simulations (e.g. `runMacs`), use each chromosome's length in Morgans from
`chromosome_recombination_summary.tsv` (`consensus_cM / 100`) rather than one value for all
chromosomes. AlphaSimR also has a crossover-interference setting (see `?SimParam`); no
soybean-specific value is provided here.

## Other tools

- **PLINK / SHAPEIT / Beagle style maps** (`chr pos cM`): take `soysnp50k_consensus_cM.tsv.gz`
  (`chromosome`, `pos_<assembly>`, `consensus_cM`) or interpolate `cM_start` of the 100-kb windows
  at your marker positions.
- **Interpolating any position** (Python):
  `np.interp(bp, w.start, w.cM_start)` on one chromosome of `recombination_windows_<asm>_100kb.tsv.gz`
  (append the last `end`/`cM_end` pair to cover the chromosome end).
