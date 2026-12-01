# HACCORD

**HACCORD** (**H**aplotype-based **A**cross-**C**hromosome **C**lassification **O**f **R**elated **D**yads)

`HACCORD.R` loads phased genotype (hap) files, computes MAF (or reads a MAF file), builds haplotype-concordance features, fits a 2-component equal-covariance GMM on `(Smax, Smin)`, and writes these three PDFs:

| File |
|------|
| `ellipses.pdf` |
| `page2.pdf` |
| `page2_ylog.pdf` |

## Speed note

The pure-R feature path in `HACCORD.R` (loading haps, MAF, and the four hap×hap π̂ matrices) **can be considerably slower** than the C program `GTNA.cpp` in this repository. **Using `GTNA.cpp` requires expert knowledge** (packed genome encoding, build flags, and per-pair invocation). Most users should stay with `HACCORD.R`, which reads the `snp_id pos allele0 allele1 hap0 hap1` hap files directly.

```bash
# faster feature builder — expert use only (packed genome format; see GTNA.cpp)
g++ -O2 -o GTNA GTNA.cpp
./GTNA genome1.txt genome2.txt MAF.txt numtrio UKBID1 UKBID2 ID1 ID2 age1 age2 type outfile
```

## Requirements

- R ≥ 4.0
- Package [`mvtnorm`](https://cran.r-project.org/package=mvtnorm)

```r
install.packages("mvtnorm")
```

## Usage

```bash
Rscript HACCORD.R --entries entries.txt --hap-dir haps/ --maf MAF.txt
Rscript HACCORD.R --entries entries.txt --hap-dir haps/ --maf MAF.txt --n-pop 435188 --outdir figures/
Rscript HACCORD.R --entries entries.txt --hap-dir haps/ --calc-maf --outdir figures/
```

### Entry file (`ID1 ID2 STATUS`)

Whitespace-separated; header optional:

```
ID1 ID2 STATUS
toyA toyB HS
toyC toyD AV
```

- `ID1` / `ID2` — individual IDs; hap files are looked up under `--hap-dir` as `ID.hap`, `ID`, or `ID.txt`
- `STATUS` — `HS` (half-sib) or `AV` (avuncular)

Toy: `examples/toy_entries.txt` with hap files in `examples/`.

### Hap file format (toy example)

One SNP per line, whitespace-separated:

```
snp_id  pos  allele0  allele1  hap0  hap1
```

- `hap0` / `hap1` are allele codes `0` or `1` (`0` = `allele0`, `1` = `allele1`)
- Genotype class: `0 0` CHom, `0 1` / `1 0` Het, `1 1` RHom

Two individuals (same SNPs; different hap0/hap1):

`examples/toyA.hap`

```
rs55907810 53484 A G 1 1
rs35145335 60086 A G 0 0
rs73044933 63507 A G 0 0
rs59889022 84356 A G 0 1
rs11771409 88730 A G 1 0
rs10435479 92525 A G 0 0
rs7786521 98406 A G 0 1
rs35439278 100013 A G 1 0
rs7787870 115454 A G 1 1
rs10271853 118745 A G 1 1
```

`examples/toyB.hap`

```
rs55907810 53484 A G 0 0
rs35145335 60086 A G 1 1
rs73044933 63507 A G 0 1
rs59889022 84356 A G 1 0
rs11771409 88730 A G 0 0
rs10435479 92525 A G 1 0
rs7786521 98406 A G 1 1
rs35439278 100013 A G 0 1
rs7787870 115454 A G 0 0
rs10271853 118745 A G 1 0
```

Pair them in the entries file as `toyA toyB HS` (see `examples/toy_entries.txt`).

### MAF file format (toy example)

Match SNPs by `snp_id`. Allele count is for allele code **1** (`allele1` in the hap file):

```
snp_id  allele_count
```

`p = allele_count / (n_pop * 2)`; default `n_pop = 435188`.  
Also accepted: `snp_id pos allele_count`.

Toy `examples/toy_MAF.txt` (tiny demo counts; not a real panel):

```
rs55907810 100000
rs35145335 200000
rs73044933 150000
rs59889022 80000
rs11771409 120000
rs10435479 90000
rs7786521 110000
rs35439278 95000
rs7787870 130000
rs10271853 140000
```

### Features

Per SNP, four hap×hap contributions are binned into a 3×3 genotype grid, scaled by `1/(2N)`, then ordered as max / opposite (`00↔11`, `01↔10`) / remaining_max / remaining_min. Axes used by the mixture:

```
D    = max_1 + max_9 + max_7 + max_3
Smax = sum_pihat_max_5 / D
Smin = min(max_5, rem_max_5, rem_min_5, opposite_5) / D
```

### Fit

- 1 repeat × 50 random starts (seed 1)
- Shared covariance (EEE), ridge `1e-6`
- HS component = larger mean `Smax` and more negative mean `Smin`

## Typical AI adaptation requests

Clone the repo and ask an AI assistant to adapt `HACCORD.R` to your data. Example asks:

| Goal | How you might ask |
|------|-------------------|
| Hap format | “my hap files are `chr pos a0 a1` with no SNP ids — can you make HACCORD read that and merge on chr+pos?” |
| Hap naming | “my haps are named `UKB_{ID}_chr{N}.hap` under the hap folder — can you resolve ID1/ID2 that way?” |
| Entries file | “my pairs file is `id1,id2,label` with halfsib/avuncular — can you map those to HS/AV?” |
| MAF | “i have a PLINK `.frq` for MAF — can HACCORD read that and match by SNP?” |
| One chromosome | “can you add `--chr 7` so we only use that chromosome?” |
| EM starts | “use 20 random starts instead of 50” |
| Outputs | “rename the pdfs to `haccord_ellipses.pdf` / `haccord_hist.pdf` and skip the ylog one” |
| Unlabeled pairs | “allow STATUS `UNK` for unlabeled pairs; still put them in the fit” |
| Parallel pairs | “this is slow on Windows — can you parallelize the pair loop?” |

More examples: [`AI_REQUESTS.md`](AI_REQUESTS.md).

## Clone

```bash
git clone https://github.com/emmanuelsapin/HACCORD.git
cd HACCORD
```

