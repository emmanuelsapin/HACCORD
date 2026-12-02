# HACCORD

**HACCORD** (**H**aplotype-based **A**cross-**C**hromosome **C**lassification **O**f **R**elated **D**yads)

`HACCORD.R` loads a phased genotype (hap) panel, computes MAF (or reads a MAF file), builds the haplotype-sharing features $(S_{\max}, S_{\min})$, fits a 2-component equal-covariance GMM, and writes these three PDFs:

| File |
|------|
| `ellipses.pdf` |
| `page2.pdf` |
| `page2_ylog.pdf` |

## Speed note

The pure-R feature path in `HACCORD.R` (loading haps, MAF, and the four hap×hap π̂ matrices) **can be considerably slower** than the C program `GTNA.cpp` in this repository. **Using `GTNA.cpp` requires expert knowledge** (packed genome encoding, build flags, and per-pair invocation). Most users should stay with `HACCORD.R`, which reads a single multi-individual hap file directly.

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
# one genome-wide hap file (all individuals)
Rscript HACCORD.R --entries entries.txt --haps haps.txt --maf MAF.txt

# one hap file per chromosome (same columns; stacked)
Rscript HACCORD.R --entries entries.txt --haps-dir haps_by_chr/ --maf MAF.txt

Rscript HACCORD.R --entries entries.txt --haps haps.txt --maf MAF.txt --n-pop 435188 --outdir figures/
Rscript HACCORD.R --entries entries.txt --haps haps.txt --calc-maf --outdir figures/
```

### Entry file (`ID1 ID2 STATUS`)

Whitespace-separated; header optional:

```
ID1 ID2 STATUS
toyA toyB HS
toyA toyC AV
```

- `ID1` / `ID2` — individual IDs that appear in the hap file
- `STATUS` — `HS` (half-sib) or `AV` (avuncular)

Toy: `examples/toy_entries.txt`.

### Hap file format (toy example)

All individuals share the same panel layout. One SNP per line:

```
indiv  snp_id  pos  allele0  allele1  hap0  hap1
```

- `hap0` / `hap1` are allele codes `0` or `1` (`0` = `allele0`, `1` = `allele1`)
- Genotype class: `0 0` CHom, `0 1` / `1 0` Het, `1 1` RHom
- **One file:** `--haps haps.txt` (genome-wide)
- **One file per chromosome:** `--haps-dir haps_by_chr/` — every `.hap`/`.txt`/`.tsv`/`.phased` file in that folder is read and stacked (same columns; SNPs must not overlap across files)

Toy `examples/toy_haps.hap` (three individuals × three SNPs):

```
toyA rs55907810 53484 A G 1 1
toyA rs35145335 60086 A G 0 0
toyA rs59889022 84356 A G 0 1
toyB rs55907810 53484 A G 0 0
toyB rs35145335 60086 A G 1 1
toyB rs59889022 84356 A G 1 0
toyC rs55907810 53484 A G 1 0
toyC rs35145335 60086 A G 0 1
toyC rs59889022 84356 A G 1 1
```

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
rs59889022 80000
```

### Features

For each pair, four haplotype–haplotype similarities $\hat{\pi}^{hh}_{uv}$ ($u,v \in \{A,B\}$) decompose diploid $\hat{\pi}$:

$$
\hat{\pi}^{hh}_{uv}
=
\frac{1}{m}
\sum_{k=1}^{m}
\frac{(h^{u}_{ki}-p_k)(h^{v}_{kj}-p_k)}{2\,p_k(1-p_k)}
$$

Labels are fixed so $\hat{\pi}^{hh}_{AA}$ is largest and $\hat{\pi}^{hh}_{BA}\ge\hat{\pi}^{hh}_{AB}$. Restricting the sum to Hom–Hom SNPs yields the phase-independent baseline $\hat{\pi}^{hh}|_{\mathrm{HomHom}}$. Restricting to Het–Het SNPs yields four values $\hat{\pi}^{hh}_{uv}|_{\mathrm{HetHet}}$. The mixture axes are:

$$
S_{\max}
=
\frac{\hat{\pi}^{hh}_{AA}|_{\mathrm{HetHet}}}{\hat{\pi}^{hh}|_{\mathrm{HomHom}}}
,\qquad
S_{\min}
=
\frac{\min\bigl(
\hat{\pi}^{hh}_{AB}|_{\mathrm{HetHet}},\,
\hat{\pi}^{hh}_{BA}|_{\mathrm{HetHet}},\,
\hat{\pi}^{hh}_{BB}|_{\mathrm{HetHet}}
\bigr)}{\hat{\pi}^{hh}|_{\mathrm{HomHom}}}
$$

with feature vector $x=(S_{\max},S_{\min})$.

### Fit

- 1 repeat × 50 random starts (seed 1)
- Shared covariance (EEE), ridge `1e-6`
- HS component = larger mean $S_{\max}$ and more negative mean $S_{\min}$

## Typical AI adaptation requests

Clone the repo and ask an AI assistant to adapt `HACCORD.R` to your data. Example asks:

| Goal | How you might ask |
|------|-------------------|
| Hap format | “my hap file has columns like this — can you make HACCORD read that?” |
| Hap naming | “my individual IDs in the hap file have a UKB_ prefix — match entries that way” |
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
