# Typical AI requests for adapting HACCORD

Clone this repo, open it in an AI coding assistant, and ask in your own words to adapt `HACCORD.R` to your data.

Defaults today:

- Entries: `ID1 ID2 STATUS` with `HS` or `AV`
- Hap panel with all individuals: `indiv snp_id pos allele0 allele1 hap0 hap1`
  (`--haps` one file, or `--haps-dir` one file per chromosome stacked)
- MAF: `snp_id allele_count`, `p = count / (n_pop * 2)`
- Fit: 1 × 50 starts; PDFs `ellipses.pdf`, `page2.pdf`, `page2_ylog.pdf`

---

## Hap file layout

```
my hap file looks like this (all people in one file):

<paste 5–10 lines>

can you make HACCORD.R read that instead of the default format?
same plots afterward is fine
```

```
my haps don't have the A G columns — just indiv snp_id pos hap0 hap1
can you adapt the reader? allele 1 should still be what MAF counts
```

```
i have one hap file per chromosome already — does --haps-dir work with
names like chr1.hap … chr22.hap?
```

## Entries / labels

```
my pair list is a TSV with person_a, person_b, rel
and rel is HALFSIB or AVUNCULAR — can you map those to HS/AV?
```

```
i also have age difference in a 4th column — can you write
ID1 ID2 STATUS Smax Smin P_HS AGE_DIFF to a tsv next to the pdfs?
don't change the mixture features yet
```

```
some pairs are unknown — can STATUS be HS, AV, or UNK?
UNK should stay unlabeled (gray), still go into the EM fit,
but not set the ellipse centers
```

## MAF / SNP filters

```
my MAF is a PLINK .frq (CHR SNP A1 A2 MAF …)
can you read that and match on SNP? frequency is already MAF so no --n-pop
```

```
can you add --min-maf 0.01 and --max-maf 0.5 after MAF is loaded?
```

```
i have a keep.txt with one snp_id per line — only use those SNPs
```

## Runtime / scale

```
feature building is really slow on my Windows machine —
can you speed up the pair loop in HACCORD.R without changing the math?
```

```
can you add --n-cores N so pair features run in parallel on Windows?
```

```
can you cache parsed hap panels as RDS so reruns are faster?
```

## Outputs / fit knobs

```
i don't need page2_ylog.pdf — just ellipses.pdf and page2.pdf
```

```
use 100 random starts and seed 42 instead of 50 / seed 1
```

```
also write a tsv with ID1 ID2 STATUS Smax Smin P_HS next to the pdfs
```

## Wiring your data

```
here's my folder layout:

<describe paths>

what's the exact Rscript command i should run?
and can you draft an entries.txt from this ID list?
```

```
my hap file uses .phased instead of .hap but the columns are the same — accept that
```
