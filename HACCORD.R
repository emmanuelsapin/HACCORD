#!/usr/bin/env Rscript
# =============================================================================
# HACCORD.R
# Haplotype-based Across-Chromosome Classification Of Related Dyads
# =============================================================================
#
# Writes these three PDFs under --outdir (default: current directory):
#   ellipses.pdf
#   page2.pdf
#   page2_ylog.pdf
#
# Primary usage:
#   Rscript HACCORD.R --entries entries.txt --haps haps.txt --maf MAF.txt [--outdir DIR]
#   Rscript HACCORD.R --entries entries.txt --haps-dir haps_by_chr/ --maf MAF.txt
#   Rscript HACCORD.R --entries entries.txt --haps haps.txt --calc-maf [--outdir DIR]
#
# entries.txt (whitespace-separated; header optional):
#   ID1 ID2 STATUS
# where ID1/ID2 match the individual column in the hap panel, and STATUS is HS or AV.
#
# Hap panel (all individuals together). One SNP per line:
#   indiv  snp_id  pos  allele0  allele1  hap0  hap1
# Example:
#   toyA rs55907810 53484 A G 1 1
# Use --haps for one genome-wide file, or --haps-dir for one file per chromosome
# (same columns; every file is read and stacked).
# hap0/hap1 are 0/1 allele codes (0 = allele0, 1 = allele1).
# Genotype class: 0+0 CHom, 0+1/1+0 Het, 1+1 RHom.
#
# MAF.txt format (match by snp_id):
#   snp_id  allele_count
#   p = allele_count / (n_pop * 2); default n_pop = 435188.
#   allele_count is the count of allele code 1 (allele1 column in the hap file).
# --calc-maf instead estimates p from all individuals in --haps.
#
# Features (paper notation): four haplotype–haplotype similarities π̂^hh_uv,
# labeled so π̂^hh_AA is largest and π̂^hh_BA ≥ π̂^hh_AB. Then
#   S_max = π̂^hh_AA|HetHet / π̂^hh|HomHom
#   S_min = min(π̂^hh_AB, π̂^hh_BA, π̂^hh_BB | HetHet) / π̂^hh|HomHom
#   x = (S_max, S_min)
#
# Fit: 2-component EEE EM, 1 repeat × 50 starts.
#
# NOTE: This pure-R feature path can be considerably slower than GTNA.cpp.
# Using GTNA.cpp requires expert knowledge; most users should use this R script.
#
# Depends: mvtnorm
# =============================================================================

HACCORD_VERSION <- "2026.12.01.7"
HACCORD_REP_INDEX <- 1L
HACCORD_N_REPEATS <- 1L
HACCORD_N_STARTS <- 50L
HACCORD_SEED <- 1L
HACCORD_MAXIT <- 2000L
HACCORD_TOL <- 1e-6
HACCORD_RIDGE <- 1e-6
HACCORD_CUTOFF <- 0.5
HACCORD_DEFAULT_NPOP <- 435188L

fail <- function(...) {
  cat("ERROR: ", paste0(...), "\n", sep = "")
  quit(save = "no", status = 1L)
}

# ---- args --------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_opt <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i >= length(args)) fail("missing value after ", flag)
  args[[i + 1L]]
}
has_flag <- function(flag) !is.na(match(flag, args))

if (length(args) < 1L) {
  fail(
    "usage:\n",
    "  Rscript HACCORD.R --entries entries.txt --haps haps.txt --maf MAF.txt [--n-pop N] [--outdir DIR]\n",
    "  Rscript HACCORD.R --entries entries.txt --haps-dir DIR --maf MAF.txt [--n-pop N] [--outdir DIR]\n",
    "  Rscript HACCORD.R --entries entries.txt --haps haps.txt --calc-maf [--outdir DIR]"
  )
}

entries_path <- get_opt("--entries", get_opt("--pairs", if (!startsWith(args[[1L]], "-")) args[[1L]] else NULL))
if (is.null(entries_path) || !nzchar(entries_path)) fail("need --entries entries.txt")
haps_path <- get_opt("--haps", NULL)
haps_dir <- get_opt("--haps-dir", NULL)
out_dir <- get_opt("--outdir", ".")
maf_path <- get_opt("--maf", NULL)
n_pop <- as.integer(get_opt("--n-pop", as.character(HACCORD_DEFAULT_NPOP)))
calc_maf <- has_flag("--calc-maf")

if (!file.exists(entries_path)) fail("entries file not found: ", entries_path)
have_haps <- !is.null(haps_path) && nzchar(haps_path)
have_haps_dir <- !is.null(haps_dir) && nzchar(haps_dir)
if (have_haps == have_haps_dir) {
  fail("pass exactly one of --haps FILE or --haps-dir DIR")
}
if (have_haps && !file.exists(haps_path)) fail("haps file not found: ", haps_path)
if (have_haps_dir && !dir.exists(haps_dir)) fail("haps-dir not found: ", haps_dir)
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  fail("cannot create outdir: ", out_dir)
}
if (!requireNamespace("mvtnorm", quietly = TRUE)) {
  fail("package mvtnorm is required (install.packages(\"mvtnorm\"))")
}
if (!is.finite(n_pop) || n_pop < 1L) fail("--n-pop must be a positive integer")

cat("HACCORD ", HACCORD_VERSION, "\n", sep = "")
cat("entries: ", normalizePath(entries_path, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (have_haps) {
  cat("haps:    ", normalizePath(haps_path, winslash = "/", mustWork = FALSE), "\n", sep = "")
} else {
  cat("haps-dir:", normalizePath(haps_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
}
cat("outdir:  ", normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")

# entries: ID1 ID2 STATUS (header optional). STATUS is HS or AV.
entries_raw <- utils::read.table(
  entries_path, header = FALSE, stringsAsFactors = FALSE,
  comment.char = "", quote = "", fill = TRUE
)
if (nrow(entries_raw) < 1L) fail("entries file is empty")
if (ncol(entries_raw) < 3L) fail("entries file needs 3 columns: ID1 ID2 STATUS")
# drop optional header
hdr1 <- toupper(trimws(as.character(entries_raw[1L, 1L])))
hdr3 <- toupper(trimws(as.character(entries_raw[1L, 3L])))
if (hdr1 %in% c("ID1", "ID_1", "IND1") || hdr3 %in% c("STATUS", "LABEL", "TYPE")) {
  entries_raw <- entries_raw[-1L, , drop = FALSE]
}
if (nrow(entries_raw) < 1L) fail("entries file has no data rows")
df <- data.frame(
  ID1 = trimws(as.character(entries_raw[[1L]])),
  ID2 = trimws(as.character(entries_raw[[2L]])),
  STATUS = toupper(trimws(as.character(entries_raw[[3L]]))),
  stringsAsFactors = FALSE
)
bad_status <- !df$STATUS %in% c("HS", "AV")
if (any(bad_status)) {
  fail(
    "STATUS must be HS or AV; bad rows: ",
    paste(which(bad_status), collapse = ",")
  )
}

feat_need <- c(
  "sum_pihat_max_1", "sum_pihat_max_3", "sum_pihat_max_5", "sum_pihat_max_7",
  "sum_pihat_max_9", "sum_pihat_remaining_max_5", "sum_pihat_remaining_min_5",
  "sum_pihat_opposite_5"
)

# ---- hap I/O + MAF + features ------------------------------------------------
# Panel columns: indiv snp_id pos allele0 allele1 hap0 hap1
# --haps: one genome-wide file; --haps-dir: one file per chromosome (stacked).
read_one_haps_file <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  if (!file.exists(path)) fail("haps file not found: ", path)
  raw <- utils::read.table(
    path, header = FALSE,
    col.names = c("indiv", "snp", "pos", "allele0", "allele1", "a0", "a1"),
    colClasses = c("character", "character", "numeric", "character", "character",
                   "integer", "integer"),
    comment.char = "", quote = "", stringsAsFactors = FALSE,
    fill = TRUE
  )
  if (ncol(raw) < 7L) {
    fail(
      "haps file must have 7 columns (indiv snp_id pos allele0 allele1 hap0 hap1): ",
      path
    )
  }
  if (toupper(trimws(raw$indiv[1L])) %in% c("INDIV", "ID", "IND", "SAMPLE") ||
      toupper(trimws(raw$snp[1L])) %in% c("SNP", "SNP_ID", "RSID", "MARKER")) {
    raw <- raw[-1L, , drop = FALSE]
  }
  raw$indiv <- trimws(as.character(raw$indiv))
  raw$snp <- trimws(as.character(raw$snp))
  raw$a0 <- as.integer(raw$a0)
  raw$a1 <- as.integer(raw$a1)
  ok <- nzchar(raw$indiv) & nzchar(raw$snp) & is.finite(raw$pos) &
    is.finite(raw$a0) & is.finite(raw$a1) &
    raw$a0 %in% c(0L, 1L) & raw$a1 %in% c(0L, 1L)
  raw <- raw[ok, , drop = FALSE]
  if (nrow(raw) < 1L) fail("no valid rows in haps file: ", path)
  raw$cat <- raw$a0 + raw$a1
  raw
}

read_haps_panel <- function(haps_path = NULL, haps_dir = NULL) {
  files <- character(0)
  if (!is.null(haps_path) && nzchar(haps_path)) {
    files <- haps_path
  } else {
    files <- list.files(
      haps_dir,
      pattern = "\\.(hap|txt|tsv|phased)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    files <- sort(files)
    if (length(files) < 1L) {
      fail("no .hap/.txt/.tsv/.phased files in haps-dir: ", haps_dir)
    }
  }
  parts <- vector("list", length(files))
  for (i in seq_along(files)) {
    cat("  reading ", basename(files[[i]]), "\n", sep = "")
    parts[[i]] <- read_one_haps_file(files[[i]])
  }
  raw <- do.call(rbind, parts)
  rownames(raw) <- NULL
  dup <- duplicated(paste(raw$indiv, raw$snp, sep = "\r"))
  if (any(dup)) {
    fail(
      "duplicate indiv+snp_id after stacking haps (",
      sum(dup), " rows); check chromosome files for overlapping SNPs"
    )
  }
  cat(
    "haps panel: files=", length(files),
    " individuals=", length(unique(raw$indiv)),
    " SNPs=", length(unique(raw$snp)),
    " rows=", nrow(raw), "\n", sep = ""
  )
  raw
}

haps_panel <- read_haps_panel(
  haps_path = if (have_haps) haps_path else NULL,
  haps_dir = if (have_haps_dir) haps_dir else NULL
)
need_ids <- unique(c(df$ID1, df$ID2))
miss_ids <- need_ids[!need_ids %in% unique(haps_panel$indiv)]
if (length(miss_ids) > 0L) {
  fail("IDs in entries missing from haps file: ", paste(miss_ids, collapse = ", "))
}

indiv_slice <- function(panel, indiv) {
  g <- panel[panel$indiv == indiv, , drop = FALSE]
  if (nrow(g) < 1L) fail("no SNPs for individual: ", indiv)
  data.frame(
    snp = g$snp,
    a0 = g$a0, a1 = g$a1, cat = g$cat,
    stringsAsFactors = FALSE
  )
}

# MAF table: data.frame(snp, p) with 0 < p < 1 (frequency of allele code 1)
load_maf_file <- function(path, n_pop) {
  if (!file.exists(path)) fail("MAF file not found: ", path)
  first <- scan(path, what = character(), nmax = 3L, quiet = TRUE, comment.char = "")
  if (length(first) < 2L) fail("MAF file is empty: ", path)
  peek2 <- suppressWarnings(as.numeric(first[[2L]]))
  if (length(first) >= 3L && is.finite(peek2) &&
      !grepl("^[ACGTNacgtn]$", first[[2L]])) {
    peek3 <- suppressWarnings(as.numeric(first[[3L]]))
    if (is.finite(peek3)) {
      maf <- utils::read.table(
        path, header = FALSE, col.names = c("snp", "pos", "count"),
        colClasses = c("character", "numeric", "numeric"),
        comment.char = "", quote = "", stringsAsFactors = FALSE
      )
      maf <- maf[, c("snp", "count")]
    } else {
      maf <- utils::read.table(
        path, header = FALSE, col.names = c("snp", "count"),
        colClasses = c("character", "numeric"),
        comment.char = "", quote = "", stringsAsFactors = FALSE
      )
    }
  } else {
    maf <- utils::read.table(
      path, header = FALSE, col.names = c("snp", "count"),
      colClasses = c("character", "numeric"),
      comment.char = "", quote = "", stringsAsFactors = FALSE
    )
  }
  maf$snp <- trimws(as.character(maf$snp))
  ok <- nzchar(maf$snp) & is.finite(maf$count)
  maf <- maf[ok, , drop = FALSE]
  if (nrow(maf) < 1L) fail("no valid rows in MAF file: ", path)
  if (anyDuplicated(maf$snp)) fail("duplicate snp_id in MAF file: ", path)
  maf$p <- maf$count / (as.numeric(n_pop) * 2.0)
  bad <- !is.finite(maf$p) | maf$p <= 0 | maf$p >= 1
  if (any(bad)) {
    cat("NOTE: dropping ", sum(bad), " MAF rows with p not in (0,1)\n", sep = "")
    maf <- maf[!bad, , drop = FALSE]
  }
  if (nrow(maf) < 1L) fail("no usable MAF rows after filtering")
  maf[, c("snp", "p")]
}

calc_maf_from_panel <- function(panel) {
  if (length(unique(panel$indiv)) < 2L) fail("--calc-maf needs >=2 individuals in --haps")
  cat("calculating MAF from haps panel...\n")
  allele_sum <- tapply(panel$a0 + panel$a1, panel$snp, sum)
  n_chrom <- tapply(rep(2.0, nrow(panel)), panel$snp, sum)
  snps <- names(allele_sum)
  p <- as.numeric(allele_sum[snps]) / as.numeric(n_chrom[snps])
  maf <- data.frame(snp = snps, p = p, stringsAsFactors = FALSE)
  bad <- !is.finite(maf$p) | maf$p <= 0 | maf$p >= 1
  if (any(bad)) maf <- maf[!bad, , drop = FALSE]
  if (nrow(maf) < 1L) fail("MAF from haps produced no usable SNPs")
  cat("MAF SNPs usable: ", nrow(maf), "\n", sep = "")
  maf
}

# Four hap×hap π̂ matrices + max/opposite/remaining ordering.
pair_sum_pihat_features <- function(g1, g2, maf) {
  # g1/g2: snp, a0/a1/cat renamed below
  m <- merge(merge(g1, g2, by = "snp"), maf, by = "snp")
  if (nrow(m) < 1L) fail("pair has no SNPs overlapping both haps and MAF")
  p <- m$p
  den <- p * (1.0 - p)
  ok <- is.finite(den) & den > 0
  m <- m[ok, , drop = FALSE]
  p <- m$p
  den <- p * (1.0 - p)
  if (nrow(m) < 1L) fail("pair has no SNPs with usable MAF")

  c00 <- (m$a01 - p) * (m$a02 - p) / den
  c01 <- (m$a01 - p) * (m$a12 - p) / den
  c10 <- (m$a11 - p) * (m$a02 - p) / den
  c11 <- (m$a11 - p) * (m$a12 - p) / den
  cell <- m$cat1 * 3L + m$cat2 + 1L
  if (any(cell < 1L | cell > 9L)) fail("invalid genotype cell index")

  total_nsnps <- nrow(m)
  scale <- 1.0 / (2.0 * total_nsnps)
  acc <- function(contrib) {
    v <- tapply(contrib, cell, sum)
    out <- rep(0.0, 9L)
    idx <- as.integer(names(v))
    out[idx] <- as.numeric(v) * scale
    out
  }
  mats <- list(
    `0` = acc(c00),
    `1` = acc(c01),
    `2` = acc(c10),
    `3` = acc(c11)
  )
  sums <- vapply(mats, sum, numeric(1))
  max_type <- which.max(sums) - 1L
  opp_type <- c(3L, 2L, 1L, 0L)[max_type + 1L]
  rem <- setdiff(0:3, c(max_type, opp_type))
  if (length(rem) != 2L) fail("remaining hap-pair types malformed")
  if (sums[rem[1L] + 1L] >= sums[rem[2L] + 1L]) {
    rem_max <- rem[1L]
    rem_min <- rem[2L]
  } else {
    rem_max <- rem[2L]
    rem_min <- rem[1L]
  }
  mx <- mats[[as.character(max_type)]]
  op <- mats[[as.character(opp_type)]]
  rM <- mats[[as.character(rem_max)]]
  rN <- mats[[as.character(rem_min)]]
  c(
    sum_pihat_max_1 = mx[1L],
    sum_pihat_max_3 = mx[3L],
    sum_pihat_max_5 = mx[5L],
    sum_pihat_max_7 = mx[7L],
    sum_pihat_max_9 = mx[9L],
    sum_pihat_remaining_max_5 = rM[5L],
    sum_pihat_remaining_min_5 = rN[5L],
    sum_pihat_opposite_5 = op[5L]
  )
}

build_features_from_panel <- function(df, panel, maf) {
  n <- nrow(df)
  out <- matrix(NA_real_, nrow = n, ncol = length(feat_need))
  colnames(out) <- feat_need
  for (i in seq_len(n)) {
    s1 <- indiv_slice(panel, df$ID1[[i]])
    s2 <- indiv_slice(panel, df$ID2[[i]])
    g1 <- data.frame(
      snp = s1$snp, a01 = s1$a0, a11 = s1$a1, cat1 = s1$cat,
      stringsAsFactors = FALSE
    )
    g2 <- data.frame(
      snp = s2$snp, a02 = s2$a0, a12 = s2$a1, cat2 = s2$cat,
      stringsAsFactors = FALSE
    )
    feat <- pair_sum_pihat_features(g1, g2, maf)
    out[i, ] <- feat[feat_need]
    if (i %% 10L == 0L || i == n) {
      cat("  features ", i, "/", n, "\n", sep = "")
    }
  }
  as.data.frame(out)
}

cat(
  "NOTE: pure-R hap feature calculation can be considerably slower ",
  "than GTNA.cpp (C feature builder in this repo).\n",
  sep = ""
)
if (calc_maf) {
  if (!is.null(maf_path)) fail("use either --maf or --calc-maf, not both")
  maf <- calc_maf_from_panel(haps_panel)
} else {
  if (is.null(maf_path)) {
    fail("pass --maf MAF.txt or --calc-maf")
  }
  cat("loading MAF from ", maf_path, " (n_pop=", n_pop, ")\n", sep = "")
  maf <- load_maf_file(maf_path, n_pop)
}
cat("computing features for ", nrow(df), " pairs from haps panel...\n", sep = "")
feat_df <- build_features_from_panel(df, haps_panel, maf)
for (nm in feat_need) df[[nm]] <- feat_df[[nm]]

miss <- feat_need[!feat_need %in% names(df)]
if (length(miss) > 0L) fail("missing feature columns: ", paste(miss, collapse = ", "))

haccord_features <- function(df) {
  cell5 <- cbind(
    as.numeric(df[["sum_pihat_max_5"]]),
    as.numeric(df[["sum_pihat_remaining_max_5"]]),
    as.numeric(df[["sum_pihat_remaining_min_5"]]),
    as.numeric(df[["sum_pihat_opposite_5"]])
  )
  smin <- do.call(pmin, as.data.frame(cell5))
  denom <- as.numeric(df[["sum_pihat_max_1"]]) + as.numeric(df[["sum_pihat_max_9"]]) +
    as.numeric(df[["sum_pihat_max_7"]]) + as.numeric(df[["sum_pihat_max_3"]])
  smax <- as.numeric(df[["sum_pihat_max_5"]])
  bad <- !is.finite(denom) | abs(denom) < 1e-15
  smax_n <- smax / denom
  smin_n <- smin / denom
  smax_n[bad] <- NA_real_
  smin_n[bad] <- NA_real_
  cbind(Smax = smax_n, Smin = smin_n)
}

parse_gt_labels <- function(df) {
  st <- toupper(trimws(as.character(df$STATUS)))
  y <- rep(NA_integer_, length(st))
  y[st == "HS"] <- 1L
  y[st == "AV"] <- 0L
  if (any(is.na(y))) fail("STATUS must be HS or AV for every row")
  cat("labels: HS=", sum(y == 1L), " AV=", sum(y == 0L), "\n", sep = "")
  y
}

X_all <- haccord_features(df)
y_all <- parse_gt_labels(df)
if (length(y_all) != nrow(X_all)) fail("label length mismatch")

# ---- EM ----------------------------------------------------------------------
haccord_em <- function(X_all, n_repeats, n_starts, seed, maxit, tol, ridge) {
  X_all <- as.matrix(X_all)
  if (ncol(X_all) != 2L) fail("EM expects 2 columns (Smax, Smin)")
  ok_all <- stats::complete.cases(X_all)
  n_fit <- sum(ok_all)
  if (n_fit < 50L) fail("EM needs >=50 complete pairs; have ", n_fit)
  Xl <- X_all[ok_all, , drop = FALSE]
  cen <- colMeans(Xl)
  sc <- apply(Xl, 2L, stats::sd)
  if (any(!is.finite(cen)) || any(!is.finite(sc)) || any(sc <= 0)) {
    fail("EM scale is not finite")
  }
  scale_with <- function(X) sweep(sweep(as.matrix(X), 2L, cen, `-`), 2L, sc, `/`)
  Xs <- scale_with(Xl)

  run_one <- function(mu1, mu2, lam2) {
    lam1 <- 1 - lam2
    S <- as.matrix(stats::cov(Xs)) + diag(ridge, 2L)
    if (!all(is.finite(S))) return(list(ok = FALSE, why = "bad init cov"))
    ll_prev <- -Inf
    n_it <- 0L
    ll <- NA_real_
    for (it in seq_len(maxit)) {
      n_it <- it
      lp1 <- log(lam1) + mvtnorm::dmvnorm(Xs, mean = mu1, sigma = S, log = TRUE)
      lp2 <- log(lam2) + mvtnorm::dmvnorm(Xs, mean = mu2, sigma = S, log = TRUE)
      if (any(!is.finite(lp1)) || any(!is.finite(lp2))) {
        return(list(ok = FALSE, why = paste0("density failed @", it)))
      }
      mlp <- pmax(lp1, lp2)
      den <- exp(lp1 - mlp) + exp(lp2 - mlp)
      if (any(!is.finite(den)) || any(den <= 0)) {
        return(list(ok = FALSE, why = paste0("posterior failed @", it)))
      }
      tau2 <- exp(lp2 - mlp) / den
      tau1 <- 1 - tau2
      ll <- sum(mlp + log(den))
      if (!is.finite(ll)) return(list(ok = FALSE, why = paste0("ll failed @", it)))
      n1 <- sum(tau1)
      n2 <- sum(tau2)
      if (!is.finite(n1) || !is.finite(n2) || n1 < 1e-6 || n2 < 1e-6) {
        return(list(ok = FALSE, why = paste0("empty component @", it)))
      }
      lam1 <- n1 / n_fit
      lam2 <- n2 / n_fit
      mu1 <- as.numeric(colSums(Xs * tau1) / n1)
      mu2 <- as.numeric(colSums(Xs * tau2) / n2)
      z1 <- sweep(Xs, 2L, mu1, `-`)
      z2 <- sweep(Xs, 2L, mu2, `-`)
      S <- (crossprod(z1 * tau1, z1) + crossprod(z2 * tau2, z2)) / n_fit
      S <- as.matrix(S) + diag(ridge, 2L)
      if (abs(ll - ll_prev) < tol * (1 + abs(ll))) break
      ll_prev <- ll
    }
    list(ok = TRUE, mu1 = mu1, mu2 = mu2, lam1 = lam1, lam2 = lam2,
         S = S, ll = ll, n_it = n_it)
  }

  cat("EM: n_fit=", n_fit, " repeats=", n_repeats,
      " x starts=", n_starts, " seed=", seed, "\n", sep = "")
  ok_fits <- list()
  for (rep in seq_len(n_repeats)) {
    set.seed(seed + rep - 1L)
    n_ok_rep <- 0L
    for (s in seq_len(n_starts)) {
      n_draw <- 0L
      ii <- integer(2)
      repeat {
        n_draw <- n_draw + 1L
        if (n_draw > 10000L) fail("could not draw two distinct pairs")
        ii <- sample.int(n_fit, 2L)
        if (any(abs(Xs[ii[1L], ] - Xs[ii[2L], ]) > 1e-8)) break
      }
      lam0 <- stats::runif(1)
      fit_s <- run_one(Xs[ii[1L], ], Xs[ii[2L], ], lam0)
      if (!isTRUE(fit_s$ok)) next
      fit_s$start <- s
      fit_s$rep <- rep
      fit_s$lam0 <- lam0
      ok_fits[[length(ok_fits) + 1L]] <- fit_s
      n_ok_rep <- n_ok_rep + 1L
    }
    if (n_ok_rep < 1L) fail("EM repeat ", rep, " has no successful start")
    cat("  repeat ", rep, ": ", n_ok_rep, "/", n_starts, " starts OK\n", sep = "")
  }

  score_fit <- function(w) {
    mu1_o <- w$mu1 * sc + cen
    mu2_o <- w$mu2 * sc + cen
    c1_hs <- mu1_o[1L] > mu2_o[1L] && mu1_o[2L] < mu2_o[2L]
    c2_hs <- mu2_o[1L] > mu1_o[1L] && mu2_o[2L] < mu1_o[2L]
    if (c1_hs == c2_hs) fail("cannot name HS component from means")
    comp_hs <- if (c2_hs) 2L else 1L
    Dsc <- diag(sc, 2L, 2L)
    Xa <- scale_with(X_all)
    lp1 <- log(w$lam1) + mvtnorm::dmvnorm(Xa, mean = w$mu1, sigma = w$S, log = TRUE)
    lp2 <- log(w$lam2) + mvtnorm::dmvnorm(Xa, mean = w$mu2, sigma = w$S, log = TRUE)
    mlp <- pmax(lp1, lp2)
    den <- exp(lp1 - mlp) + exp(lp2 - mlp)
    post2 <- exp(lp2 - mlp) / den
    post_hs <- if (c2_hs) post2 else (1 - post2)
    prob <- rep(NA_real_, nrow(X_all))
    prob[ok_all] <- pmax(0, pmin(1, as.numeric(post_hs[ok_all])))
    list(
      repeat_idx = as.integer(w$rep),
      start = as.integer(w$start),
      loglik = as.numeric(w$ll),
      comp_hs = comp_hs,
      lambda = c(as.numeric(w$lam1), as.numeric(w$lam2)),
      mu_orig = rbind(mu1_o, mu2_o),
      Sigma_orig = Dsc %*% w$S %*% Dsc,
      prob_all = prob
    )
  }

  rep_best <- vector("list", n_repeats)
  for (rep in seq_len(n_repeats)) {
    sub <- ok_fits[vapply(ok_fits, function(f) as.integer(f$rep), integer(1)) == rep]
    lls <- vapply(sub, function(f) as.numeric(f$ll), numeric(1))
    w <- sub[[which.max(lls)]]
    rep_best[[rep]] <- score_fit(w)
    cat("  repeat ", rep, " best start=", w$start,
        " loglik=", signif(w$ll, 8), "\n", sep = "")
  }
  list(ok_all = ok_all, repeats = rep_best)
}

fit <- haccord_em(
  X_all, HACCORD_N_REPEATS, HACCORD_N_STARTS, HACCORD_SEED,
  HACCORD_MAXIT, HACCORD_TOL, HACCORD_RIDGE
)
a_rep <- fit$repeats[[HACCORD_REP_INDEX]]
if (is.null(a_rep) || as.integer(a_rep$repeat_idx) != HACCORD_REP_INDEX) {
  fail("missing EM repeat ", HACCORD_REP_INDEX)
}

# ---- ellipse PDF -------------------------------------------------------------
haccord_ellipse_xy <- function(mu, Sigma, n = 240L, radius = 1) {
  mu <- as.numeric(mu)[1:2]
  Sigma <- as.matrix(Sigma)[1:2, 1:2, drop = FALSE]
  Sigma[1, 2] <- Sigma[2, 1] <- mean(c(Sigma[1, 2], Sigma[2, 1]))
  ev <- eigen(Sigma, symmetric = TRUE)
  ang <- seq(0, 2 * pi, length.out = n)
  circ <- cbind(cos(ang), sin(ang))
  axes <- diag(radius * sqrt(pmax(ev$values, 1e-12)), 2L, 2L)
  sweep(circ %*% axes %*% t(ev$vectors), 2L, mu, `+`)
}

haccord_plot_ellipses <- function(X_all, y_all, aux, out_pdf) {
  X <- as.matrix(X_all)[, 1:2, drop = FALSE]
  ok <- stats::complete.cases(X)
  hs <- ok & !is.na(y_all) & y_all == 1L
  av <- ok & !is.na(y_all) & y_all == 0L
  un <- ok & is.na(y_all)
  if (sum(hs) < 5L || sum(av) < 5L) {
    fail("ellipse centers need >=5 HS and >=5 AV; HS=", sum(hs), " AV=", sum(av))
  }
  mu_fit <- as.matrix(aux$mu_orig)
  Sig <- as.matrix(aux$Sigma_orig)
  lam <- as.numeric(aux$lambda)
  comp_hs <- as.integer(aux$comp_hs)[1L]
  comp_av <- 3L - comp_hs
  mu <- mu_fit
  mu[comp_hs, ] <- colMeans(X[hs, , drop = FALSE])
  mu[comp_av, ] <- colMeans(X[av, , drop = FALSE])

  col_hs <- rgb(1, 0.5, 1, 0.9)
  col_av <- rgb(0.53, 0.81, 0.98, 0.9)
  col_hs_ell <- rgb(0.72, 0.22, 0.72)
  col_av_ell <- rgb(0.22, 0.48, 0.72)
  col_mis <- "#E69F00"
  col_g <- c(col_av_ell, col_av_ell)
  col_g[comp_hs] <- col_hs_ell
  col_g[comp_av] <- col_av_ell

  ell <- list()
  for (g in 1:2) for (rad in c(1, 2)) {
    ell[[paste0(g, "_", rad)]] <- haccord_ellipse_xy(mu[g, ], Sig, radius = rad)
  }
  A <- tryCatch(solve(Sig), error = function(e) NULL)
  if (is.null(A)) fail("shared covariance not invertible")
  mu_hs <- mu_fit[comp_hs, ]
  mu_av <- mu_fit[comp_av, ]
  w <- as.numeric(A %*% (mu_hs - mu_av))
  rhs <- 0.5 * (sum(mu_hs * as.numeric(A %*% mu_hs)) -
                  sum(mu_av * as.numeric(A %*% mu_av))) -
    log(lam[comp_hs] / lam[comp_av])
  side <- rep(NA_real_, nrow(X))
  side[ok] <- as.numeric(X[ok, , drop = FALSE] %*% w)
  pred_hs <- side >= rhs
  ok_hs <- hs & pred_hs
  mis_hs <- hs & !pred_hs
  ok_av <- av & !pred_hs
  mis_av <- av & pred_hs

  xy_ell <- do.call(rbind, ell)
  xlim <- range(c(X[ok, 1L], xy_ell[, 1L]), finite = TRUE)
  ylim <- range(c(X[ok, 2L], xy_ell[, 2L]), finite = TRUE)
  xlim <- xlim + c(-1, 1) * 0.04 * diff(xlim)
  ylim <- ylim + c(-1, 1) * 0.04 * diff(ylim)

  grDevices::pdf(out_pdf, width = 6.6, height = 6.2)
  on.exit({
    if (length(grDevices::dev.list()) > 0L) grDevices::dev.off()
  }, add = TRUE)
  par(mar = c(4.4, 4.6, 1.2, 1.0))
  plot(NA, NA, type = "n", xlim = xlim, ylim = ylim,
       xlab = expression(S[max]), ylab = expression(S[min]), bty = "l")
  if (any(un)) {
    points(X[un, 1L], X[un, 2L], pch = 16, cex = 0.32, col = rgb(0.45, 0.45, 0.45, 0.28))
  }
  for (g in 1:2) {
    lines(ell[[paste0(g, "_2")]], lwd = 1.6, lty = 2, col = col_g[g])
    lines(ell[[paste0(g, "_1")]], lwd = 1.8, lty = 1, col = col_g[g])
  }
  if (abs(w[2L]) >= abs(w[1L])) {
    xs <- seq(xlim[1L], xlim[2L], length.out = 400L)
    ys <- (rhs - w[1L] * xs) / w[2L]
    keep <- ys >= ylim[1L] & ys <= ylim[2L]
    lines(xs[keep], ys[keep], lwd = 1.5, lty = 2, col = "black")
  } else {
    ys <- seq(ylim[1L], ylim[2L], length.out = 400L)
    xs <- (rhs - w[2L] * ys) / w[1L]
    keep <- xs >= xlim[1L] & xs <= xlim[2L]
    lines(xs[keep], ys[keep], lwd = 1.5, lty = 2, col = "black")
  }
  if (any(ok_av)) points(X[ok_av, 1L], X[ok_av, 2L], pch = 16, cex = 0.68, col = col_av)
  if (any(ok_hs)) points(X[ok_hs, 1L], X[ok_hs, 2L], pch = 17, cex = 0.76, col = col_hs)
  if (any(mis_av)) points(X[mis_av, 1L], X[mis_av, 2L], pch = 16, cex = 0.95, col = col_mis)
  if (any(mis_hs)) points(X[mis_hs, 1L], X[mis_hs, 2L], pch = 17, cex = 1.05, col = col_mis)
  legend("topright", bty = "n", cex = 0.68,
         legend = c("Unlabeled", "HCPI half-sibling", "HCPI avuncular",
                    expression(P(plain(HS) ~ "|" ~ bold(x)[n]) == 0.5)),
         pch = c(16, 17, 16, NA),
         lty = c(NA, NA, NA, 2),
         col = c(rgb(0.45, 0.45, 0.45), col_hs, col_av, "black"))
  if (length(grDevices::dev.list()) > 0L) grDevices::dev.off()
  on.exit(NULL)
  if (!file.exists(out_pdf) || file.info(out_pdf)$size < 100) fail("empty PDF: ", out_pdf)
  cat("wrote ", out_pdf, "\n", sep = "")
}

# ---- page2 stacked P(HS) -----------------------------------------------------
haccord_plot_page2 <- function(ph, y, cutoff, out_pdf, y_log = FALSE) {
  ok <- is.finite(ph)
  ph <- ph[ok]
  y <- y[ok]
  grp <- rep("Unlabeled", length(ph))
  grp[!is.na(y) & y == 1L] <- "HS"
  grp[!is.na(y) & y == 0L] <- "N/A"
  br <- seq(0, 1, by = 0.05)
  n_bin <- length(br) - 1L
  counts <- matrix(0, nrow = 3L, ncol = n_bin,
                   dimnames = list(c("HS", "N/A", "Unlabeled"), NULL))
  for (b in seq_len(n_bin)) {
    lo <- br[b]
    hi <- br[b + 1L]
    inb <- if (b < n_bin) (ph >= lo & ph < hi) else (ph >= lo & ph <= hi)
    counts["HS", b] <- sum(inb & grp == "HS")
    counts["N/A", b] <- sum(inb & grp == "N/A")
    counts["Unlabeled", b] <- sum(inb & grp == "Unlabeled")
  }
  col_stack <- c(HS = rgb(1, 0.5, 1), `N/A` = rgb(0.53, 0.81, 0.98),
                 Unlabeled = rgb(0.55, 0.55, 0.85))
  tot <- colSums(counts)
  ymax <- max(tot, 1)
  if (isTRUE(y_log)) {
    ylim <- c(0.5, max(7000, ymax * 1.05))
    ylab <- "Frequency (log10)"
  } else {
    ylim <- c(0, max(7000, ymax * 1.05))
    ylab <- "Frequency"
  }

  grDevices::pdf(out_pdf, width = 10, height = 6)
  on.exit({
    if (length(grDevices::dev.list()) > 0L) grDevices::dev.off()
  }, add = TRUE)
  par(mar = c(4.5, 4.5, 1.2, 1.0))
  if (isTRUE(y_log)) {
    plot(NA, NA, xlim = c(0, 1), ylim = ylim, log = "y",
         xlab = expression(P(plain(HS))), ylab = ylab, bty = "l", xaxt = "n")
  } else {
    plot(NA, NA, xlim = c(0, 1), ylim = ylim,
         xlab = expression(P(plain(HS))), ylab = ylab, bty = "l", xaxt = "n")
  }
  axis(1, at = seq(0, 1, by = 0.1))
  abline(v = cutoff, col = "forestgreen", lwd = 2, lty = 2)
  inset <- 0.07 * 0.05
  for (b in seq_len(n_bin)) {
    x0 <- br[b] + inset
    x1 <- br[b + 1L] - inset
    y0 <- if (isTRUE(y_log)) 0.5 else 0
    for (k in c("HS", "N/A", "Unlabeled")) {
      h <- counts[k, b]
      if (h <= 0) next
      y1 <- y0 + h
      if (isTRUE(y_log) && y1 <= 0.5) y1 <- 0.51
      rect(x0, y0, x1, y1, col = col_stack[[k]], border = NA)
      y0 <- y1
    }
  }
  legend("topright", bty = "n",
         legend = c("HCPI half-sibling", "HCPI N/A (avuncular)", "Unlabeled",
                    sprintf("cutoff = %.2f", cutoff)),
         fill = c(col_stack[["HS"]], col_stack[["N/A"]], col_stack[["Unlabeled"]], NA),
         border = c("black", "black", "black", NA),
         lty = c(NA, NA, NA, 2),
         col = c(NA, NA, NA, "forestgreen"),
         lwd = c(NA, NA, NA, 2))
  if (length(grDevices::dev.list()) > 0L) grDevices::dev.off()
  on.exit(NULL)
  if (!file.exists(out_pdf) || file.info(out_pdf)$size < 100) fail("empty PDF: ", out_pdf)
  cat("wrote ", out_pdf, "\n", sep = "")
}

# ---- write the three PDFs ----------------------------------------------------
pdf_ell <- file.path(out_dir, "ellipses.pdf")
pdf_p2 <- file.path(out_dir, "page2.pdf")
pdf_yl <- file.path(out_dir, "page2_ylog.pdf")

haccord_plot_ellipses(X_all, y_all, a_rep, pdf_ell)

ph_ok <- as.numeric(a_rep$prob_all)
y_ok <- y_all
keep <- is.finite(ph_ok)
haccord_plot_page2(ph_ok[keep], y_ok[keep], HACCORD_CUTOFF, pdf_p2, y_log = FALSE)
haccord_plot_page2(ph_ok[keep], y_ok[keep], HACCORD_CUTOFF, pdf_yl, y_log = TRUE)

need <- c(pdf_ell, pdf_p2, pdf_yl)
miss <- need[!file.exists(need)]
if (length(miss) > 0L) fail("missing outputs:\n  ", paste(miss, collapse = "\n  "))
cat("\nHACCORD done. Wrote only:\n  ", paste(normalizePath(need), collapse = "\n  "), "\n", sep = "")
quit(save = "no", status = 0L)
