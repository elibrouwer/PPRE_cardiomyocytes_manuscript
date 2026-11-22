# 01_gene_level_perturbation_and_cluster.R
# Gene-level tests of the final PPRE score, run on tables that are already on GitHub (no atlas needed).
#
# Question A (perturbation, GSE160987, hPSC-derived cardiomyocytes): does the continuous PPRE score predict how strongly a gene responds
#            to a PPAR agonist or antagonist, after accounting for expression level? (regression of the gene-level t value on the score)
# Positive control: known PPAR target genes in the same tables (does the test detect real targets?), and the smallest effect the test can detect.
# Question B (snRNA-seq): same regression for the cluster 5 vs 0 and cluster 4 vs 0 gene-level tables (only genes of the top-2,000 list were tested there).
#
# Inputs (repo root = clone of PPRE_cardiomyocytes_manuscript, branch main):
#   v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed
#   Results_perturbation_GSE160987/tables/perturbation_gene_level_*.csv   (and _NCBI)
#   Results_notebook05_v2_12-11/tables/ppre_gene_level_de_cluster{4,5}_vs_0.csv
# Usage: Rscript 01_gene_level_perturbation_and_cluster.R <repo_root> <out_dir>

suppressMessages({ library(splines) })
args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) >= 1) args[1] else "."
out  <- if (length(args) >= 2) args[2] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(20261117)
n_perm <- 10000

score_tab <- read.delim(file.path(repo, "v3_gene_lists", "PPRE_sitecount_ranked_notebook05.bed"), stringsAsFactors = FALSE)
score_tab$top2000 <- seq_len(nrow(score_tab)) <= 2000          # file order = rank; ties keep the file order
cat("score table:", nrow(score_tab), "genes; top 2000 =", sum(score_tab$top2000), "\n")

decile <- function(x) cut(rank(x, ties.method = "first"), breaks = quantile(rank(x, ties.method = "first"), 0:10 / 10), include.lowest = TRUE, labels = FALSE)

# slope of y on score after a spline of expression; p by shuffling the score within expression deciles
slope_test <- function(y, score, expr, n = n_perm) {
  sc <- as.numeric(scale(score)); X <- ns(expr, 4)
  fit <- lm(y ~ sc + X); b <- coef(fit)["sc"]; se <- summary(fit)$coefficients["sc", 2]
  dec <- decile(expr); null <- numeric(n)
  # fast permutation: coefficient of the score = (resid of score on [1, X]) . y / (resid . resid)
  Q <- qr.Q(qr(cbind(1, X))); groups <- split(seq_along(sc), dec)
  for (i in seq_len(n)) {
    s2 <- sc; for (j in groups) s2[j] <- sc[j][sample.int(length(j))]
    r <- s2 - Q %*% crossprod(Q, s2)
    null[i] <- sum(r * y) / sum(r * r)
  }
  p <- (1 + sum(abs(null) >= abs(b))) / (1 + n)
  c(slope_per_SD = unname(b), se = se, perm_p = p, mde_80power = 2.8 * se)
}

# mean of y for a gene set against random sets matched on expression decile
set_test <- function(y, in_set, expr, n = n_perm) {
  dec <- decile(expr); stat <- mean(y[in_set]); counts <- table(dec[in_set]); null <- numeric(n)
  pools <- split(seq_along(y), dec)
  for (i in seq_len(n)) null[i] <- mean(y[unlist(lapply(names(counts), function(d) sample(pools[[d]], counts[[d]])))])
  c(stat = stat, null_mean = mean(null), null_sd = sd(null),
    p = (1 + sum(abs(null - mean(null)) >= abs(stat - mean(null)))) / (1 + n), z = (stat - mean(null)) / sd(null))
}

known <- c("FABP3", "SLC25A20", "PLIN2", "HMGCS2", "ACADVL", "CPT1A", "PDK4", "ANGPTL4")   # the positive-control set fixed in run_ppre_perturbation_test.py
rows <- list()
for (flavour in c("Results_perturbation_GSE160987", "Results_perturbation_GSE160987_NCBI")) {
  fs <- sort(list.files(file.path(repo, flavour, "tables"), pattern = "perturbation_gene_level_.*csv$", full.names = TRUE))
  for (f in fs) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    d <- merge(d, score_tab[, c("ensembl_genes", "score", "top2000")], by.x = "ensembl", by.y = "ensembl_genes")
    d <- d[is.finite(d$t) & is.finite(d$mean_log2cpm), ]
    contrast <- sub("perturbation_gene_level_", "", sub("\\.csv$", "", basename(f)))
    r1 <- slope_test(d$t, d$score, d$mean_log2cpm)
    r2 <- set_test(d$t, d$top2000, d$mean_log2cpm)
    kn <- d$symbol %in% known
    r3 <- if (sum(kn) >= 4) set_test(d$t, kn, d$mean_log2cpm) else rep(NA, 5)
    rows[[length(rows) + 1]] <- data.frame(
      processing = sub("Results_perturbation_GSE160987", "", flavour), contrast = contrast, n_genes = nrow(d), n_known = sum(kn),
      slope_per_SD = r1["slope_per_SD"], slope_se = r1["se"], slope_perm_p = r1["perm_p"], slope_MDE_80 = r1["mde_80power"],
      top2000_meanT = r2["stat"], top2000_null_mean = r2["null_mean"], top2000_null_sd = r2["null_sd"], top2000_p = r2["p"],
      known_meanT = r3["stat"], known_null_mean = r3["null_mean"], known_null_sd = r3["null_sd"], known_p = r3["p"], known_z = r3["z"], row.names = NULL)
    cat(flavour, contrast, "done\n")
  }
}
pert <- do.call(rbind, rows)
write.csv(pert, file.path(out, "gene_level_perturbation_tests.csv"), row.names = FALSE)

# --- B: snRNA-seq cluster contrasts (only genes of the top-2,000 list were tested)
rows <- list()
for (cl in 5) {   # only the cluster 5 vs 0 table was written by the runner
  f <- file.path(repo, "Results_notebook05_v2_12-11", "tables", sprintf("ppre_gene_level_de_cluster%d_vs_0.csv", cl))
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- merge(d, score_tab[, c("ensembl_genes", "symbol", "score")], by.x = "gene", by.y = "ensembl_genes")
  d$expr <- log10(d$mean_cpm_target + d$mean_cpm_reference + 1)
  r <- slope_test(d$log2FC, d$score, d$expr)
  rows[[length(rows) + 1]] <- data.frame(contrast = sprintf("cluster %d vs 0", cl), n_genes = nrow(d), score_range = paste(range(d$score), collapse = "-"),
    slope_per_SD = r["slope_per_SD"], slope_se = r["se"], perm_p = r["perm_p"], row.names = NULL)
}
sn <- do.call(rbind, rows)
write.csv(sn, file.path(out, "gene_level_cluster_regression.csv"), row.names = FALSE)
print(pert[, c("processing", "contrast", "slope_per_SD", "slope_perm_p", "top2000_meanT", "top2000_null_mean", "top2000_p", "known_meanT", "known_p")], digits = 3)
print(sn, digits = 3)
