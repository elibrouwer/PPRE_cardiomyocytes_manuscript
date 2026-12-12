# 04_receptor_gating_and_variability.R
# (1) Receptor-gated PPRE-score effect: nuclei split by PPARA/PPARD/PPARG x RXR status.
# (2) Constitutive vs dynamic-switch high-PPRE genes (overdispersion after controlling
#     for mean and depth, and between-state variance share) -> MERSCOPE shortlist.
#
# Input : clustered cardiomyocyte h5ad (raw counts in .raw or X; obs: donor_id, cell_states;
#         var: gene id as rownames, symbol in feature_name), PPRE_gene_scores_sitecount.csv
# Run   : Rscript 04_receptor_gating_and_variability.R vcm_clustered.h5ad out_dir
# Pkgs  : zellkonverter, SingleCellExperiment, Matrix, scran, scuttle, ggplot2, dplyr

suppressPackageStartupMessages({
  library(zellkonverter); library(SingleCellExperiment); library(Matrix)
  library(scuttle); library(scran); library(dplyr); library(ggplot2)
})
set.seed(1)
args   <- commandArgs(trailingOnly = TRUE)
h5ad   <- if (length(args) >= 1) args[1] else "Results/vcm_clustered.h5ad"
outdir <- if (length(args) >= 2) args[2] else "Results_gating"
score_csv <- "PPRE_gene_scores_sitecount.csv"
min_nuc_per_donor <- 30      # nuclei per donor x group to keep the pseudobulk
top_frac <- 0.10             # "high PPRE" = top 10% of score
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---------- load ----------
sce <- readH5AD(h5ad, reducedDims = FALSE)
cnt <- if ("counts" %in% assayNames(sce)) counts(sce) else assay(sce, 1)
sym <- if ("feature_name" %in% colnames(rowData(sce))) as.character(rowData(sce)$feature_name) else rownames(sce)
ens <- rownames(sce)
donor <- as.character(colData(sce)$donor_id)
state <- as.character(colData(sce)$cell_states)
sc <- read.csv(score_csv)
gene_tab <- data.frame(ENSEMBL = ens, SYMBOL = sym, idx = seq_along(ens)) |>
  inner_join(sc, by = "ENSEMBL", suffix = c("", ".sc"))
depth <- Matrix::colSums(cnt)
sf <- depth / mean(depth)
lcpm <- function(m, s) { m@x <- m@x; log2(sweep(m, 2, s, "/") + 1) }  # dense per-gene use only on subsets
get_g <- function(s) which(sym == s)[1]
recA <- c(PPARA = get_g("PPARA"), PPARD = get_g("PPARD"), PPARG = get_g("PPARG"))
recX <- get_g("RXRA"); rxrs <- c(get_g("RXRA"), get_g("RXRB"), get_g("RXRG"))
pos  <- function(i) as.numeric(cnt[i, ] > 0)
rxr_pos <- as.numeric(Matrix::colSums(cnt[rxrs, , drop = FALSE] > 0) > 0)

# ---------- expression-matched score covariates (gene level) ----------
mean_expr <- Matrix::rowMeans(sweep(cnt, 2, sf, "/"))
gene_tab$expr_bin <- cut(log10(mean_expr[gene_tab$idx] + 1e-4),
                         quantile(log10(mean_expr[gene_tab$idx] + 1e-4), 0:20 / 20, na.rm = TRUE),
                         include.lowest = TRUE, labels = FALSE)
gene_tab$lenL <- log10(gene_tab$promoter_length)
gene_tab <- gene_tab[mean_expr[gene_tab$idx] > 0.05, ]    # expressed genes only
gene_tab$score <- gene_tab$PPRE_score_percentile

# ============ PART 1: receptor-gated ============
# depth-matched negative nuclei: within each donor, sample negatives to match positives' depth deciles
depth_matched <- function(is_pos, is_neg, don) {
  keep_pos <- which(is_pos == 1); keep_neg <- which(is_neg == 1); out <- integer(0)
  br <- quantile(depth, 0:10 / 10); bin <- cut(depth, unique(br), include.lowest = TRUE, labels = FALSE)
  for (d in unique(don)) for (b in unique(bin)) {
    p <- keep_pos[don[keep_pos] == d & bin[keep_pos] == b]
    n <- keep_neg[don[keep_neg] == d & bin[keep_neg] == b]
    k <- min(length(p), length(n)); if (k == 0) next
    out <- c(out, sample(p, k), sample(n, k))
  }
  out
}
groups <- list()
for (r in names(recA)) {
  groups[[paste0(r, "+/RXR+")]] <- as.numeric(pos(recA[r]) == 1 & rxr_pos == 1)
}
groups[["PPAR-/RXR-"]] <- as.numeric(Matrix::colSums(cnt[recA, , drop = FALSE] > 0) == 0 & rxr_pos == 0)
neg <- groups[["PPAR-/RXR-"]]

donor_slope <- function(idx_nuc, d) {
  # per-donor pseudobulk log2CPM over idx_nuc nuclei of donor d, genes in gene_tab
  j <- idx_nuc[donor[idx_nuc] == d]
  if (length(j) < min_nuc_per_donor) return(NULL)
  s <- Matrix::rowSums(cnt[gene_tab$idx, j, drop = FALSE])
  log2(s / sum(s) * 1e6 + 1)
}
res1 <- list()
for (g in setdiff(names(groups), "PPAR-/RXR-")) {
  nuc <- depth_matched(groups[[g]], neg, donor)
  isP <- nuc %in% which(groups[[g]] == 1)
  rows <- list()
  for (d in unique(donor)) {
    yp <- donor_slope(nuc[isP],  d); yn <- donor_slope(nuc[!isP], d)
    if (is.null(yp) || is.null(yn)) next
    dat <- cbind(gene_tab[, c("score", "expr_bin", "lenL", "promoter_gc")], yp = yp, yn = yn)
    top <- dat$score >= quantile(dat$score, 1 - top_frac)
    f <- function(y) coef(lm(y ~ score + factor(expr_bin) + lenL + promoter_gc, data = dat))["score"] * 10  # per 10 percentile pts
    rows[[d]] <- data.frame(donor = d, group = g,
      slope_pos = f(dat$yp), slope_neg = f(dat$yn), slope_diff = f(dat$yp) - f(dat$yn),
      top_vs_rest_pos = mean(dat$yp[top]) - mean(dat$yp[!top]),
      top_vs_rest_neg = mean(dat$yn[top]) - mean(dat$yn[!top]))
  }
  res1[[g]] <- bind_rows(rows)
}
res1 <- bind_rows(res1)
sum1 <- res1 |> group_by(group) |> summarise(
  n_donors = n(), mean_diff = mean(slope_diff),
  t = mean(slope_diff) / (sd(slope_diff) / sqrt(n())), p = 2 * pt(-abs(t), n() - 1),
  mean_slope_pos = mean(slope_pos), mean_slope_neg = mean(slope_neg)) |>
  mutate(p_BH = p.adjust(p, "BH"))
write.csv(res1, file.path(outdir, "gating_per_donor.csv"), row.names = FALSE)
write.csv(sum1, file.path(outdir, "gating_summary.csv"), row.names = FALSE)
print(sum1)
ggsave(file.path(outdir, "gating_slopes.pdf"),
  ggplot(res1, aes(group, slope_diff)) + geom_hline(yintercept = 0, lty = 2) +
    geom_boxplot(outlier.shape = NA) + geom_jitter(width = .15, alpha = .5) +
    labs(y = "PPRE-score slope: receptor+ minus receptor-negative\n(log2CPM per 10 pct pts; expr/length/GC adjusted, depth-matched)", x = NULL) +
    theme_classic(), width = 6, height = 4)

# ============ PART 2: constitutive vs dynamic ============
logc <- logNormCounts(SingleCellExperiment(list(counts = cnt)), size.factors = sf)
dec  <- modelGeneVar(logc, block = donor)                   # trend fitted on mean, per donor, then combined
dec  <- dec[gene_tab$ENSEMBL, ]
# between-state variance share (eta^2) on log-normalised values, depth as covariate
ln <- logcounts(logc)[gene_tab$idx, , drop = FALSE]
eta2 <- apply(as.matrix(ln), 1, function(y) {
  fit <- lm(y ~ log(depth) + donor); r0 <- sum(resid(fit)^2)
  fit2 <- lm(y ~ log(depth) + donor + state); 1 - sum(resid(fit2)^2) / r0
})
var_tab <- gene_tab |> mutate(mean_logexpr = dec$mean, total_var = dec$total,
  excess_var = dec$bio, excess_ratio = dec$total / dec$tech, between_state_eta2 = eta2)
top <- var_tab |> filter(score >= quantile(score, 1 - top_frac)) |>
  mutate(class = case_when(
    excess_var <= quantile(excess_var, .33) & between_state_eta2 <= quantile(between_state_eta2, .33) ~ "constitutive",
    excess_var >= quantile(excess_var, .67) & between_state_eta2 >= quantile(between_state_eta2, .67) ~ "dynamic_switch",
    TRUE ~ "intermediate"))
write.csv(var_tab, file.path(outdir, "variability_all_genes.csv"), row.names = FALSE)
write.csv(top |> arrange(desc(between_state_eta2)), file.path(outdir, "highPPRE_constitutive_vs_dynamic.csv"), row.names = FALSE)
write.csv(top |> filter(class == "dynamic_switch") |> arrange(desc(between_state_eta2)) |> head(50),
          file.path(outdir, "MERSCOPE_dynamic_shortlist_top50.csv"), row.names = FALSE)
print(table(top$class))
ggsave(file.path(outdir, "variability_highPPRE.pdf"),
  ggplot(top, aes(mean_logexpr, excess_var, colour = class)) + geom_point(alpha = .7) +
    labs(x = "mean log-expression", y = "excess variance (trend-corrected)") + theme_classic(),
  width = 6, height = 4)
# Note: high-PPRE genes as a set vs matched background is the same test via var_tab (score vs excess_var, expr-adjusted).
