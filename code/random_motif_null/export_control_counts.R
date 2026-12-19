# export_control_counts.R -- gene-level hit counts of the random-motif sets (after 15_score_ctrl_pwms.R has scored them) as one CSV.
# usage: Rscript export_control_counts.R <prefix=rand> <out_csv=random_motif_gene_counts.csv>
suppressMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); pre <- if (length(a) >= 1) a[1] else "rand"; out <- if (length(a) >= 2) a[2] else "random_motif_gene_counts.csv"
d <- Sys.getenv("PPRE_CTRL_SCORES", "ctrl_scores/")   # folder with the scored random sets (one .rds per set)
fs <- sort(list.files(d, pattern = sprintf("^%s[0-9]+_obs_rep0_p1e-4[.]rds$", pre), full.names = TRUE)); cat(length(fs), "sets found\n")
res <- NULL
for (f in fs) {
  k <- gsub("[^0-9]", "", sub("_obs.*", "", basename(f))); g <- readRDS(f)$genes[, .(ENSEMBL, n)]
  setnames(g, "n", paste0("n_", pre, k)); res <- if (is.null(res)) g else merge(res, g, by = "ENSEMBL", all = TRUE)
}
res[is.na(res)] <- 0; fwrite(res, out); cat("wrote", out, dim(res), "\n")
