# export_windows.R -- the promoter windows of the score as BED files, for the FIMO scans of the shuffled and random motifs.
#   gene_windows.bed         one line per promoter window of a gene: chromosome, start (0-based), end, ENTREZID
#   union_windows_pad25.bed  all windows of all genes merged into one set, 25 bp wider on both sides (the longest motif is 20 bp, so a hit whose centre is
#                            inside a window is always complete)
# The windows are the UCSC knownGene windows (3 kb upstream to 1 kb downstream of every TSS) that step 4 writes to results/04_ppre_score/promoter_windows_by_gene.rds.
# Run from the main folder of the repository: Rscript code/promoter_window_scans/export_windows.R
suppressMessages({library(here); library(GenomicRanges)})
source(here("paths.R"))

by_gene <- readRDS(file.path(out_score, "promoter_windows_by_gene.rds"))
windows <- unlist(by_gene)
windows$entrez <- rep(names(by_gene), lengths(by_gene))

gene_windows <- data.frame(chr = as.character(seqnames(windows)), start0 = start(windows) - 1L, end = end(windows), entrez = windows$entrez)
write.table(gene_windows, file.path(window_scan_dir, "gene_windows.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

union_windows <- reduce(windows, ignore.strand = TRUE)
padded <- data.frame(chr = as.character(seqnames(union_windows)), start0 = pmax(start(union_windows) - 1L - 25L, 0L), end = end(union_windows) + 25L)
write.table(padded, file.path(window_scan_dir, "union_windows_pad25.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("promoter windows:", length(windows), "of", length(by_gene), "genes; merged windows:", length(union_windows), "(", sum(width(union_windows)), "bp )\n")
