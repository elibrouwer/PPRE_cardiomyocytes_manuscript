# Writes the other supplementary tables to results/tables/ (Tables S3 and S4 are written by step 4). Needs steps 3, 4 and 8.
source(here::here("paths.R"))
library(writexl)
save_table <- function(sheets, name) write_xlsx(sheets, file.path(tables_dir, name))
read_table <- function(...) read.csv(file.path(...), check.names = FALSE)

# Table S1: the 42 motifs
save_table(list(motifs = read.csv(motif_inventory, fileEncoding = "UTF-8-BOM", check.names = FALSE)), "Table_S1_42motifs.xlsx")

# Table S2: scan statistics per motif and the overlap between the motifs
save_table(list(FIMO_statistics = read_table(out_hits, "motif_summary_chipseeker_42.csv"),
                overlap_percent = read_table(out_hits, "motif_overlap_percent_42.csv"),
                jaccard_percent = read_table(out_hits, "motif_jaccard_percent_42.csv")), "Table_S2_42motifs.xlsx")

# Table S5: over-representation analysis and GSEA
cm <- read_table(out_score, "ORA_GOBP_list_size_summary.csv")
genome <- read_table(out_score, "ORA_GOBP_list_size_summary_genome_background.csv")
cm_terms <- read_table(out_score, "ORA_GOBP_list_size_terms.csv")
top_terms <- sapply(cm$top_n, function(n) paste(head(cm_terms$Description[cm_terms$top_n == n], 5), collapse = "; "))
gsea <- read_table(out_score, "GSEA_GOBP_CM_expressed.csv")
summary_sheet <- rbind(
  data.frame(Analysis = paste("ORA top", cm$top_n), Background = "CM-expressed scored genes", Significant_GO_BP_terms = cm$significant_terms, Top_terms = top_terms),
  data.frame(Analysis = paste("ORA top", genome$top_n), Background = "genome (default)", Significant_GO_BP_terms = genome$significant_terms, Top_terms = genome$top_terms),
  data.frame(Analysis = "GSEA, full ranking", Background = "ranking of CM-expressed scored genes", Significant_GO_BP_terms = nrow(gsea),
             Top_terms = paste(head(gsea$Description, 5), collapse = "; ")))
save_table(list(S5_summary = summary_sheet,
                S5_ORA_top5000_genome_bg = read_table(out_score, "ORA_GOBP_CM_expressed_default_universe.csv"),
                S5_ORA_CM_background = cm_terms,
                S5_GSEA_CM_ranked = gsea), "Table_S5_42motifs.xlsx")

# Tables S6 and S7 are curated by hand (ChIP-Atlas experiments and published PPREs) and are part of the repository
file.copy(here::here("data", "tables", "Table_S6_S7_ChIPAtlas_experiments_and_published_PPREs.xlsx"), tables_dir, overwrite = TRUE)

# Table S8: high-scoring genes (top 10% of the score) that are well expressed in ventricular cardiomyocytes
states <- read_table(out_snrna, "step6_receptor_gating_and_variability", "step6_highPPRE_constitutive_vs_dynamic.csv")
receptor <- read_table(out_snrna, "step8_receptor_positive_genes", "step8_positive_vs_negative.csv")
genes <- states[states$mean_logexpr >= 0.2, ]
low <- function(x) x <= quantile(x, 1 / 3)
high <- function(x) x >= quantile(x, 2 / 3)
genes$Class <- "intermediate"
genes$Class[low(genes$excess_variance) & low(genes$between_state_eta2)] <- "constitutive"
genes$Class[high(genes$excess_variance) & high(genes$between_state_eta2)] <- "state-variable"
found <- match(genes$ENSEMBL, receptor$ENSEMBL)
difference <- receptor$mean_effect[found]
p_value <- receptor$p[found]
# BH correction within each class, not shown for the intermediate genes
p_adjusted <- ave(p_value, genes$Class, FUN = function(p) p.adjust(p, "BH"))
shown <- genes$Class != "intermediate"
table_s8 <- data.frame("Ensembl ID" = genes$ENSEMBL, "Gene" = genes$SYMBOL, "Class" = genes$Class,
                       "PPRE score (percentile)" = genes$PPRE_score, "Mean log-normalised expression" = genes$mean_logexpr,
                       "Excess variance" = genes$excess_variance, "Between-state share (%)" = 100 * genes$between_state_eta2,
                       "Receptor-positive minus negative (log2 CPM)" = ifelse(shown, difference, NA),
                       "BH-adjusted p (receptor test)" = ifelse(shown, p_adjusted, NA), check.names = FALSE)
print(table(table_s8$Class))
save_table(list(Genes = table_s8), "Table_S8_cardiomyocyte_state_genes.xlsx")
