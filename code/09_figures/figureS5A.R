# Supplementary Figure 5A: cell type composition per donor (needs step 8)
source(here::here("paths.R"))
parts_dir <- file.path(figures_dir, "article", "panels")   # panels that are only used in the article figures
dir.create(parts_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})
s <- read.csv(file.path(out_snrna, "step2_atlas_figures", "celltype_share_per_donor.csv"), check.names=FALSE)
d <- read.csv(here::here("data", "tables", "donor_disease.csv")); s <- merge(s, d)
types <- c("cardiac muscle cell","fibroblast of cardiac tissue","mural cell","endothelial cell","myeloid cell","lymphocyte","adipocyte","mast cell","cardiac neuron","unknown")
labs <- c("cardiomyocyte","fibroblast","mural cell","endothelial cell","myeloid cell","lymphocyte","adipocyte","mast cell","cardiac neuron","unlabelled")
l <- pivot_longer(s, all_of(types), names_to="type", values_to="share")
l$type <- factor(labs[match(l$type, types)], labs)
ord <- s$donor_id[order(s[["cardiac muscle cell"]])]; l$donor_id <- factor(l$donor_id, ord)
n <- table(d$disease)
l$disease <- factor(l$disease, c("Non-diseased","DCM","ARVC","NCCM"), labels=sprintf("%s\n(%d)", c("Non-diseased","DCM","ARVC","NCCM"), n[c("Non-diseased","DCM","ARVC","NCCM")]))
p <- ggplot(l, aes(donor_id, share/100, fill=type)) + geom_col(width=0.85, position=position_stack(reverse=TRUE)) +
  facet_grid(~disease, scales="free_x", space="free_x") +
  scale_fill_manual(values=c("#1f77b4","#e377c2","#7f7f7f","#2ca02c","#8c564b","#9467bd","#d62728","#ff7f0e","#bcbd22","#17becf")) +
  scale_y_continuous(expand=c(0,0)) + labs(x="Donor", y="Fraction of nuclei", fill=NULL) +
  theme_classic(base_size=8) + theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=5, colour="black"),
    axis.text.y=element_text(colour="black"), strip.background=element_blank(), strip.text=element_text(size=7, face="bold"),
    legend.position="bottom", legend.key.size=unit(0.28,"cm"), panel.spacing=unit(9,"pt"), plot.margin=margin(3,12,3,3), strip.clip="off") +
  guides(fill=guide_legend(nrow=2))
ggsave(file.path(parts_dir, "S5A.pdf"), p, width=7.0, height=3.6, device=cairo_pdf)

