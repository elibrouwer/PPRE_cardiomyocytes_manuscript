# Panels of Supplementary Figures 3 and 4A (needs steps 3 and 4)
source(here::here("paths.R"))
parts_dir <- file.path(figures_dir, "article", "panels")   # panels that are only used in the article figures
dir.create(parts_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(ggrepel)})
rd <- function(...) read.csv(file.path(...), stringsAsFactors = FALSE)

motifs <- read.csv(motif_table)
d <- rd(out_hits, "motif_summary_chipseeker_42.csv") %>% rename(motif = Motif_name) %>%
  left_join(select(motifs, motif, database), by = "motif") %>%
  left_join(select(read.csv(motif_inventory, fileEncoding = "UTF-8-BOM"), motif = motif_id, native_id, data_type), by = "motif")
d$db <- factor(d$database, levels = c("HOCOMOCO", "JASPAR", "CIS-BP"))
d$src <- factor(case_when(grepl("HocoMoco", d$native_id) ~ "HOCOMOCO-derived", tolower(d$data_type) == "chip-seq" ~ "ChIP-seq",
                          grepl("SMiLE", d$data_type, ignore.case = TRUE) ~ "SMiLE-seq", TRUE ~ "SELEX-type"),
                levels = c("ChIP-seq", "SELEX-type", "SMiLE-seq", "HOCOMOCO-derived"))
stopifnot(nrow(d) == 42, !anyNA(d$db))

db_cols  <- c("HOCOMOCO" = "#F0524D", "JASPAR" = "#3A7DBF", "CIS-BP" = "#4DAF4A")
src_cols <- c("ChIP-seq" = "#E8A33D", "SELEX-type" = "#B07AA1", "SMiLE-seq" = "#D9C7A3", "HOCOMOCO-derived" = "#5B4B49")
th <- theme_classic(base_size = 10) + theme(axis.text = element_text(colour = "black"), legend.title = element_blank())

# A-D: light boxes so that the median and every motif stay visible; points are jittered sideways only
box <- function(g, y, cols, xlab, ylab, millions = FALSE) {
  n <- table(d[[g]]); lab <- setNames(paste0(sub("HOCOMOCO-derived", "HOCOMOCO-\nderived", names(n)), "\n(n = ", as.vector(n), ")"), names(n))
  kw <- kruskal.test(d[[y]], d[[g]])$p.value
  cat(sprintf("%s by %s: Kruskal-Wallis p = %s; n = %s\n", y, g, signif(kw, 2), paste(names(n), n, collapse = ", ")))
  p <- ggplot(d, aes(.data[[g]], .data[[y]])) +
    geom_boxplot(aes(fill = .data[[g]]), width = 0.55, alpha = 0.3, colour = "black", linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(colour = .data[[g]]), position = position_jitter(width = 0.16, height = 0, seed = 1), size = 1.8, alpha = 0.9) +
    annotate("text", x = 0.6, y = max(d[[y]]) * 1.09, hjust = 0, size = 3.2, label = paste0("Kruskal–Wallis, p = ", signif(kw, 2))) +
    scale_fill_manual(values = cols) + scale_colour_manual(values = cols) + scale_x_discrete(labels = lab) +
    labs(x = xlab, y = ylab) + th + theme(legend.position = "none")
  if (millions) p <- p + scale_y_continuous(labels = function(v) v / 1e6, limits = c(0, max(d[[y]]) * 1.13))
  p
}
pA <- box("db", "N_amount", db_cols, "Motif database", "FIMO hits (millions)", TRUE)
pB <- box("db", "Mean_width", db_cols, "Motif database", "Motif width (bp)")
pC <- box("src", "N_amount", src_cols, "Experimental source", "FIMO hits (millions)", TRUE)
pD <- box("src", "Mean_width", src_cols, "Experimental source", "Motif width (bp)")

# E: differential H3K27ac regions with at least one hit
ov <- rd(out_hits, "H3K27ac_overlap_merged_regions_42.csv")
ol <- ov %>% left_join(select(motifs, motif, database), by = c("motif_id" = "motif")) %>%
  pivot_longer(c(pct_hcm, pct_pln), names_to = "set", values_to = "pct") %>%
  mutate(set = factor(ifelse(set == "pct_hcm", "HCM regions", "ACM/DCM regions"), levels = c("HCM regions", "ACM/DCM regions")),
         database = factor(database, levels = c("HOCOMOCO", "JASPAR", "CIS-BP")))
ord <- ol %>% group_by(database, motif_id) %>% summarise(m = mean(pct), .groups = "drop") %>% arrange(database, m) %>% pull(motif_id)
ol$motif_id <- factor(ol$motif_id, levels = unique(ord))
cat(sprintf("H3K27ac: regions HCM %d, ACM/DCM %d; mean overlap %.1f%% / %.1f%%\n", ov$regions_hcm_total[1], ov$regions_pln_total[1], mean(ov$pct_hcm), mean(ov$pct_pln)))
pE <- ggplot(ol, aes(pct, motif_id, fill = set)) + geom_col(position = position_dodge(width = 0.7), width = 0.7) +
  facet_grid(database ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("HCM regions" = "#1B9E9E", "ACM/DCM regions" = "#C2478C")) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + labs(x = "Regions with at least one motif hit (%)", y = NULL) + th +
  theme(axis.text.y = element_text(size = 7.5), legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(size = 9), legend.key.size = unit(0.4, "cm"))

# F: share of hits inside repeat elements, coloured by receptor, dashed line = expected share
rp <- rd(out_hits, "hits_in_repeats_vs_expected_42.csv"); rp$motif <- factor(rp$motif, levels = rp$motif[order(rp$pct_in_repeat)])
cat(sprintf("Repeats: median %.1f%% (range %.1f-%.1f), expected %.2f%%\n", median(rp$pct_in_repeat), min(rp$pct_in_repeat), max(rp$pct_in_repeat), rp$expected_pct[1]))
pF <- ggplot(rp, aes(pct_in_repeat, motif, fill = receptor)) + geom_col(width = 0.8) + geom_vline(xintercept = rp$expected_pct[1], linetype = "dashed") +
  scale_fill_manual(values = c(PPARA = "#73A2E6", PPARD = "#8CB4EE", PPARG = "#B7D0F5", RXRA = "#E58C8C", RXRB = "#EDAAAA", RXRG = "#F4C9C9", "PPARA::RXRA" = "#9A86CC", "PPARG::RXRA" = "#9A86CC")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) + labs(x = "FIMO hits inside repeat elements (%)", y = NULL) + th +
  guides(fill = guide_legend(ncol = 3)) + theme(axis.text.y = element_text(size = 7.5), legend.position = "bottom", legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 8))

# four source labels must not touch each other
pC <- pC + theme(axis.text.x = element_text(size = 7.6)); pD <- pD + theme(axis.text.x = element_text(size = 7.6))
# Supp. Fig. 4A: sites per promoter against promoter length
s <- rd(out_score, "PPRE_gene_scores_sitecount.csv")
known <- c("CPT1A", "CPT1B", "HADHA", "HADHB", "ACADVL"); recep <- c("PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG")
s$grp <- ifelse(s$SYMBOL %in% known, "Known PPRE-responsive", ifelse(s$SYMBOL %in% recep, "PPAR / RXR gene", "other"))
ref <- s[s$grp != "other", ]
cat(sprintf("Sites per promoter: genes %d, median %.0f (IQR %.0f-%.0f); known genes %d-%d sites\n", nrow(s), median(s$n_sites),
            quantile(s$n_sites, .25), quantile(s$n_sites, .75), min(s$n_sites[s$SYMBOL %in% known]), max(s$n_sites[s$SYMBOL %in% known])))
gA <- ggplot(s, aes(promoter_length / 1000, n_sites + 1)) + geom_point(colour = "grey70", size = 0.5, alpha = 0.4) +
  geom_smooth(data = s[s$promoter_length >= 4000, ], method = "gam", formula = y ~ s(x, bs = "cs"), colour = "black", se = FALSE, linewidth = 0.7) +
  geom_point(data = ref, aes(colour = grp), size = 2.4) +
  geom_label_repel(data = ref, aes(label = SYMBOL, colour = grp), size = 3.1, fontface = "bold", show.legend = FALSE, max.overlaps = Inf, box.padding = 0.7, label.size = NA, label.padding = 0.1, fill = scales::alpha("white", 0.85), point.padding = 0.3, min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = c("Known PPRE-responsive" = "#D96C6C", "PPAR / RXR gene" = "#4F86D9")) + scale_x_log10() + scale_y_log10(breaks = c(1, 10, 100), labels = c("1", "10", "100")) +
  labs(x = "Promoter length (kb, log scale)", y = "PPRE sites per promoter + 1 (log scale)") + th + theme(legend.position = "bottom")

# separate panels without letters (the letters are added by assemble_figures.R)
for (x in list(list(pA, "S3A", 4, 3), list(pB, "S3B", 4, 3), list(pC, "S3C", 4.3, 3.25), list(pD, "S3D", 4.3, 3.25),
               list(pE, "S3_H3K27ac", 3.9, 6.5), list(pF, "S3_repeats", 3.9, 6.5), list(gA, "S4A", 6.5, 4.5)))
  ggsave(file.path(parts_dir, paste0(x[[2]], ".pdf")), x[[1]], width = x[[3]], height = x[[4]], device = cairo_pdf, bg = "white")
