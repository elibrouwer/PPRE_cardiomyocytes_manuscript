# Figure 1D-G on one page (needs step 3). Panel D is drawn with the code of the heatmap chunk of step 3.
source(here::here("paths.R"))
parts_dir <- file.path(figures_dir, "article", "panels")   # panels that are only used in the article figures
dir.create(parts_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(dplyr)); suppressMessages(library(ggplot2)); library(grid)

jaccard_matrix <- as.matrix(read.csv(file.path(out_hits, "motif_jaccard_percent_42.csv"), row.names = 1, check.names = FALSE))
x <- readLines(here::here("code", "03_motif_hits.Rmd"), encoding = "UTF-8")
a <- which(startsWith(x, "```{r p03-motif-jaccard-heatmap")); b <- a + which(x[-seq_len(a)] == "```")[1]
code <- x[(a + 1):(b - 1)]
code <- code[!grepl("^save_panel|^jaccard_figure$", code)]
eval(parse(text = code, encoding = "UTF-8"))

pt9 <- 9 / .pt
d <- jaccard_figure
d$layers <- d$layers[-c(3, 4)]              # no cell values; motif IDs stay
for (i in seq_along(d$layers)) if (inherits(d$layers[[i]]$geom, "GeomText")) d$layers[[i]]$aes_params$size <- pt9
d$layers[[length(d$layers) - 1]]$aes_params$size <- 1.8
d <- suppressMessages(d +
  scale_x_continuous(expand = expansion(0), limits = c(-13.3, 66.3)) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 3)),
         fill = guide_colourbar(order = 2, barwidth = 0.55, barheight = 4.5, ticks.colour = "black", ticks.linewidth = 0.3)) +
  theme(legend.position = c(0.995, 0.31), legend.justification = c(1, 1), legend.box = "horizontal", legend.box.just = "top",
        legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 9), legend.key.size = unit(0.32, "cm"),
        legend.spacing.x = unit(0.1, "cm"), plot.margin = margin(0, 0, 0, 0)))

inv <- read.csv(motif_inventory, fileEncoding = "UTF-8-BOM")
s <- read.csv(file.path(out_hits, "motif_summary_chipseeker_42.csv")) %>% rename(motif = Motif_name) %>%
  left_join(inv %>% select(motif = motif_id, name), by = "motif")
stopifnot(nrow(s) == 42, !anyNA(s$name))
s$family <- factor(ifelse(grepl("::", s$name), "Full-PPAR::RXR", ifelse(startsWith(s$name, "PPAR"), "Half-PPAR", "Half-RXR")),
                   levels = c("Half-PPAR", "Half-RXR", "Full-PPAR::RXR"))
print(table(s$family))
cols <- c("Half-PPAR" = "#4F86D9", "Half-RXR" = "#D96C6C", "Full-PPAR::RXR" = "#9A86CC")
th <- theme_classic(base_size = 9) + theme(axis.text = element_text(size = 9, colour = "black"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 9), legend.title = element_blank(), plot.margin = margin(3, 4, 3, 2))
millions <- function(v) paste0(v / 1e6, "M")
sp <- cor.test(s$Mean_width, s$N_amount, method = "spearman", exact = FALSE)
e <- ggplot(s, aes(Mean_width, N_amount)) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.4, formula = y ~ x) +
  geom_point(aes(colour = family), size = 1.4, alpha = 0.85) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, size = pt9, label = sprintf("rho = %.2f, p = %.2g", sp$estimate, sp$p.value)) +
  scale_colour_manual(values = cols, labels = c("PPAR half", "RXR half", "PPAR::RXR")) +
  scale_y_log10(breaks = c(5e5, 1e6, 3e6, 5e6), labels = millions, expand = expansion(mult = c(0.05, 0.18))) +
  labs(x = "Motif width (bp)", y = "FIMO hits") + th
box <- function(y, ylab, lab = waiver()) {
  p <- kruskal.test(s[[y]] ~ s$family)$p.value
  ggplot(s, aes(family, .data[[y]], fill = family)) +
    geom_boxplot(alpha = 0.7, width = 0.55, outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(width = 0.12, height = 0, size = 0.9) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, size = pt9, label = sprintf("K-W p = %.2g", p)) +
    scale_fill_manual(values = cols) +
    scale_x_discrete(labels = c("PPAR
half", "RXR
half", "PPAR::
RXR")) +
    scale_y_continuous(labels = lab, expand = expansion(mult = c(0.05, 0.22))) +
    labs(x = NULL, y = ylab) + th + theme(legend.position = "none")
}
set.seed(1)
f <- box("N_amount", "FIMO hits", millions); g <- box("Mean_width", "Motif width (bp)")
e <- e + theme(legend.position = "top", legend.margin = margin(0, 0, -6, -20), legend.key.size = unit(0.3, "cm"),
               legend.key.spacing.x = unit(1, "pt"), legend.key.spacing.y = unit(0, "pt")) + guides(colour = guide_legend(nrow = 2))

draw <- function() {
  grid.newpage()
  W <- 7.2; H <- 5.6
  put <- function(p, l, t, w, h) print(p, vp = viewport(x = l / W, y = 1 - t / H, width = w / W, height = h / H, just = c("left", "top")))
  set.seed(1)
  put(d, 0, 0.1, 7.2, 5.48)
  put(e, 3.35, 0.05, 2.0, 1.85); put(f, 5.38, 0.05, 1.82, 1.85); put(g, 5.38, 2.0, 1.82, 1.72)
  lab <- function(t, l, top) grid.text(t, x = l / W, y = 1 - top / H, just = c("left", "top"), gp = gpar(fontsize = 11, fontface = "bold"))
  lab("D", 0.02, 0); lab("E", 3.33, 0); lab("F", 5.33, 0); lab("G", 5.33, 1.95)
}
cairo_pdf(file.path(parts_dir, "Figure1DEFG.pdf"), width = 7.2, height = 5.6); draw(); invisible(dev.off())
