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

pt8 <- 8 / .pt; pt7 <- 7 / .pt
d <- jaccard_figure
d$layers <- d$layers[-c(3, 4)]              # no cell values; motif IDs stay
n <- length(d$layers)
d$layers[[n - 2]]$aes_params$size <- pt7     # motif IDs
d$layers[[n - 1]]$aes_params$size <- 1.6     # database squares
d$layers[[n]]$aes_params$size <- pt8         # receptor names
d <- suppressMessages(d +
  scale_x_continuous(expand = expansion(0), limits = c(-11.1, 68.5)) +
  coord_cartesian(clip = "off") +
  guides(colour = "none",                      # drawn below, together with the legend of the motif types
         fill = guide_colourbar(barwidth = 0.5, barheight = 4.6, ticks.colour = "black", ticks.linewidth = 0.3)) +
  theme(legend.position = c(0.995, 0.31), legend.justification = c(1, 1),
        legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 8), plot.margin = margin(0, 0, 0, 0)))

inv <- read.csv(motif_inventory, fileEncoding = "UTF-8-BOM")
s <- read.csv(file.path(out_hits, "motif_hit_summary_42.csv")) %>% rename(motif = Motif_name) %>%
  left_join(inv %>% select(motif = motif_id, name), by = "motif")
stopifnot(nrow(s) == 42, !anyNA(s$name))
s$family <- factor(ifelse(grepl("::", s$name), "Full-PPAR::RXR", ifelse(startsWith(s$name, "PPAR"), "Half-PPAR", "Half-RXR")),
                   levels = c("Half-PPAR", "Half-RXR", "Full-PPAR::RXR"))
print(table(s$family))
cols <- c("Half-PPAR" = "#4F86D9", "Half-RXR" = "#D96C6C", "Full-PPAR::RXR" = "#9A86CC")
th <- theme_classic(base_size = 8) + theme(axis.text = element_text(size = 8, colour = "black"), axis.title = element_text(size = 8),
  axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), legend.position = "none", plot.margin = margin(3, 4, 3, 2))
millions <- function(v) paste0(v / 1e6, "M")
hit_breaks <- c(5e5, 1e6, 2e6, 4e6)
sp <- cor.test(s$Mean_width, s$N_amount, method = "spearman", exact = FALSE)
e <- ggplot(s, aes(Mean_width, N_amount)) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.4, formula = y ~ x) +
  geom_point(aes(colour = family), size = 1.2, alpha = 0.8) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, size = pt8, label = sprintf("rho = %.2f, p = %.2g", sp$estimate, sp$p.value)) +
  scale_colour_manual(values = cols) +
  scale_x_continuous(breaks = c(8, 12, 16, 20)) +
  scale_y_log10(breaks = hit_breaks, labels = millions, expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Motif width (bp)", y = "FIMO hits") + th
box <- function(y, ylab, y_scale) {
  p <- kruskal.test(s[[y]] ~ s$family)$p.value
  ggplot(s, aes(family, .data[[y]], fill = family)) +
    geom_boxplot(alpha = 0.7, width = 0.55, outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(width = 0.2, height = 0, size = 0.6, alpha = 0.7) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, size = pt8, label = sprintf("K-W p = %.2g", p)) +
    scale_fill_manual(values = cols) +
    scale_x_discrete(labels = c("PPAR
half", "RXR
half", "PPAR::
RXR")) +
    y_scale +
    labs(x = NULL, y = ylab) + th
}
set.seed(1)
room <- expansion(mult = c(0.05, 0.22))      # space for the p value above the points
f <- box("N_amount", "FIMO hits", scale_y_log10(breaks = hit_breaks, labels = millions, expand = room))   # same axis as panel E
g <- box("Mean_width", "Motif width (bp)", scale_y_continuous(breaks = c(8, 12, 16, 20), expand = room))

# E and F get the same heights and F and G the same widths, so that their axes are on one line
e <- ggplotGrob(e); f <- ggplotGrob(f); g <- ggplotGrob(g)
e$heights <- f$heights <- unit.pmax(e$heights, f$heights)
f$widths <- g$widths <- unit.pmax(f$widths, g$widths)

W <- 7.2; H <- 5.45                          # inches
# legend with coloured symbols, l and top in inches
key <- function(title, labels, colours, shape, l, top) {
  grid.text(title, x = l / W, y = 1 - top / H, just = c("left", "top"), gp = gpar(fontsize = 8, fontface = "bold"))
  for (i in seq_along(labels)) {
    y <- unit(1 - (top + 0.08 + 0.165 * i) / H, "npc")
    grid.points(unit((l + 0.06) / W, "npc"), y, pch = shape, size = unit(6, "pt"), gp = gpar(col = colours[i]))
    grid.text(labels[i], x = (l + 0.18) / W, y = y, just = "left", gp = gpar(fontsize = 8))
  }
}
draw <- function() {
  grid.newpage()
  put <- function(p, l, t, w, h) {
    pushViewport(viewport(x = l / W, y = 1 - t / H, width = w / W, height = h / H, just = c("left", "top")))
    grid.draw(if (is_ggplot(p)) ggplotGrob(p) else p)
    popViewport()
  }
  set.seed(1)
  put(d, 0, 0.15, 7.2, 5.29)            # 0.15: top of the heatmap at the height of the axes of E and F
  put(e, 3.38, 0.17, 1.8, 1.7); put(f, 5.45, 0.17, 1.75, 1.7); put(g, 5.45, 2.07, 1.75, 1.65)
  key("Motif type", c("PPAR half", "RXR half", "PPAR::RXR"), cols, 16, 5.5, 3.84)
  key("Motif database", names(db_colours), db_colours, 15, 5.5, 4.55)
  lab <- function(t, l, top) grid.text(t, x = l / W, y = 1 - top / H, just = c("left", "top"), gp = gpar(fontsize = 11, fontface = "bold"))
  lab("D", 0.02, 0); lab("E", 3.3, 0); lab("F", 5.45, 0); lab("G", 5.45, 1.9)
}
cairo_pdf(file.path(parts_dir, "Figure1DEFG.pdf"), width = W, height = H); draw(); invisible(dev.off())
