# Side-by-side figure of the unsupervised (MotifStack) and the manual alignment of the 42 motifs (run after 01_motif_alignment_human42.Rmd)
source(here::here("paths.R")); setwd(file.path(results_dir, "alignment_human42"))
suppressMessages({library(pdftools); library(png); library(grid)})
fa <- "aligned_motifs_human42_threshold0.5_preoriented.pdf"; fb <- "manual_alignment_human42_stack.pdf"
H <- 5000
szA <- pdf_pagesize(fa); szB <- pdf_pagesize(fb)
A <- pdf_render_page(fa, page = 1, dpi = 72 * H / szA$height, numeric = TRUE)
B <- pdf_render_page(fb, page = 1, dpi = 72 * H / szB$height, numeric = TRUE)
cat("A", dim(A), "B", dim(B), "\n")
wA <- dim(A)[2] / dim(A)[1]; wB <- dim(B)[2] / dim(B)[1]          # width / height of each panel
# PPRE canvas: columns 1-18 of the reference PPRE motif; half-sites AGGTCA = columns 6-11 (PPAR) and 13-18 (RXR) in panel B
# measured on the rendered panel B: column 1 centre at 7.73% of the width, column 18 centre at 71.6%
x1 <- 0.0773; x18 <- 0.7164; step <- (x18 - x1) / 17
colL <- function(c) x1 + (c - 1) * step - step / 2; colR <- function(c) x1 + (c - 1) * step + step / 2
gap <- 0.04; total_w <- wA + wB + gap
draw <- function() {
  grid.newpage()
  top <- 0.035
  pushViewport(viewport(layout = grid.layout(2, 3, heights = unit(c(top, 1 - top), "npc"), widths = unit(c(wA, gap, wB) / total_w, "npc"))))
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1)); grid.raster(A, interpolate = TRUE); popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 3)); grid.raster(B, interpolate = TRUE)
  for (rg in list(c(6, 11), c(13, 18))) grid.rect(x = unit((colL(rg[1]) + colR(rg[2])) / 2, "npc"), y = unit(0.5, "npc"), width = unit(colR(rg[2]) - colL(rg[1]), "npc"), height = unit(1, "npc"), gp = gpar(col = "#d7191c", fill = NA, lwd = 2))
  grid.text("PPAR motif", x = unit((colL(6) + colR(11)) / 2, "npc"), y = unit(1.012, "npc"), vjust = 0, gp = gpar(fontsize = 11, col = "#d7191c", fontface = "bold"))
  grid.text("RXR motif", x = unit((colL(13) + colR(18)) / 2, "npc"), y = unit(1.012, "npc"), vjust = 0, gp = gpar(fontsize = 11, col = "#d7191c", fontface = "bold"))
  popViewport()
  grid.text("A", x = unit(0.01, "npc"), y = unit(0.995, "npc"), just = c("left", "top"), gp = gpar(fontsize = 18, fontface = "bold"))
  grid.text("Alignment with MotifStack", x = unit(0.05, "npc"), y = unit(0.995, "npc"), just = c("left", "top"), gp = gpar(fontsize = 13, fontface = "bold"))
  grid.text("B", x = unit((wA + gap) / total_w + 0.01, "npc"), y = unit(0.995, "npc"), just = c("left", "top"), gp = gpar(fontsize = 18, fontface = "bold"))
  grid.text("Manual alignment", x = unit((wA + gap) / total_w + 0.05, "npc"), y = unit(0.995, "npc"), just = c("left", "top"), gp = gpar(fontsize = 13, fontface = "bold"))
  popViewport()
}
Wd <- 14; Ht <- Wd / total_w * (1 + 0.035)
png("alignment_panels_human42.png", width = Wd, height = Ht, units = "in", res = 200); draw(); dev.off()
pdf("alignment_panels_human42.pdf", width = Wd, height = Ht); draw(); dev.off()
cat("done", Wd, Ht, "\n")

# ---- each panel as its own PDF (Supplementary Figure 1A and 1B)
file.copy("aligned_motifs_human42_threshold0.5_preoriented.pdf", "SuppFig1A_MotifStack_alignment.pdf", overwrite = TRUE)
drawB <- function() {
  grid.newpage(); pushViewport(viewport(y = 0.475, height = 0.95)); grid.raster(B, interpolate = TRUE)
  for (rg in list(c(6, 11), c(13, 18))) grid.rect(x = unit((colL(rg[1]) + colR(rg[2])) / 2, "npc"), y = unit(0.5, "npc"), width = unit(colR(rg[2]) - colL(rg[1]), "npc"), height = unit(1, "npc"), gp = gpar(col = "#d7191c", fill = NA, lwd = 2))
  grid.text("PPAR motif", x = unit((colL(6) + colR(11)) / 2, "npc"), y = unit(1.012, "npc"), vjust = 0, gp = gpar(fontsize = 11, col = "#d7191c", fontface = "bold"))
  grid.text("RXR motif", x = unit((colL(13) + colR(18)) / 2, "npc"), y = unit(1.012, "npc"), vjust = 0, gp = gpar(fontsize = 11, col = "#d7191c", fontface = "bold"))
  popViewport()
}
pdf("SuppFig1B_manual_alignment.pdf", width = 7, height = 7 / wB * 1.05); drawB(); dev.off()
