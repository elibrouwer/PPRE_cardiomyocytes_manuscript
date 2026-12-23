# Figure 1B: PPRE motif, manual and unsupervised consensus logo (needs step 1)
source(here::here("paths.R"))
parts_dir <- file.path(figures_dir, "article", "panels")   # panels that are only used in the article figures
dir.create(parts_dir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({library(motifStack); library(grid)})
cons <- readRDS(file.path(out_alignment, "consensus_pfms.rds"))

ppre <- strsplit("AAATCAGGTCAAAGGTCA", "")[[1]]
ppre_mat <- sapply(ppre, function(b) as.numeric(c("A", "C", "G", "T") == b))
as_pfm <- function(m, name) { dimnames(m) <- list(c("A", "C", "G", "T"), seq_len(ncol(m))); new("pfm", mat = m, name = name) }
# consensus column 1 sits at PPRE position 4 (half-sites: consensus 3-8 and 10-15 = PPRE 6-11 and 13-18);
# consensus columns 16-17 (no information) fall outside the 18-bp grid and are not drawn
rows <- list(manual = as_pfm(cons$manual[, 1:15], "manual"), unsupervised = as_pfm(cons$unsupervised[, 1:15], "unsupervised"))

W <- 4.4; H <- 2.55                              # inches
left <- 0.48; right <- W - 0.03; cw <- (right - left) / length(ppre)
xin <- function(col) left + col * cw             # right edge of column `col`, in inches
ux <- function(x) unit(x, "in"); txt <- function(label, x, y, size = 9.5, ...) grid.text(label, ux(x), ux(y), gp = gpar(fontsize = size, ...))

logo <- function(pfm, first_col, n_col, y, h, ic) {
  pushViewport(viewport(x = ux(xin(first_col - 1)), y = ux(y), width = ux(n_col * cw), height = ux(h), just = c("left", "bottom")))
  plotMotifLogo(pfm, motifName = "", ic.scale = ic, xaxis = FALSE, yaxis = FALSE, xlab = NA, ylab = "",
                margins = c(0, 0, 0, 0), newpage = FALSE)
  popViewport()
}
y_axis <- function(y, h) {
  grid.segments(ux(left - 0.02), ux(y), ux(left - 0.02), ux(y + h), gp = gpar(lwd = 0.7))
  for (v in 0:2) {
    grid.segments(ux(left - 0.05), ux(y + h * v / 2), ux(left - 0.02), ux(y + h * v / 2), gp = gpar(lwd = 0.7))
    grid.text(v, ux(left - 0.07), ux(y + h * v / 2), just = "right", gp = gpar(fontsize = 9.5))
  }
}

# vertical layout (inches from the bottom)
pos_y <- 0.25; un_y <- 0.37; man_y <- 1.20; logo_h <- 0.63; ppre_y <- 2.05; ppre_h <- 0.26

draw <- function() {
  grid.newpage()
  logo(as_pfm(ppre_mat, "PPRE motif"), 1, 18, ppre_y, ppre_h, ic = FALSE)
  logo(rows$manual, 4, 15, man_y, logo_h, ic = TRUE)
  logo(rows$unsupervised, 4, 15, un_y, logo_h, ic = TRUE)
  y_axis(man_y, logo_h); y_axis(un_y, logo_h)
  grid.text("Information (bits)", ux(0.08), ux((un_y + man_y + logo_h) / 2), rot = 90, gp = gpar(fontsize = 10.5))
  for (s in list(list("PPAR motif", 6, 11), list("RXR motif", 13, 18))) {       # one box through all three rows
    grid.rect(x = ux(xin(s[[2]] - 1)), y = ux(un_y - 0.015), width = ux((s[[3]] - s[[2]] + 1) * cw),
              height = ux(ppre_y + ppre_h + 0.03 - un_y + 0.015), just = c("left", "bottom"), gp = gpar(col = "red", fill = NA, lwd = 1.2))
    txt(s[[1]], (xin(s[[2]] - 1) + xin(s[[3]])) / 2, ppre_y + ppre_h + 0.12, 11, fontface = "bold")
  }
  txt("PPRE motif", (left + xin(5)) / 2, ppre_y + ppre_h + 0.12, 11.5, fontface = "bold")
  grid.text("Manual", ux(left + 0.02), ux(man_y + logo_h + 0.09), just = "left", gp = gpar(fontsize = 10.5, fontface = "bold"))
  grid.text("Unsupervised", ux(left + 0.02), ux(un_y + logo_h + 0.09), just = "left", gp = gpar(fontsize = 10.5, fontface = "bold"))
  for (i in seq_along(ppre)) txt(i, xin(i - 0.5), pos_y, 9.5)
  txt("Position", (left + right) / 2, 0.08, 10.5)
}
cairo_pdf(file.path(parts_dir, "Figure1B.pdf"), width = W, height = H); draw(); invisible(dev.off())
