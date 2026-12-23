# Supplementary Figure 2: all motifs, unsupervised and manual alignment (runs the alignment part of step 1 again)
source(here::here("paths.R"))
x <- readLines(here::here("code", "01_motif_alignment.Rmd"), encoding = "UTF-8")
end <- grep("^```\\{r unsupervised-consensus", x) - 1
writeLines(x[1:end], tmp <- tempfile(fileext = ".Rmd"), useBytes = TRUE)
pdf(NULL)
source(knitr::purl(tmp, output = tempfile(fileext = ".R"), quiet = TRUE), echo = FALSE)
invisible(dev.off())

library(grid); library(motifStack)
rc <- function(n) sub("\\(RC\\)$", "", n)
top <- rc(vapply(rev(aligned_motifs_order), function(m) m@name, ""))    # first element = top row
A <- setNames(rev(aligned_motifs_order), top)
B <- setNames(stack_pfms, c("PPRE motif", manual_alignment$Motif_name))
ids <- c("PPRE motif", manual_alignment$Motif_name); A <- A[ids]; B <- B[ids]
stopifnot(!any(is.na(names(A))), length(A) == 43)
trim <- function(L) { used <- Reduce(`|`, lapply(L, function(m) apply(m@mat, 2, function(v) max(v) - min(v) > 1e-6)))
  r <- range(which(used)); lapply(L, function(m) { m@mat <- m@mat[, r[1]:r[2], drop=FALSE]; m }) }
A <- trim(A); B <- trim(B); na <- ncol(A[[1]]@mat); nb <- ncol(B[[1]]@mat); cat("columns", na, nb, "\n")
W <- 7.2; H <- 9.6; lab <- 1.35; gap <- 0.2; pitch <- (W - lab - gap - 0.05) / (na + nb); wa <- na * pitch; wb <- nb * pitch
rowh <- (H - 0.55) / length(ids)
draw <- function() {
  grid.newpage()
  txt <- function(t, x, y, ...) grid.text(t, x=unit(x,"in"), y=unit(y,"in"), ...)
  txt("A  Unsupervised alignment (motifStack)", lab, H - 0.12, just="left", gp=gpar(fontsize=9, fontface="bold"))
  txt("B  Manual alignment", lab + wa + gap, H - 0.12, just="left", gp=gpar(fontsize=9, fontface="bold"))
  for (i in seq_along(ids)) {
    y <- H - 0.25 - (i - 0.5) * rowh
    txt(ids[i], lab - 0.06, y, just="right", gp=gpar(fontsize=7, fontface=if (i == 1) "bold" else "plain"))
    for (p in list(list(A[[i]], lab, wa), list(B[[i]], lab + wa + gap, wb))) {
      pushViewport(viewport(x=unit(p[[2]],"in"), y=unit(y,"in"), width=unit(p[[3]],"in"), height=unit(rowh*0.92,"in"), just=c("left","center")))
      plotMotifLogo(p[[1]], motifName="", newpage=FALSE, margins=c(0,0,0,0), xaxis=FALSE, yaxis=FALSE, xlab=NA, ylab="", font="Arial")
      popViewport()
    }
  }
  for (p in list(list(na, lab), list(nb, lab + wa + gap))) {
    txt(seq_len(p[[1]]), p[[2]] + (seq_len(p[[1]]) - 0.5) * pitch, 0.22, gp=gpar(fontsize=5))
    txt("Alignment position", p[[2]] + p[[1]] * pitch / 2, 0.07, gp=gpar(fontsize=7))
  }
}
dir.create(file.path(figures_dir, "article"), showWarnings = FALSE, recursive = TRUE)
cairo_pdf(file.path(figures_dir, "article", "FigureS2.pdf"), width=W, height=H); draw(); dev.off()

