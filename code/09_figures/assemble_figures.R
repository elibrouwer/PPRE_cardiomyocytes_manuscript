# Puts the panels together into Figures 1-4 and Supplementary Figures 1-7 as they are in the article (results/figures/article/).
# Run steps 1-8 first, then the other scripts in this folder:
#   figure1B.R, figure1DEFG.R, supp_figures3_4.R, figureS2.R, figureS5A.R
# Needs LaTeX (tinytex) and the R package pdftools.
source(here::here("paths.R"))
article_dir <- file.path(figures_dir, "article")
parts_dir <- file.path(article_dir, "panels")
work_dir <- file.path(tempdir(), "assemble")
dir.create(work_dir, showWarnings = FALSE)

repo <- function(...) file.path(figures_dir, ...)
part <- function(name) file.path(parts_dir, paste0(name, ".pdf"))

# one picture, placed x inches from the left and y inches from the top, w inches wide
img <- function(file, x, y, w) {
  stopifnot(file.exists(file))
  if (grepl("png$", file)) {
    size <- dim(png::readPNG(file))[2:1]                       # width, height
  } else {
    page <- pdftools::pdf_pagesize(file)[1, ]
    size <- c(page$width, page$height)
  }
  list(file = file, x = x, y = y, w = w, h = w * size[2] / size[1])
}
# a text label (panel letter or title)
txt <- function(label, x, y, pt = 11) list(label = label, x = x, y = y, pt = pt, h = pt / 72)

compose <- function(name, items) {
  width <- 7.2
  height <- max(sapply(items, function(i) i$y + i$h)) + 0.04
  lines <- c()
  for (k in seq_along(items)) {
    i <- items[[k]]
    if (is.null(i$file)) {
      bottom <- i$y + i$pt * 0.75 / 72
      content <- sprintf("\\fontsize{%d}{%d}\\selectfont\\bfseries %s", i$pt, i$pt, i$label)
    } else {
      bottom <- i$y + i$h
      copy <- sprintf("%s_%d.%s", name, k, tools::file_ext(i$file))     # short file names without spaces for LaTeX
      file.copy(i$file, file.path(work_dir, copy), overwrite = TRUE)
      content <- sprintf("\\includegraphics[width=%.3fin]{%s}", i$w, copy)
    }
    lines <- c(lines, sprintf("\\put(%.3f,%.3f){%s}", i$x, height - bottom, content))
  }
  tex <- c("\\documentclass{article}",
           sprintf("\\usepackage[paperwidth=%.3fin,paperheight=%.3fin,margin=0pt]{geometry}", width, height),
           "\\usepackage{graphicx,helvet,xcolor}\\renewcommand{\\familydefault}{\\sfdefault}\\pagestyle{empty}\\parindent=0pt\\topskip=0pt",
           sprintf("\\begin{document}\\setlength{\\unitlength}{1in}\\begin{picture}(%.3f,%.3f)(0,0)", width, height),
           lines, "\\end{picture}\\end{document}")
  writeLines(tex, file.path(work_dir, paste0(name, ".tex")))
  old <- setwd(work_dir); on.exit(setwd(old))
  tinytex::pdflatex(paste0(name, ".tex"))
  file.copy(paste0(name, ".pdf"), file.path(article_dir, paste0(name, ".pdf")), overwrite = TRUE)
}

# a figure that is already complete only gets its article number
copy_figure <- function(name, file) file.copy(file, file.path(article_dir, paste0(name, ".pdf")), overwrite = TRUE)

# Figure 1 (C is a hand-drawn scheme; the white box covers the letter in the drawing)
compose("Figure1", list(
  txt("Characterisation of publicly available PPRE motifs", 1.55, 0),
  txt("A", 0.02, 0.25), img(repo("Figure1", "Figure1A_motifs_per_receptor.pdf"), 0.1, 0.4, 2.5),
  txt("B", 2.75, 0.25), img(part("Figure1B"), 2.95, 0.3, 4.15),
  img(here::here("data", "figure_parts", "Figure1C_scheme.png"), 0.25, 3.08, 6.7),
  txt("\\color{white}\\rule{0.24in}{0.2in}", 0.21, 3.31), txt("C", 0.02, 3.22),
  img(part("Figure1DEFG"), 0, 4.55, 7.2)))

compose("Figure2", list(
  txt("A", 0, 0), img(repo("Figure2", "Figure2A_gene_overlap.pdf"), 0.15, 0.05, 3.0),
  txt("B", 3.35, 0), img(repo("Figure2", "Figure2B_sites_per_promoter.pdf"), 3.5, 0.05, 3.65),
  txt("C", 0, 3.05), img(repo("Figure2", "Figure2C_reference_gene_percentile.pdf"), 0.15, 3.1, 6.9)))

# the folders Figure4 and Figure5 of step 7 are Figures 3 and 4 of the article
copy_figure("Figure3", repo("Figure4", "Figure4_assembled.pdf"))
copy_figure("Figure4", repo("Figure5", "Figure5_assembled.pdf"))
copy_figure("FigureS1", repo("SuppFigure1", "SuppFigure1_motif_similarity.pdf"))
# FigureS2 is written by figureS2.R

compose("FigureS3", list(
  txt("A", 0, 0), img(part("S3A"), 0.15, 0.05, 3.35), txt("B", 3.6, 0), img(part("S3B"), 3.75, 0.05, 3.35),
  txt("C", 0, 2.65), img(part("S3C"), 0.15, 2.7, 3.35), txt("D", 3.6, 2.65), img(part("S3D"), 3.75, 2.7, 3.35),
  txt("E", 0, 5.35), img(part("S3_repeats"), 0.15, 5.45, 3.35), txt("F", 3.6, 5.35), img(part("S3_H3K27ac"), 3.75, 5.45, 3.35)))

compose("FigureS4", list(
  txt("A", 0, 0), img(part("S4A"), 0.4, 0.05, 6.4),
  txt("B", 0, 4.55), img(repo("SuppFigure_cPPRE_RGs", "SuppFigure_cPPRE_RGs_B_ORA_top5000_selected_terms.pdf"), 0.15, 4.7, 7.0)))

step3 <- file.path(out_snrna, "step3_cluster_tests")
compose("FigureS5", list(
  txt("A", 0, 0), img(part("S5A"), 0.15, 0.05, 7.0),
  txt("B", 0, 3.8), img(file.path(step3, "F_donor_depth.pdf"), 0.15, 3.9, 3.0),
  txt("C", 3.5, 3.8), img(file.path(step3, "F_random_gene_sets.pdf"), 3.65, 3.9, 3.45)))

states <- function(x) repo("SuppFigure_states_and_receptors", paste0("SuppFigure_states_and_receptors_", x, ".pdf"))
classes <- function(x) repo("SuppFigure_constitutive_vs_dynamic", paste0("SuppFigure_constitutive_vs_dynamic_", x, ".pdf"))
compose("FigureS6", list(
  txt("A", 0, 0), img(states("A_variance_between_states"), 0.12, 0.08, 7.05),
  txt("B", 0, 2.65), img(classes("A_gene_classes"), 0.12, 2.72, 4.0),
  txt("C", 4.15, 2.65), img(classes("B_receptor_positive_nuclei"), 4.27, 2.72, 2.9)))
copy_figure("FigureS7", states("B_receptor_positive_nuclei"))
