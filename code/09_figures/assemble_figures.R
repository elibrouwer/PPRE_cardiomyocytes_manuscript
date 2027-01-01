# Puts the panels together into Figures 1-4 and Supplementary Figures 1-8 as they are in the article (results/figures/article/).
# Run steps 1-8 first, then the other scripts in this folder:
#   figure1B.R, figure1DEFG.R, supp_figures3_4.R, figureS2.R, figureS6A.R
# Needs LaTeX (tinytex) and the R package pdftools.
source(here::here("paths.R"))
article_dir <- file.path(figures_dir, "article")
parts_dir <- file.path(article_dir, "panels")
work_dir <- file.path(tempdir(), "assemble")
dir.create(work_dir, showWarnings = FALSE)

repo <- function(...) file.path(figures_dir, ...)
part <- function(name) file.path(parts_dir, paste0(name, ".pdf"))

# one picture, placed x inches from the left and y inches from the top, w inches wide
# trim: what is cut off at the left, bottom, right and top (points, for pdf files)
img <- function(file, x, y, w, trim = c(0, 0, 0, 0)) {
  stopifnot(file.exists(file))
  if (grepl("png$", file)) {
    size <- dim(png::readPNG(file))[2:1]                       # width, height
  } else {
    page <- pdftools::pdf_pagesize(file)[1, ]
    size <- c(page$width - trim[1] - trim[3], page$height - trim[2] - trim[4])
  }
  list(file = file, x = x, y = y, w = w, h = w * size[2] / size[1], trim = trim)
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
      cut <- if (any(i$trim > 0)) paste0(",trim=", paste(i$trim, collapse = " "), ",clip") else ""
      content <- sprintf("\\includegraphics[width=%.3fin%s]{%s}", i$w, cut, copy)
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

# Figure 1 (C is drawn in BioRender, 7 inches wide)
centred <- function(label) sprintf("\\makebox[7.2in][c]{%s}", label)      # title in the middle of the page
compose("Figure1", list(
  txt(centred("Characterisation of publicly available PPRE motifs"), 0, 0.03, 10),
  txt("A", 0.02, 0.28), img(repo("Figure1", "Figure1A_motifs_per_receptor.pdf"), 0.125, 0.44, 3.0),
  txt("B", 3.3, 0.28), img(part("Figure1B"), 3.45, 0.44, 3.7),
  txt("C", 0.02, 2.97), txt(centred("Genome-wide prediction of PPRE binding sites"), 0, 2.97, 10),
  img(here::here("data", "figure_parts", "Figure1C_scheme.png"), 0.1, 3.14, 7.0),
  img(part("Figure1DEFG"), 0, 4.3, 7.2)))

# Figure 2 is put together in step 4
copy_figure("Figure2", repo("Figure2", "Figure2_assembled.pdf"))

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

# the 5' flank figure is put together in step 5
copy_figure("FigureS5", repo("SuppFigure_flank", "SuppFigure_flank_assembled.pdf"))

step3 <- file.path(out_snrna, "step3_cluster_tests")
compose("FigureS6", list(
  txt("A", 0, 0), img(part("S6A"), 0.15, 0.05, 7.0),
  txt("B", 0, 3.8), img(file.path(step3, "F_donor_depth.pdf"), 0.15, 3.9, 3.0),
  txt("C", 3.5, 3.8), img(file.path(step3, "F_random_gene_sets.pdf"), 3.65, 3.9, 3.45)))

states <- function(x) repo("SuppFigure_states_and_receptors", paste0("SuppFigure_states_and_receptors_", x, ".pdf"))
classes <- function(x) repo("SuppFigure_constitutive_vs_dynamic", paste0("SuppFigure_constitutive_vs_dynamic_", x, ".pdf"))
compose("FigureS7", list(
  txt("A", 0, 0), img(states("A_variance_between_states"), 0.12, 0.08, 7.05),
  txt("B", 0, 2.65), img(classes("A_gene_classes"), 0.12, 2.72, 4.0),
  txt("C", 4.15, 2.65), img(classes("B_receptor_positive_nuclei"), 4.27, 2.72, 2.9)))

# A: the UMAPs of step 8 (step9_receptor_umaps.py) without their own title, which is set again in the font of the figure
compose("FigureS8", list(
  txt("A", 0, 0), txt("PPAR::RXR heterogeneity on RNA level in human heart nuclei", 0.26, 0.03, 9),
  img(file.path(out_snrna, "step9_receptor_umaps", "F_receptor_umaps.pdf"), 0.1, 0.24, 7.0, trim = c(9, 8, 12, 47)),
  txt("B", 0, 4.96), img(states("B_receptor_positive_nuclei"), 0.2, 4.96, 6.95)))
