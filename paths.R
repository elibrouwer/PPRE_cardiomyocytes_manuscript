# paths.R
# Every file location used by the notebooks is set here, so the notebooks themselves do not contain
# any personal paths. Sourced at the top of each notebook: source(here::here("paths.R"))
#
# Small input files (motif files, motif tables) are part of this repository (data/).
# Large inputs (FIMO output, GTEx lists, H3K27ac tables) are not on GitHub; download them from Zenodo
# (see README.md) into data_external/. If you keep them somewhere else, set the path below or set the
# environment variable of the same name before running a notebook, for example
# Sys.setenv(PPRE_FIMO_DIR = "D:/PPRE/FIMO_results_human42_unmasked")

library(here)
options(timeout = 3600)   # large downloads (ChIP-Atlas, 390 MB) need more than the 60 s default of R
get_path <- function(variable, default) Sys.getenv(variable, unset = default)

# ---- inputs in the repository
motif_dir       <- here("data", "motifs")
motif_inventory <- file.path(motif_dir, "motif_inventory_human_only.csv")
motif_table     <- here("data", "tables", "motif_summary_42.csv")

# ---- large inputs (data_external/ or your own location)
external_dir    <- get_path("PPRE_EXTERNAL_DIR", here("data_external"))
fimo_dir        <- get_path("PPRE_FIMO_DIR", file.path(external_dir, "FIMO_results_human42_unmasked"))   # one folder per batch, each with fimo.tsv
hit_ranges_dir  <- get_path("PPRE_HIT_RANGES_DIR", file.path(external_dir, "hit_ranges_rds"))             # written by 03_motif_hits.Rmd
promoter_hits_dir <- get_path("PPRE_PROMOTER_HITS_DIR", file.path(external_dir, "promoter_hits_rds"))     # hits in gene promoters per motif, written by 03_motif_hits.Rmd
bed_dir         <- get_path("PPRE_BED_DIR", file.path(external_dir, "bed"))                             # BED files of all hits and merged regions (Zenodo), written by 03_motif_hits.Rmd
gtex_dir        <- get_path("PPRE_GTEX_DIR", file.path(external_dir, "GTEX_single_nuclear_data"))
h3k27ac_dir     <- get_path("PPRE_H3K27AC_DIR", file.path(external_dir, "H3K27ac"))                        # HCM and PLN tables + hg19ToHg38.over.chain
rmsk_file       <- get_path("PPRE_RMSK", file.path(external_dir, "rmsk_hg38.bed"))                         # UCSC RepeatMasker hg38 (first three columns); downloaded by 03_motif_hits.Rmd if missing

evaluation_dir  <- get_path("PPRE_EVALUATION_DIR", file.path(external_dir, "evaluation"))                  # downloads for `05_score_evaluation.Rmd` and `06_motif_controls.Rmd` (GEO, ChIP-Atlas), downloaded by the notebooks if missing
controls_dir    <- get_path("PPRE_CONTROLS_DIR", file.path(external_dir, "controls"))                      # promoter sequences and control motifs for `06_motif_controls.Rmd`
window_scan_dir <- get_path("PPRE_WINDOW_SCAN_DIR", file.path(external_dir, "promoter_window_scans"))      # promoter windows (BED, FASTA) and FIMO scans of the shuffled and random motifs, see `code/promoter_window_scans/`
literature_table <- here("data", "tables", "literature_PPRE_human_prioritised.csv")                          # published PPRE sites (Supplementary Table)

# ---- outputs
# results/ is organised by what a file is:
#   results/figures/<Figure>/   every panel of a figure as its own file (Figure1B_<title>.pdf and .png) and, where the panels were
#                               combined, Figure<N>_assembled
#   results/tables/             the supplementary tables of the manuscript
#   results/<step>/             everything else a step writes (tables, lists, extra plots); one folder per notebook
# results/README.md lists every file.
results_dir     <- get_path("PPRE_RESULTS_DIR", here("results"))
figures_dir     <- file.path(results_dir, "figures")
tables_dir      <- file.path(results_dir, "tables")
out_alignment   <- file.path(results_dir, "01_motif_alignment")
out_hits        <- file.path(results_dir, "03_motif_hits")
out_score       <- file.path(results_dir, "04_ppre_score")
out_evaluation  <- file.path(results_dir, "05_score_evaluation")
out_controls    <- file.path(results_dir, "06_motif_controls")
out_step7       <- file.path(results_dir, "07_figures_and_numbers")
out_snrna       <- file.path(results_dir, "08_snrnaseq")        # written by the Python steps in code/08_snrnaseq/ (one folder per step)
for (d in c(figures_dir, tables_dir, out_alignment, out_hits, out_score, out_evaluation, out_controls, out_step7,
            promoter_hits_dir, evaluation_dir, controls_dir, window_scan_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# File name of a panel: results/figures/<figure>/<figure><letter>_<title> (without extension). A panel is called <figure><letter>_<title>,
# for example Figure1E_hits_vs_motif_width. A figure that is saved as one picture has no letter: Figure4_assembled.
# The figure names ("Figure1", "SuppFigure3", ...) are written in the save_panel() calls of the notebooks; the list is in results/README.md.
panel_file <- function(figure, letter, title) {
  folder <- file.path(figures_dir, figure)
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  # Figure1B_<title>; for a figure without number (SuppFigure_cPPRE_RGs) the letter is set off: SuppFigure_cPPRE_RGs_B_<title>
  name <- if (letter == "") paste0(figure, "_", title) else if (grepl("[0-9]$", figure)) paste0(figure, letter, "_", title) else paste0(figure, "_", letter, "_", title)
  file.path(folder, name)
}

# Saves a ggplot as pdf and png, for example save_panel(p, "Figure1", "E", "hits_vs_motif_width", 2.0, 1.85)
save_panel <- function(plot, figure, letter, title, width, height, units = "in", dpi = 300) {
  file <- panel_file(figure, letter, title)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(file, ".pdf"), plot, device = pdf_device, width = width, height = height, units = units)
  ggplot2::ggsave(paste0(file, ".png"), plot, device = "png", width = width, height = height, units = units, dpi = dpi)
  invisible(file)
}

# The same for a plot that is drawn with base graphics or grid: draw is a function without arguments that draws the plot
save_base_panel <- function(draw, figure, letter, title, width, height, dpi = 300) {
  file <- panel_file(figure, letter, title)
  pdf(paste0(file, ".pdf"), width = width, height = height); draw(); invisible(dev.off())
  png(paste0(file, ".png"), width = width, height = height, units = "in", res = dpi, type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))   # the Windows png device needs about 15 minutes for a logo stack
  draw(); invisible(dev.off())
  invisible(file)
}

# ---- settings shared by the notebooks
fimo_thresh      <- 1e-4     # threshold of the FIMO scan (all hits are kept)
score_thresh     <- 1e-4     # hits used for the PPRE score (the same threshold as the FIMO scan: all hits are used)
promoter_up      <- 3000     # promoter window around every TSS: 3 kb upstream ...
promoter_down    <- 1000     # ... and 1 kb downstream
merge_distance   <- 10       # hits within 10 bp of each other are counted as one site

# ---- H3K27ac overlap and random-window null model (`03_motif_hits.Rmd`)
h3k27ac_hcm_file   <- file.path(h3k27ac_dir, "HCM_differentially_regions.xlsx")     # supplementary table of the HCM publication (sheet "Supplementary Table 2A")
h3k27ac_pln_file   <- file.path(h3k27ac_dir, "PLN_differentially_regions.xlsx")     # supplementary table of the PLN publication (ACM/DCM)
h3k27ac_chain_file <- file.path(h3k27ac_dir, "hg19ToHg38.over.chain")               # UCSC liftOver chain, hg19 to hg38
null_draws         <- 200    # matched random windows per real region
null_pool_size     <- 250000 # random windows to draw the matched windows from
null_seed          <- 20261110
null_max_n_fraction <- 0.05  # random windows with more than 5% N are dropped

# ---- sequence names
# FIMO scans the Ensembl primary assembly (194 sequences: 1-22, X, Y, MT and 169 unlocalized / unplaced scaffolds, named
# like GL000195.1). The UCSC annotation and BSgenome call them chr1, chrM and chrUn_GL000195v1 / chr1_KI270706v1_random.
# ensembl_to_ucsc() renames all 194 sequences, so that no sequence is dropped. ucsc_names = seqnames(BSgenome.Hsapiens.UCSC.hg38)
ensembl_to_ucsc <- function(x, ucsc_names){
  out <- ifelse(x == "MT", "chrM", ifelse(grepl("^([0-9]+|X|Y)$", x), paste0("chr", x), NA_character_))
  scaffold_acc <- sub("v([0-9]+)$", ".\\1", sub("_(random|alt|fix)$", "", sub("^chr[^_]+_", "", ucsc_names)))   # chrUn_GL000195v1 -> GL000195.1
  lookup <- setNames(ucsc_names, scaffold_acc)
  out[is.na(out)] <- unname(lookup[x[is.na(out)]])
  out
}
