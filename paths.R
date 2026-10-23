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
get_path <- function(variable, default) Sys.getenv(variable, unset = default)

# ---- inputs in the repository
motif_dir       <- here("data", "motifs")
motif_inventory <- file.path(motif_dir, "motif_inventory_human_only.csv")
motif_table     <- here("data", "tables", "motif_summary_42.csv")

# ---- large inputs (data_external/ or your own location)
external_dir    <- get_path("PPRE_EXTERNAL_DIR", here("data_external"))
fimo_dir        <- get_path("PPRE_FIMO_DIR", file.path(external_dir, "FIMO_results_human42_unmasked"))   # one folder per batch, each with fimo.tsv
hit_ranges_dir  <- get_path("PPRE_HIT_RANGES_DIR", file.path(external_dir, "hit_ranges_rds"))             # written by 03_chipseeker_fimo_analysis_human42.Rmd
gtex_dir        <- get_path("PPRE_GTEX_DIR", file.path(external_dir, "GTEX_single_nuclear_data"))
h3k27ac_dir     <- get_path("PPRE_H3K27AC_DIR", file.path(external_dir, "H3K27ac"))                        # HCM and PLN tables + hg19ToHg38.over.chain
rmsk_file       <- get_path("PPRE_RMSK", file.path(external_dir, "rmsk_hg38.bed"))                         # UCSC RepeatMasker hg38 (first three columns); downloaded by 06_motif_statistics_and_repeats_human42.Rmd if missing

evaluation_dir  <- get_path("PPRE_EVALUATION_DIR", file.path(external_dir, "evaluation"))                  # downloads for notebooks 07 and 08 (GEO, ChIP-Atlas), downloaded by the notebooks if missing
controls_dir    <- get_path("PPRE_CONTROLS_DIR", file.path(external_dir, "controls"))                      # promoter sequences and control motifs for notebooks 08-10
literature_table <- here("data", "tables", "literature_PPRE_human_prioritised.csv")                          # published PPRE sites (Supplementary Table)

# ---- outputs
results_dir     <- get_path("PPRE_RESULTS_DIR", here("results"))
chipseeker_dir  <- get_path("PPRE_CHIPSEEKER_DIR", file.path(results_dir, "ChIPseeker_output"))   # promoter annotation per motif, written by notebook 03
for (d in c(results_dir, chipseeker_dir, evaluation_dir, controls_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- settings shared by the notebooks
fimo_thresh      <- 1e-4     # threshold of the FIMO scan (all hits are kept)
score_thresh     <- 1e-5     # hits used for the PPRE score
promoter_up      <- 3000     # promoter window around every TSS: 3 kb upstream ...
promoter_down    <- 1000     # ... and 1 kb downstream
merge_distance   <- 10       # hits within 10 bp of each other are counted as one site
