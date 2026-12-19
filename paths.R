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
hit_ranges_dir  <- get_path("PPRE_HIT_RANGES_DIR", file.path(external_dir, "hit_ranges_rds"))             # written by 03_motif_hits.Rmd
gtex_dir        <- get_path("PPRE_GTEX_DIR", file.path(external_dir, "GTEX_single_nuclear_data"))
h3k27ac_dir     <- get_path("PPRE_H3K27AC_DIR", file.path(external_dir, "H3K27ac"))                        # HCM and PLN tables + hg19ToHg38.over.chain
rmsk_file       <- get_path("PPRE_RMSK", file.path(external_dir, "rmsk_hg38.bed"))                         # UCSC RepeatMasker hg38 (first three columns); downloaded by 03_motif_hits.Rmd if missing

evaluation_dir  <- get_path("PPRE_EVALUATION_DIR", file.path(external_dir, "evaluation"))                  # downloads for `05_score_evaluation.Rmd` and `06_motif_controls.Rmd` (GEO, ChIP-Atlas), downloaded by the notebooks if missing
controls_dir    <- get_path("PPRE_CONTROLS_DIR", file.path(external_dir, "controls"))                      # promoter sequences and control motifs for `06_motif_controls.Rmd`
literature_table <- here("data", "tables", "literature_PPRE_human_prioritised.csv")                          # published PPRE sites (Supplementary Table)

# ---- outputs
results_dir     <- get_path("PPRE_RESULTS_DIR", here("results"))
chipseeker_dir  <- get_path("PPRE_CHIPSEEKER_DIR", file.path(results_dir, "ChIPseeker_output"))   # promoter annotation per motif, written by `03_motif_hits.Rmd`
for (d in c(results_dir, chipseeker_dir, evaluation_dir, controls_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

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
