# Results

Everything in this folder is written by the R steps in `code/` (the Python tables of step 8 are in `snRNAseq/results/`).
The folder is organised by what a file is, not by when it was made:

| Folder | Content |
|---|---|
| `figures/` | One folder per figure. Every panel of a composed figure is saved as its own file, `Figure<N><letter>_<title>.pdf` and `.png` (for example `Figure1E_hits_vs_motif_width.pdf`). Where the panels were combined into one picture this is `Figure<N>_assembled`. |
| `tables/` | The supplementary tables of the manuscript (Tables S3 and S4). |
| `01_motif_alignment/` ... `07_figures_and_numbers/` | Everything else a step writes, in a folder with the number and name of that step: tables, gene lists, extra plots, and the numbers quoted in the text. |

The steps are run in the order of their number (see the main `README.md`); a step reads the folders of the steps before it, so no file has to be moved by hand.
The locations are set in `paths.R` (`figures_dir`, `tables_dir`, `out_hits`, `out_score`, ...). `save_panel()` in `paths.R` makes the file names.

## Figures

The figure names are those of the figure slides (`PPRE_manuscript_images`). Supplementary figures without a number there have the name of their topic;
rename them in the `save_panel()` call of the notebook when the number is known.

| Folder in `figures/` | Panels | Made in |
|---|---|---|
| `Figure1/` | A motifs per receptor, B consensus of the manual and the unsupervised alignment, D Jaccard overlap of the motif hits, E hits against motif width, F hits by motif type, G width by motif type. C (scan schematic) is drawn by hand and not made by code. | 01 (B), 03 (D), 07 (A, E, F, G) |
| `Figure2/` | A overlap of the promoter-PPRE genes with the GTEx cardiomyocyte genes, B PPRE sites per promoter, C percentile of the reference genes | 04 |
| `Figure4/` | A hepatocyte responders, B published PPRE genes, C random and shuffled motifs, D permutation test | 07 (D in the section "Figure 4D as a separate figure") |
| `Figure5/` | A module scores by cell type, B sequencing depth, C clusters against random gene sets, D gene-level slopes | 07, from the tables of `snRNAseq/` |
| `SuppFigure1/` | motif similarity (one picture) | 01 |
| `SuppFigure2/` | A logo stack of the unsupervised alignment, B of the manual alignment | 01 |
| `SuppFigure3/` | A hits by database, B width by database, C hits by experimental source, D width by source, E Q-Q plot of the number of hits | 03 |
| `SuppFigure_cPPRE_RGs/` | A sites against promoter length, B over-representation analysis of the top 5,000 genes, C hits in repeats per motif | 04 |
| `SuppFigure_states_and_receptors/` | A variance between cardiomyocyte states, B receptor-positive nuclei | 07 |
| `SuppFigure_constitutive_vs_dynamic/` | A classes of the high-PPRE genes, B expression in receptor-positive nuclei | 07 |

Not made by the code: Figure 1C and the protein structure slides. The figures of the Python steps (cardiomyocyte atlas, cluster tests, gene-level tests, receptor gating) are in `snRNAseq/results/`.


## Step folders

Everything that is not a figure panel or a supplementary table. The figures of a step that are only drafts (not in the manuscript) stay in the step folder.

### `01_motif_alignment/` (notebook `01_motif_alignment.Rmd`)

| File | Content |
|---|---|
| `manual_alignment_human42.csv` | Offset of every motif in the manual alignment (the PPAR half-site on the same positions) |
| `manual_alignment_validation_vs_hand_curated.csv` | The manual alignment against the hand-curated alignment |
| `motif_pairwise_similarity_human42.csv`, `motif_redundancy_summary_human42.txt` | Similarity between the 42 motifs and the summary of how redundant they are |
| `cisbp25_best_match_to_jaspar_hocomoco.csv` | Best JASPAR/HOCOMOCO match of every CIS-BP motif |
| `consensus_manual_vs_unsupervised_human42_full_tails.pdf` | Version of Figure 1B with the full tails of the logos |
| `PPRE_architecture_validation_human42_preoriented.pdf` | Check of the PPRE architecture (half-sites and spacer) on the oriented motifs |
| `meme_export/` | The aligned motifs as MEME files, the input of FIMO in step 2 |

### `03_motif_hits/` (notebook `03_motif_hits.Rmd`)

| File | Content |
|---|---|
| `motif_summary_chipseeker_42.csv`, `motif_results_42.xlsx` | Number of hits and regions per motif (the numbers of Figure 1E-G) |
| `motif_overlap_percent_42.csv`, `motif_jaccard_percent_42.csv` | Overlap and Jaccard similarity of the hits of every pair of motifs (Figure 1D) |
| `H3K27ac_overlap_*_42.csv`, `H3K27ac_region_widths_42.csv`, `H3K27ac_overlap_*.pdf/png` | Overlap of the hits with the H3K27ac regions of the heart, with the null model |
| `hits_in_repeats_vs_expected_42.csv`, `hits_in_repeats_gc_matched_42.csv` | Hits in repeats against what is expected from the repeat content, and against GC-matched regions |
| `statistics/` | Tests and plots behind Supplementary Figure 3: normality, boxplots with Dunn post-hoc tests per database and per source, the Q-Q plot, the repeat plots |
| `ChIPseeker_output/` | Annotation of the hits of every motif to genes and regions (ChIPseeker); only created when the step is run, not stored in the repository |

### `04_ppre_score/` (notebook `04_ppre_score_and_gene_lists.Rmd`)

| File | Content |
|---|---|
| `PPRE_gene_scores_sitecount.csv` | The score table: 19,576 genes with the number of sites, the percentile score and its bootstrap interval |
| `PPRE_sitecount_ranked.bed` | The ranked cPPRE-RGs list (14,759 genes), the input of `snRNAseq/` |
| `PPRE_sitesperkb_ranked.bed` | The same list ranked by sites per kb, for comparison |
| `PPRE_score_sitecount_CM_expressed_protein_coding.csv`, `PPRE_genes_protein_coding_42.csv`, `Motifs_GTEX_cm_expressed_42.csv` | The score restricted to protein-coding genes and to the genes expressed in the GTEx cardiomyocytes |
| `ORA_GOBP_*.csv`, `ORA_dotplot_*.pdf` | Over-representation analysis (GO biological process) of the top genes, for four choices of gene set and universe |
| `venn_diagram_42.pdf`, `PPRE_sites_per_promoter_histogram.pdf`, `PPRE_score_reference_genes.pdf`, `sites_vs_promoter_length.pdf`, `PPRE_sites_vs_promoter_length_all_genes.pdf` | Draft versions of the panels of Figure 2 and its supplement (the panels are in `figures/`) |
| `promoter_windows_by_gene.rds` | The promoter windows (-3 kb/+1 kb), the input of steps 5 and 6. R objects (`*.rds`) are not stored in the repository; step 4 makes this file again |

### `05_score_evaluation/` (notebook `05_score_evaluation.Rmd`)

| File | Content |
|---|---|
| `evaluation_hepatocytes.csv`, `evaluation_published_genes.csv`, `evaluation_chip_binding.csv`, `evaluation_ceiling.csv` | AUROC of the score against the genes that respond to PPAR activation in hepatocytes, the published PPRE genes and ChIP-seq binding, and the ceiling that a perfect motif score could reach |
| `chip_atlas_experiments_used.csv` | The ChIP-Atlas experiments of the evaluation |
| `score_permutation_*.csv`, `score_permutation_test.pdf/png` | Permutation test of the score: 0.546/0.542, p = 0.0099 (Figure 4D) |
| `evaluation_ceiling_auroc.pdf` | Draft plot of the ceiling |

### `06_motif_controls/` (notebook `06_motif_controls.Rmd`)

| File | Content |
|---|---|
| `specificity_auc_per_motif.csv`, `specificity_auc_per_motif_and_chip_set.csv`, `specificity_summary.csv` | AUROC of every real, shuffled and random motif, and the summary |
| `specificity_auc_real_vs_controls.pdf` | Draft plot of the real motifs against the controls |

### `07_figures_and_numbers/` (notebook `07_figures_and_numbers.Rmd`)

| File | Content |
|---|---|
| `figure_numbers.txt`, `permutation_numbers.txt`, `state_genes_numbers.txt` | Every number that is quoted in the text and the legends, with the file it comes from |
| `overview_draft/` | The first overview figure (panels A-H and the two assembled files). Replaced by the figures in `figures/`; kept for reference |

## Not in this folder

- `snRNAseq/results/`: the Python steps (cardiomyocyte atlas, cluster tests, gene-level tests, receptor gating). Every step has its own folder there, see `snRNAseq/README.md`.
- `data/controls/`: the counts of the random and shuffled motifs, the input of Figure 4C.
- Figure 1C and the structure slides are drawn by hand in the figure slides.

## Open points

- The numbering of the supplementary figures is provisional: SuppFigure1 = motif similarity, SuppFigure2 = logo alignment, SuppFigure3 = motif statistics. The other supplementary figures carry the name of their topic until the numbers are final; to rename one, change the string in its `save_panel()` call and run the notebook again.
- Figure 4C uses the counts of the random and shuffled motifs in `data/controls/`, which are still counts from the earlier scan with Ensembl windows. They are to be replaced by counts from the same UCSC promoter windows as the score (`code/promoter_window_scans/`, `code/random_motif_null/`); Figure 4C and its numbers then have to be made again. Figure 4D already uses the corrected table `data/tables/site_counts_real_and_shuffled_motifs.csv.gz` (see `docs/note_shuffled_counts_alignment.md`).
- `Figure1C` (scan schematic) is not made by code.
