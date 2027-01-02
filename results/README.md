# Results

Everything here is written by the steps in `code/`: the R steps, and on MyDRE the Python steps of `code/08_snrnaseq/`. The folder is organised by what a file is:

| Folder | Content |
|---|---|
| `figures/` | One folder per figure; every panel is its own file, `Figure<N><letter>_<title>.pdf` and `.png` (for example `Figure1E_hits_vs_motif_width.pdf`); combined pictures are `Figure<N>_assembled`. |
| `tables/` | The supplementary tables of the manuscript, numbered as in the article: S1 motifs, S2 scan statistics, S3 score of all genes, S4 ChIP-Atlas experiments, S5 published PPREs, S6 cPPRE-RGs, S7 over-representation analysis and GSEA, S8 cardiomyocyte state genes. |
| `01_motif_alignment/` ... `08_snrnaseq/` | Everything else a step writes: tables, gene lists, extra plots and the numbers quoted in the text. |

A step reads the folders of the steps before it, so no file has to be moved by hand. Locations are set in `paths.R` (`figures_dir`, `tables_dir`, `out_hits`, `out_score`, ...); `save_panel()` there makes the file names.

## Figures

Names follow the figure slides (`PPRE_manuscript_images`). Supplementary figures without a number there carry the name of their topic.

| Folder in `figures/` | Panels | Made in |
|---|---|---|
| `Figure1/` | A motifs per receptor, B consensus of the manual and the unsupervised alignment, D Jaccard overlap of the motif hits, E hits against motif width, F hits by motif type, G width by motif type. C (scan schematic) is made in BioRender and not by code. | 01 (B), 03 (D), 07 (A, E, F, G) |
| `Figure2/` | B PPRE sites per promoter, C percentile of the reference genes, and the complete figure. A (from motif hits to genes with a PPRE) is made in BioRender and not by code. | 04 |
| `Figure4/` | A hepatocyte responders, B cardiomyocyte responders, C published PPRE genes, D random and shuffled motifs, E permutation test | 07 (E in the section "Figure 4E as a separate figure") |
| `Figure5/` | A module scores by cell type, B sequencing depth, C clusters against random gene sets, D gene-level slopes | 07, from the tables of `08_snrnaseq/` |
| `SuppFigure1/` | motif similarity (one picture) | 01 |
| `SuppFigure2/` | A logo stack of the unsupervised alignment, B of the manual alignment | 01 |
| `SuppFigure3/` | A hits by database, B width by database, C hits by experimental source, D width by source, E Q-Q plot of the number of hits | 03 |
| `SuppFigure_cPPRE_RGs/` | A sites against promoter length, B over-representation analysis of the top 5,000 genes, C hits in repeats per motif | 04 |
| `SuppFigure_flank/` | A the 5' flank in the motif models, B sites with the flank in ChIP-seq peaks, C score with only these sites, D published PPREs with their flank, and the complete figure | 05 |
| `SuppFigure_states_and_receptors/` | A variance between cardiomyocyte states, B receptor-positive nuclei | 07 |
| `SuppFigure_constitutive_vs_dynamic/` | A classes of the high-PPRE genes, B expression in receptor-positive nuclei | 07 |

The figures of the Python steps (atlas, cluster tests, gene-level tests, receptor gating) are in `08_snrnaseq/`.

## Step folders

Everything that is not a figure panel or a supplementary table; draft figures stay in the step folder.

### `01_motif_alignment/` (notebook `01_motif_alignment.Rmd`)

| File | Content |
|---|---|
| `manual_alignment_human33.csv` | Offset of every motif in the manual alignment (the PPAR half-site on the same positions) |
| `manual_alignment_validation_vs_hand_curated.csv` | The manual alignment against the hand-curated alignment |
| `motif_pairwise_similarity_human33.csv`, `motif_redundancy_summary_human33.txt` | Similarity between the 33 motifs and the summary of how redundant they are |
| `cisbp19_best_match_to_jaspar_hocomoco.csv` | Best JASPAR/HOCOMOCO match of every CIS-BP motif |
| `consensus_manual_vs_unsupervised_human33_full_tails.pdf` | Version of Figure 1B with the full tails of the logos |
| `PPRE_architecture_validation_human33_preoriented.pdf` | Check of the PPRE architecture (half-sites and spacer) on the oriented motifs |
| `meme_export/` | The aligned motifs as MEME files, the input of FIMO in step 2 |

### `03_motif_hits/` (notebook `03_motif_hits.Rmd`)

| File | Content |
|---|---|
| `motif_hit_summary_33.csv`, `motif_results_33.xlsx` | Per motif: number of hits, hits in promoters, protein-coding genes with a hit in the promoter and mean distance to the TSS (the numbers of Figure 1E-G) |
| `motif_overlap_percent_33.csv`, `motif_jaccard_percent_33.csv` | Overlap and Jaccard similarity of the hits of every pair of motifs (Figure 1D) |
| `H3K27ac_overlap_*_33.csv`, `H3K27ac_region_widths_33.csv`, `H3K27ac_overlap_*.pdf/png` | Overlap of the hits with the H3K27ac regions of the heart, with the null model |
| `hits_in_repeats_vs_expected_33.csv`, `hits_in_repeats_gc_matched_33.csv` | Hits in repeats against what is expected from the repeat content, and against GC-matched regions |
| `statistics/` | Tests and plots behind Supplementary Figure 3: normality, boxplots with Dunn post-hoc tests per database and per source, the Q-Q plot, the repeat plots |

### `04_ppre_score/` (notebook `04_ppre_score_and_gene_lists.Rmd`)

| File | Content |
|---|---|
| `PPRE_gene_scores_sitecount.csv` | The score table: 19,576 genes with the number of sites, the percentile score and its bootstrap interval |
| `PPRE_sitecount_ranked.bed` | The ranked cPPRE-RGs list (16,547 genes), the input of `code/08_snrnaseq/` |
| `PPRE_sitesperkb_ranked.bed` | The same list ranked by sites per kb, for comparison |
| `PPRE_score_sitecount_CM_expressed_protein_coding.csv`, `PPRE_genes_protein_coding_33.csv`, `Motifs_GTEX_cm_expressed_33.csv` | The score restricted to protein-coding genes and to the genes expressed in the GTEx cardiomyocytes |
| `ORA_GOBP_*.csv`, `ORA_dotplot_*.pdf` | Over-representation analysis (GO biological process) of the top genes, for four choices of gene set and universe |
| `ORA_GOBP_list_size_*.csv`, `GSEA_GOBP_CM_expressed.csv` | ORA for shorter gene lists and GSEA of the full ranked list |
| `venn_diagram_33.pdf`, `PPRE_sites_per_promoter_histogram.pdf`, `PPRE_score_reference_genes.pdf`, `sites_vs_promoter_length.pdf`, `PPRE_sites_vs_promoter_length_all_genes.pdf` | Draft versions of the panels of Figure 2 and its supplement (the panels are in `figures/`) |
| `promoter_windows_by_gene.rds` | The promoter windows (-3 kb/+1 kb), the input of steps 5 and 6. R objects (`*.rds`) are not stored in the repository; step 4 makes this file again |

### `05_score_evaluation/` (notebook `05_score_evaluation.Rmd`)

| File | Content |
|---|---|
| `evaluation_hepatocytes.csv`, `evaluation_published_genes.csv`, `evaluation_chip_binding.csv`, `evaluation_ceiling.csv` | AUROC of the score against the genes that respond to PPAR activation in hepatocytes, the published PPRE genes and ChIP-seq binding, and the ceiling that a perfect motif score could reach |
| `evaluation_cardiomyocytes.csv` | AUROC of the score and of ChIP-seq binding for the genes that respond to the PPARδ agonist GW0742 in iPSC-derived cardiomyocytes (GSE160987) (Figure 4B) |
| `chip_atlas_experiments_used.csv` | The ChIP-Atlas experiments of the evaluation |
| `score_permutation_*.csv`, `score_permutation_test.pdf/png` | Permutation test of the score: AUROC 0.533 and 0.539, p = 0.079 and 0.0495 (Figure 4E) |
| `evaluation_ceiling_auroc.pdf` | Draft plot of the ceiling |
| `published_PPRE_species_check.csv` | Published PPRE sequences searched in the human and the mouse gene. GPD1 and C1QTNF3 are mouse sequences and the ACOX1 sequence is in neither gene, so these three are not in Table S5. The AP2A2 probe is also mouse, but its luciferase test used the human promoter |
| `flank_in_motifs.csv`, `flank_chip_sites.csv`, `flank_score_auroc.csv`, `flank_published_sites.csv` | Test of the four bases 5' of the PPAR half-site: share of the consensus base per motif, odds ratios for ChIP-seq peaks, AUROC of a score with only the sites that have the flank, and the published PPREs with their flank |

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

### `08_snrnaseq/` (Python steps in `code/08_snrnaseq/`, run on MyDRE)

One folder per Python step, written on MyDRE and brought back with git (see `code/08_snrnaseq/README.md`).

| Folder | Content |
|---|---|
| `step2_atlas_figures/` | module scores per cell type (`atlas_module_scores.csv.gz`, `cardiomyocyte_scores.csv`, `module_score_median_per_celltype.csv`), cell-type shares, depth figure, `numbers_step2.md` |
| `step3_cluster_tests/` | cluster effects, mixed model, paired test over donors (`paired_cluster_tests.csv`), score per donor and cluster (`donor_cluster_scores.csv`), per-gene test, random gene sets, re-clustering, `numbers_step3.md` |
| `step4_gene_level_tests/` | `gene_level_slopes.csv` (slopes against the 500 control scores), `numbers_step4.md` |
| `step5_celltype_checks/` | the three adipocyte checks, `numbers_step5.md` |
| `step6_receptor_gating_and_variability/` | gating tables, constitutive and state-variable genes (`step6_*.csv`), `numbers_step6.md` |
| `step7_separate_panels/` | every panel of the atlas figure as its own file (`A_control_genes` ... `G_score_without_depth`) and `atlas_figure_assembled` |
| `step8_receptor_positive_genes/` | `step8_positive_vs_negative.csv`, `step8_continuum.csv`, `F_receptor_genes`, `numbers_step8.md` |
| `step9_receptor_umaps/` | `F_receptor_umaps`: PPAR and RXR expression on the UMAP of all nuclei (Supplementary Figure 8A of the article) |

Figures 4 and 5 and the supplementary figures on the cardiomyocyte states are drawn from these tables by `code/07_figures_and_numbers.Rmd`.
The two largest tables of the repository are `step2_atlas_figures/atlas_module_scores.csv.gz` and `cardiomyocyte_scores.csv` (about 38 MB together).

## Not in this folder

- `data/controls/`: the counts of the random and shuffled motifs (counted in the UCSC promoter windows of the score by `code/promoter_window_scans/` and `code/random_motif_null/`), the input of Figures 4D and 5D. Figure 4E uses the corrected table `data/tables/site_counts_real_and_shuffled_motifs.csv.gz` (see `docs/note_shuffled_counts_alignment.md`).
- Figure 1C (scan schematic) and Figure 2A are drawn in BioRender; the protein structure slides are drawn by hand in the figure slides. The two drawings are in `data/figure_parts/`.

## Open points

- The numbering of the supplementary figures is provisional: SuppFigure1 = motif similarity, SuppFigure2 = logo alignment, SuppFigure3 = motif statistics. The other supplementary figures carry the name of their topic until the numbers are final; to rename one, change the string in its `save_panel()` call and run the notebook again.

## Article figures and tables

`figures/article/` holds Figure1-4 and FigureS1-S8 as numbered in the article (`code/09_figures/`). `tables/` holds Tables S1-S8 (`code/10_supplementary_tables.R` and step 4).
