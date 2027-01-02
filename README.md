# PPRE_cardiomyocytes_manuscript

Code for the manuscript **"A comprehensive atlas of predicted human PPRE sites and a transparent gene score, with a descriptive
analysis in cardiomyocytes"** (Brouwer, van der Wilt, van der Wiel, et al.).

The project predicts where the PPAR:RXR heterodimer can bind in the human genome (PPREs) with 33 human motifs, ranks genes by the number of PPRE sites in
their promoter (the PPRE score), tests that score, and looks at the genes with a high score in cardiomyocytes of healthy and diseased hearts
(single-nucleus RNA-seq).

The PPRE score is the number of PPRE sites in the promoter (FIMO p < 1e-4, from 3 kb upstream to 1 kb downstream of the TSS, hits within 10 bp count as one site),
as a percentile among genes of a similar promoter length (100 groups) and GC content (3 groups).

## Folders

| Folder / file | Content |
|---|---|
| `code/` | The eight numbered steps (R Markdown, one shell script, and `08_snrnaseq/` with the Python steps for MyDRE), and the scripts of the shuffled-motif and random-motif controls (`promoter_window_scans/`, `random_motif_null/`); each of these folders has its own README |
| `data/` | Input data that is part of the repository: the 33 motifs (`motifs/`), motif and literature tables (`tables/`), the site counts of the shuffled and random control motifs (`controls/`) and the Reactome gene sets of Figure 3D (`Reactome_99_gene_sets.gmt`, Reactome version 99) |
| `results/` | Everything the steps write: `figures/` (every panel as its own file), `tables/` (supplementary tables) and one folder per step (`03_motif_hits/` ... `08_snrnaseq/`); `results/README.md` lists every file. Gene scores: `results/04_ppre_score/PPRE_gene_scores_sitecount.csv`; ranked gene list: `results/04_ppre_score/PPRE_sitecount_ranked.bed` |
| `docs/` | Rules set before the evaluation of the score (pre-registration) and notes |
| `environment/` | R and Python package versions |
| `paths.R` | All file locations and settings, sourced by every R step |

## Order to run

Every R step starts with `source(here("paths.R"))`, so no path has to be changed inside a step. Run the steps in this order. Knit the files in RStudio or run `rmarkdown::render("code/03_motif_hits.Rmd")`.

| Step | File | What it does | Figures / tables |
|---|---|---|---|
| 1 | `code/01_motif_alignment.Rmd` | alignment of the 33 motifs, consensus logos | Figure 1B, Supplementary Figure 1 (motif similarity) and Supplementary Figure 2 (aligned motif logos) |
| 2 | `code/02_fimo_scan.sh` | `bash code/02_fimo_scan.sh`: FIMO scan of the motifs over the human genome (MEME Suite 5.5.7; Linux or WSL) | |
| 3 | `code/03_motif_hits.Rmd` | hits in the gene promoters (3 kb upstream to 1 kb downstream of the TSS), overlap between motifs, overlap with H3K27ac regions, motif statistics, hits in repeats | Figure 1D and Supplementary Figure 3 (motif characteristics); the tables of the Kruskal-Wallis tests |
| 4 | `code/04_ppre_score_and_gene_lists.Rmd` | PPRE sites per promoter and the PPRE score, overlap with GTEx cardiomyocyte genes, the cPPRE-RGs list, over-representation analysis, Tables S3 and S6 | Figure 2 and the supplementary figure on the cPPRE-RGs (`SuppFigure_cPPRE_RGs`), Tables S3 and S6 |
| 5 | `code/05_score_evaluation.Rmd` | evaluation of the score: published PPRE genes, hepatocyte response to a PPARα agonist and cardiomyocyte response to a PPARδ agonist (GEO), ChIP-seq binding (ChIP-Atlas), ceiling analysis, permutation test with 100 shuffled copies of the motifs, test of the 5' flank of the PPRE | tables, the permutation test of Figure 4 and the supplementary figure of the 5' flank |
| 6 | `code/06_motif_controls.Rmd` and `code/06_scan_controls.sh` | control motifs (5 column-permuted copies and the reversed copy), FIMO scan of the controls (Linux or WSL), specificity test | specificity figure (`results/06_motif_controls/specificity_auc_real_vs_controls.pdf`) |
| 7 | `code/07_figures_and_numbers.Rmd` | Figure 1 (A, E, F, G), Figures 4 and 5, the supplementary figures on the cardiomyocyte states; the numbers quoted in the Results | the panels in `results/figures/` and the numbers in `results/07_figures_and_numbers/` |
| 8 | `code/08_snrnaseq/run_snrna_analysis.ipynb` | snRNA-seq analysis of the top-scoring genes in the heart atlas (9 python files, run on MyDRE) | tables and figures in `results/08_snrnaseq/` (one folder per step) |
| 9 | `code/09_figures/` | run `figure1B.R`, `figure1DEFG.R`, `supp_figures3_4.R`, `figureS2.R`, `figureS6A.R` and then `assemble_figures.R` (LaTeX through `tinytex`, R package `pdftools`) | the figures as numbered in the article, in `results/figures/article/` |
| 10 | `code/10_supplementary_tables.R` | the supplementary tables that step 4 does not write | `results/tables/` (Tables S1, S2, S4, S5, S7, S8) |
| gene sets | `code/get_reactome_gene_sets.R` | downloads the four Reactome pathways of Figure 3D by UniProt ID (needs internet) | `data/Reactome_99_gene_sets.gmt` |
| check | `code/check_published_PPRE_species.R` | searches the printed sequences of the published PPREs in the human and the mouse gene (needs internet) | `results/05_score_evaluation/published_PPRE_species_check.csv` |

Figures 3 and 4 of the article are the files in `results/figures/Figure4/` and `results/figures/Figure5/`. Figures 1C and 2A were created in BioRender (https://BioRender.com) and are in `data/figure_parts/`; the hit, region and gene counts in them are part of the drawing. Tables S4 and S5 are curated by hand.
Step 4 runs `code/04_make_gtex_gene_lists.py` itself (python with `anndata`; set `PPRE_PYTHON` if needed).

The site counts of the shuffled copies (step 5; column-permuted and reversed copies for Figure 4D) come from `code/promoter_window_scans/`, those of the 500 random-motif control scores from `code/random_motif_null/`.
Both count sites in the same promoter windows as the score (UCSC windows of step 4).
Step 6 stops with a message if the FIMO output of the control motifs is missing: run `bash code/06_scan_controls.sh` (Linux or WSL) and knit the file again.
The genome scan of step 2 runs one batch at a time (about 8 GB of memory per batch); set `PPRE_FIMO_JOBS` to run more batches at the same time.
Step 7 reads the tables of step 8 from `results/08_snrnaseq/`.

**Status (31 December 2026):** all steps were run again with 33 motifs, because nine of the 42 earlier motifs were (probably) measured with mouse protein or have an unknown species. Step 8 ran on MyDRE. The last version with 42 motifs is commit `4fcb840`.

**Changes on 1 January 2027:** *GPD1*, *ACOX1* and *C1QTNF3* were taken out of the published PPREs (Table S5), because their sites are not human or not confirmed; 54 genes are tested now. The Reactome pathways of Figure 3D come from Reactome version 99, because the earlier file had wrong genes. The test of the 5' flank is new (step 5, Supplementary Figure 5), so the old Supplementary Figures 5 to 7 are now 6 to 8.

## Input data that is not on GitHub

Put these files in `data_external/` (or set the paths in `paths.R`, or the environment variable of the same name, for example `PPRE_FIMO_DIR`).

| File | Source |
|---|---|
| FIMO output of step 2 (`FIMO_results_human33_unmasked/`, about 32.9 million hits) | made by `02_fimo_scan.sh`; the tables are also on Zenodo (DOI will be added) |
| Human genome, GRCh38 primary assembly | Ensembl (`Homo_sapiens.GRCh38.dna.primary_assembly.fa`) |
| GTEx cardiomyocyte gene lists (`GTEx_non_zeros_ensembl.csv`, `GTEx_non_zeros_prt_coding.csv`, `GTEx_8_genes.csv`) | made by step 4 (`code/04_make_gtex_gene_lists.py`) from the GTEx 8-tissue snRNA-seq atlas; put `GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad` in `data_external/GTEX_single_nuclear_data/` |
| Differential H3K27ac regions of HCM and ACM/DCM (PLN) hearts, `hg19ToHg38.over.chain` | put them in `data_external/H3K27ac/`; both tables are in `data/H3K27ac/`, see the README there for their sources and the chain file |
| `HOCOMOCOv11_full_HUMAN_mono_meme_format.meme` (only to remake the random motif sets, `code/random_motif_null/`) | HOCOMOCO v11 download page |
| UCSC RepeatMasker hg38 | downloaded by step 3 |
| GEO files (GSE17251, GSE53399, GSE160987), ChIP-Atlas peak files | downloaded by step 5. GSE160987 has old gene symbols; `data/tables/GSE160987_old_gene_names.csv` gives the current ones (previous symbols of HGNC, January 2027; for QARS, MUM1 and C18orf21 HGNC lists two genes, and the right one was chosen by hand) |
| snRNA-seq atlas of ACM/DCM hearts (`ACM_DCM_snRNAseq.h5ad`) | CELLxGENE data portal (January 2026); on MyDRE it is in the folder `Section2_snRNAseq` next to the repository folder, elsewhere in `data_external/` |

## Software

R 4.5.2 and the packages in `environment/R_packages.csv` (all R figures were drawn with ggplot2 4.0.2 and patchwork 1.3.2); MEME Suite 5.5.7 (FIMO); Python 3.12 with the packages in
`environment/requirements_snRNAseq.txt` for the snRNA-seq analysis.

## Citation and license

See `CITATION.cff`. The code is released under the MIT license (`LICENSE`). This license does not apply to the BioRender drawings in Figures 1 and 2.
