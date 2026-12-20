# PPRE_cardiomyocytes_manuscript

Code for the manuscript **"A comprehensive atlas of predicted human PPRE sites and a transparent gene score, with a descriptive
analysis in cardiomyocytes"** (Brouwer, van der Wilt, van der Wiel, et al.).

The project predicts where the PPAR:RXR heterodimer can bind in the human genome (PPREs) with 42 human motifs, ranks genes by the number of PPRE sites in
their promoter (the PPRE score), tests that score, and looks at the genes with a high score in cardiomyocytes of healthy and diseased hearts
(single-nucleus RNA-seq).

The PPRE score is the number of PPRE sites in the promoter (FIMO p < 1e-4, from 3 kb upstream to 1 kb downstream of the TSS, hits within 10 bp count as one site),
as a percentile among genes of a similar promoter length (100 groups) and GC content (3 groups).

## Folders

| Folder / file | Content |
|---|---|
| `code/` | The seven steps of the analysis (R Markdown and one shell script), numbered in the order to run them, and the scripts of the shuffled-motif and random-motif controls (`promoter_window_scans/` and `random_motif_null/`, each with its own README) |
| `snRNAseq/` | Step 8, the snRNA-seq analysis of the top-scoring genes in the heart atlas (Python, run on MyDRE) and its results (one folder per step); see `snRNAseq/README.md` |
| `data/` | Input data that is part of the repository: the 42 motifs (`motifs/`), motif and literature tables (`tables/`), the site counts of the shuffled and random control motifs (`controls/`) and the Reactome gene sets |
| `results/` | Everything the steps write, in three kinds of folders: `figures/` (every panel of every figure as its own file, `Figure1B_<title>.pdf` and `.png`), `tables/` (supplementary tables) and one folder per step (`03_motif_hits/` and so on). `results/README.md` lists every file. The final gene score table is `results/04_ppre_score/PPRE_gene_scores_sitecount.csv` and the ranked gene list is `results/04_ppre_score/PPRE_sitecount_ranked.bed` |
| `docs/` | Rules set before the evaluation of the score (pre-registration) and notes |
| `environment/` | R and Python package versions |
| `paths.R` | All file locations and settings, sourced by every R step |

## Order to run

Every R step starts with `source(here("paths.R"))`, so no path has to be changed inside a step. Knit the files in RStudio, or run them with
`rmarkdown::render("code/03_motif_hits.Rmd")`.

| Step | File | What it does | Figures / tables |
|---|---|---|---|
| 1 | `code/01_motif_alignment.Rmd` | alignment of the 42 motifs, consensus logos | Figure 1B, Supplementary Figure 1 (motif similarity) and Supplementary Figure 2 (aligned motif logos) |
| 2 | `code/02_fimo_scan.sh` | FIMO scan of the motifs over the human genome (MEME Suite 5.5.7; Linux or WSL) | |
| 3 | `code/03_motif_hits.Rmd` | ChIPseeker annotation of the hits, overlap between motifs, overlap with H3K27ac regions, motif statistics, hits in repeats | Figure 1D and Supplementary Figure 3 (motif characteristics); the tables of the Kruskal-Wallis tests |
| 4 | `code/04_ppre_score_and_gene_lists.Rmd` | PPRE sites per promoter and the PPRE score, overlap with GTEx cardiomyocyte genes, the cPPRE-RGs list, over-representation analysis, Tables S3 and S4 | Figure 2 and the supplementary figure on the cPPRE-RGs (`SuppFigure_cPPRE_RGs`), Tables S3 and S4 |
| 5 | `code/05_score_evaluation.Rmd` | evaluation of the score: published PPRE genes, hepatocyte response to a PPARα agonist (GEO), ChIP-seq binding (ChIP-Atlas), ceiling analysis, permutation test with 100 shuffled copies of the motifs | tables and the permutation test of Figure 4 |
| 6 | `code/06_motif_controls.Rmd` | control motifs (5 column-permuted copies and the reversed copy), FIMO scan of the controls (Linux or WSL), specificity test | specificity figure (`results/06_motif_controls/specificity_auc_real_vs_controls.pdf`) |
| 7 | `code/07_figures_and_numbers.Rmd` | Figure 1 (A, E, F, G), Figures 4 and 5, the supplementary figures on the cardiomyocyte states; the numbers quoted in the Results | the panels in `results/figures/` and the numbers in `results/07_figures_and_numbers/` |
| 8 | `snRNAseq/run_snrna_analysis.ipynb` | snRNA-seq analysis of the top-scoring genes in the heart atlas (8 python files) | tables and figures in `snRNAseq/results/` (one folder per step) |

The site counts of the 100 shuffled copies of the motifs (step 5) and of the column-permuted and reversed copies (Figure 4C) were made by `code/promoter_window_scans/`; the site counts of the
500 random-motif control scores by `code/random_motif_null/` (see the README in each folder). Both count the sites of the control motifs in the same promoter windows as the score (UCSC windows of step 4).
Step 6 stops with a message if the FIMO output of the control motifs is missing: run the scan in the middle of that file (Linux or WSL) and knit it again.
Step 7 reads the tables of step 8 from `snRNAseq/results/`.

## Input data that is not on GitHub

Put the files below in `data_external/` (or set the paths in `paths.R`, or the environment variable of the same name as the setting, for example `PPRE_FIMO_DIR`).

| File | Source |
|---|---|
| FIMO output of step 2 (`FIMO_results_human42_unmasked/`, about 45.7 million hits) | made by `02_fimo_scan.sh`; the tables are also on Zenodo (DOI will be added) |
| Human genome, GRCh38 primary assembly | Ensembl (`Homo_sapiens.GRCh38.dna.primary_assembly.fa`) |
| GTEx cardiomyocyte gene lists (`GTEx_non_zeros_ensembl.csv`, `GTEx_non_zeros_prt_coding.csv`, `GTEx_8_genes.csv`) | exported from the GTEx 8-tissue snRNA-seq atlas (`GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad`) |
| Differential H3K27ac regions of HCM and ACM/DCM (PLN) hearts, `hg19ToHg38.over.chain` | supplementary tables of the original publications, UCSC |
| UCSC RepeatMasker hg38 | downloaded by step 3 |
| GEO series matrix files (GSE17251, GSE53399), ChIP-Atlas peak files | downloaded by step 5 |
| snRNA-seq atlas of ACM/DCM hearts (`ACM_DCM_snRNAseq.h5ad`) | CELLxGENE data portal (January 2026); on MyDRE it is in the folder `Section2_snRNAseq` next to the repository folder, elsewhere in `data_external/` |

## Software

R 4.5.2 and the packages in `environment/R_packages.csv` (step 7 was run with R 4.4.2); MEME Suite 5.5.7 (FIMO); Python 3.12 with the packages in
`environment/requirements_snRNAseq.txt` for the snRNA-seq analysis.

## Open points

* The experimental source of the 25 CIS-BP motifs (Supplementary Table S1) is not documented.
* The scans of the shuffled and random motifs in `code/promoter_window_scans/` and `code/random_motif_null/` are not run by the R steps; they need the genome and several hours of FIMO scanning. Their results are the count tables in `data/controls/`.
* The snRNA-seq analysis (step 8, MyDRE) has its own open points in `snRNAseq/README.md`.

## Citation and license

See `CITATION.cff`. The code is released under the MIT license (`LICENSE`).
