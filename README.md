# PPRE_cardiomyocytes_manuscript

Code for the manuscript **"A comprehensive atlas of predicted human PPRE sites and a transparent gene score, with a descriptive
analysis in cardiomyocytes"** (Brouwer, van der Wilt, van der Wiel, et al.).

The project predicts where the PPAR:RXR heterodimer can bind in the human genome (PPREs), ranks genes by the number of PPRE sites in their promoter
(the PPRE score), and looks at the genes with a high score in cardiomyocytes of healthy and diseased hearts (single-nucleus RNA-seq).

## What is in this repository

| Folder / file | Content |
|---|---|
| `Objective1_motifs_and_cistrome/` | Notebooks 01-11: motif alignment, FIMO scan, ChIPseeker annotation, PPRE score, gene lists and ORA, motif statistics, evaluation of the score, motif controls, numbers for the manuscript |
| `Objective2_snRNAseq/` | snRNA-seq analysis of the cPPRE-RGs list (Python, scripts and notebooks), the ranked gene list |
| `data/motifs/` | The 42 position weight matrices (MEME format), the motif inventory and the batches used for the FIMO scan |
| `data/tables/` | Motif summary (receptor, family, database), the PPRE score table of all genes with intervals and the ranked cPPRE-RGs list made by the notebooks |
| `docs/` | Methods text, the pre-set rules and results of the score evaluation |
| `environment/` | R and Python package versions |
| `paths.R` | All file locations and settings, sourced by every R notebook |

## Order to run

The R notebooks are numbered. Every notebook starts with `source(here("paths.R"))`, so no path has to be changed inside a notebook.

1. `01_motif_alignment_human42.Rmd` - alignment of the 42 motifs, consensus logos (Figure 1A-B, Supplementary Figure 1)
2. `02_run_fimo_human42.sh` - FIMO scan of the 42 motifs over the human genome (MEME Suite 5.5.7; run in Linux or WSL)
3. `03_chipseeker_fimo_analysis_human42.Rmd` - ChIPseeker annotation per motif, overlap and Jaccard heatmap (Figure 1D), H3K27ac overlap
3b. `03b_h3k27ac_overlap_human42.Rmd` - overlap of the hits with the differential H3K27ac regions of HCM and ACM/DCM hearts (merged regions, region width, percentage of regions and base pairs, comparison with GC- and width-matched random windows, figure by database)
4. `04_ppre_score_human42.Rmd` - number of PPRE sites per promoter and the PPRE score with an interval per gene (percentile within 100 promoter-length groups x 3 GC groups)
5. `05_gene_lists_and_ora_human42.Rmd` - overlap with GTEx cardiomyocyte genes, Venn diagram, cPPRE-RGs list, over-representation analysis
6. `06_motif_statistics_and_repeats_human42.Rmd` - motif properties against the number of hits (Figure 1E-G), hits in repeat elements
7. `07_score_evaluation_human42.Rmd` - evaluation of the score: published PPRE genes, agonist response in hepatocytes (GEO), ChIP-seq binding (ChIP-Atlas), ceiling analysis. The rules were set before the analysis (`docs/score_evaluation_pre_registration_v4.md`)
8. `08_make_control_motifs_human42.Rmd` - promoter sequences and control motifs (5 column-permuted copies and the reversed copy of the 42 motifs)
9. `09_run_fimo_controls.sh` - FIMO scan of the real and control motifs over the promoter windows (Linux or WSL)
10. `10_motif_specificity_controls_human42.Rmd` - are the hits of the real motifs in ChIP-seq peaks more than those of the control motifs, within bands of GC content
11. `11_numbers_for_manuscript_human42.Rmd` - collects the numbers quoted in the Results from the output of the notebooks above
12. `Objective2_snRNAseq/` - see `README_snRNAseq_runner.md` in that folder

## Input data that is not on GitHub

Download the files below into `data_external/` (or set the paths in `paths.R`).

| File | Source |
|---|---|
| FIMO output of step 2 (`FIMO_results_human42_unmasked/`, about 45.5 million hits) | made by `02_run_fimo_human42.sh`; the tables are also on Zenodo (DOI will be added) |
| Human genome, GRCh38 primary assembly | Ensembl (`Homo_sapiens.GRCh38.dna.primary_assembly.fa`) |
| GTEx cardiomyocyte gene lists (`GTEx_non_zeros_ensembl.csv`, `GTEx_non_zeros_prt_coding.csv`, `GTEx_8_genes.csv`) | exported from the GTEx 8-tissue snRNA-seq atlas (`GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad`) |
| Differential H3K27ac regions of HCM and ACM/DCM (PLN) hearts, `hg19ToHg38.over.chain` | supplementary tables of the original publications, UCSC |
| UCSC RepeatMasker hg38 | downloaded by notebook 06 |
| snRNA-seq atlas of ACM/DCM hearts (`ACM_DCM_snRNAseq.h5ad`) | CELLxGENE data portal (January 2026) |

## Software

R 4.5.2 and the packages in `environment/R_packages.csv`; MEME Suite 5.5.7 (FIMO); Python 3.12 with the packages in
`environment/requirements_snRNAseq.txt` for the snRNA-seq analysis. The notebooks can be knitted in RStudio.

## How the notebooks were tested

Every notebook was knitted on the real data (R 4.5.2, Windows) and compared with the numbers of the manuscript analysis:

| Notebook | Result of the comparison |
|---|---|
| 01 motif alignment | the alignment tables are identical to the earlier run |
| 03 ChIPseeker annotation | run on one batch of the FIMO files (`run_batches <- "41_42"`): the number of hits, promoter hits, genes, mean distance to the TSS and the overlap and Jaccard values are identical to the earlier run. A run over all 11 batches finished without errors for all 42 motifs (45,555,607 hits in total; hits are processed one motif at a time, so the memory use stays low) |
| 04 PPRE score | takes about 12 minutes; the table differs somewhat from the first (Python) table, see `docs/note_score_table_versions.md` |
| 05 gene lists and ORA | 19,418 protein-coding genes with a promoter PPRE and 15,734 of them expressed in cardiomyocytes, as in the manuscript; the ORA results differ a little because the score table differs |
| 06 motif statistics and repeats | repeat shares, fold changes and all Kruskal-Wallis statistics are identical to the earlier run |
| 07 score evaluation | AUROC and label reproducibility in hepatocytes and for the published genes agree with the earlier (Python) analysis; the score does not predict ChIP-seq binding (AUROC 0.47-0.52) |
| 08-10 motif controls | 42 real, 5 x 42 permuted and 42 reversed motifs scanned over 43,604 promoter windows (220 Mb); median AUC of hits in ChIP-seq peaks within GC bands 0.56 (real), 0.50 (permuted), 0.50 (reversed); real higher than permuted for 38 of 42 motifs (one-sided Wilcoxon p < 1e-8) |
| 11 numbers | renders from the output of the notebooks above |

## Open points

* The experimental source of the 25 CIS-BP motifs (Supplementary Table S1) is not documented.
* The snRNA-seq results have to be regenerated on MyDRE with the list made by notebook 05; `Objective2_snRNAseq/gene_lists/PPRE_sitecount_ranked.bed` is now that list, so `run_snrnaseq_figures.py` can be run without arguments (see `Objective2_snRNAseq/README_snRNAseq_runner.md`).

## Outputs

`results/` contains the small result tables and figures of every notebook (the numbers quoted in the manuscript), and `results/html/`
the knitted notebooks (open them in a browser). Large intermediates (the FIMO tables, the per-motif ChIPseeker annotation and the hit ranges, about
1 GB) are not tracked by git; they are in the Zenodo archive (DOI to be added) and are recreated by running the notebooks.
The final cPPRE-RGs list is `Objective2_snRNAseq/gene_lists/PPRE_sitecount_ranked.bed` and the gene score table is `data/tables/PPRE_gene_scores_sitecount.csv`.

## Citation and license

See `CITATION.cff`. The code is released under the MIT license (`LICENSE`).

**Update 2026-12-17: score now ranked within 100 promoter-length groups.** The percentile was first calculated within 10 length groups x 3 GC groups. In the longest length decile the score
still rose with promoter length (Spearman 0.41), so long promoters were favoured. With 100 length groups x 3 GC groups this dependence is gone (0.01) and the AUROC for agonist responders
in hepatocytes is unchanged (about 0.55). The number of sites per gene is not changed; only the reference group of the percentile. Notebooks 04 and 05 were changed (column `length_bin` instead of
`length_decile`) and 04-07 and 11-13 were rerun. The score table `data/tables/PPRE_gene_scores_sitecount.csv` and `data/tables/PPRE_sitecount_ranked_notebook05.bed` are the new versions. The snRNA-seq
analysis in `Objective2_snRNAseq/` and the figures that use it still have to be rerun with the new list.
