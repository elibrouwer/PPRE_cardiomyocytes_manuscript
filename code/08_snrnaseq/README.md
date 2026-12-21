# snRNA-seq analysis of the PPRE candidate genes (step 8)

The code that is run on MyDRE is in this folder (`code/08_snrnaseq/`); its results are written to `results/08_snrnaseq/`, next to the results of the R steps. Open `run_snrna_analysis.ipynb` in JupyterLab and run the cells from top to bottom
(each step is a separate python file, so memory is released after every step). Paths and settings are in `settings.py`.

| Step | File | What it does |
|---|---|---|
| 1 | `step1_cluster_cardiomyocytes.py` | clusters the ventricular cardiomyocytes (skipped if `data_external/vcm_clustered.h5ad` exists) |
| 2 | `step2_atlas_figures.py` | atlas figures and depth numbers |
| 3 | `step3_cluster_tests.py` | cluster effects, per-gene test, random gene sets, re-clustering |
| 4 | `step4_gene_level_tests.py` | gene-level slopes against 500 control scores |
| 5 | `step5_celltype_checks.py` | cell-type checks (adipocytes) |
| 6 | `step6_receptor_gating_and_variability.py` | receptor gating and variability |
| 7 | `step7_separate_panels.py` | separate Figure panels |
| 8 | `step8_receptor_positive_genes.py` | high-PPRE genes in receptor-positive and -negative nuclei |

Output goes to `results/08_snrnaseq/`, one folder per step (the name of the folder is the name of the python file):

| Folder | Content |
|---|---|
| `step2_atlas_figures/` | module scores per cell type (`atlas_module_scores.csv.gz`, `cardiomyocyte_scores.csv`, `module_score_median_per_celltype.csv`), cell-type shares, depth figure, `numbers_step2.md` |
| `step3_cluster_tests/` | cluster effects, mixed model, per-gene test, random gene sets, re-clustering, `numbers_step3.md` |
| `step4_gene_level_tests/` | `gene_level_slopes.csv`, `numbers_step4.md` |
| `step5_celltype_checks/` | the three adipocyte checks, `numbers_step5.md` |
| `step6_receptor_gating_and_variability/` | gating tables, constitutive and state-variable genes (`step6_*.csv`), `numbers_step6.md` |
| `step7_separate_panels/` | every panel of the atlas figure as its own file, and `atlas_figure_assembled` |
| `step8_receptor_positive_genes/` | `step8_positive_vs_negative.csv`, `step8_continuum.csv`, `F_receptor_genes`, `numbers_step8.md` |

The figures of the manuscript (Figures 4 and 5 and the supplementary figures on the cardiomyocyte states) are drawn in R from these tables by `code/07_figures_and_numbers.Rmd`.
`make_fake_data.py` makes a small fake atlas to test that the code runs (`python make_fake_data.py fake_data`, see its header; start the steps with the environment variable `SNRNA_DIR` set to that folder; the results of the test then go to `fake_data/results/08_snrnaseq/`).

## Running on MyDRE

1. `git pull` in the repository folder. This brings the score table and the gene list (`results/04_ppre_score/`) and the site counts of the control scores (`data/controls/random_motif42_gene_counts.csv.gz`).
2. The atlas file `ACM_DCM_snRNAseq.h5ad` is found in `data_external/` or in the folder `Section2_snRNAseq` next to the repository folder (`settings.py` tries both; another place can be set with the environment variable `SNRNA_ATLAS`).
3. Open `run_snrna_analysis.ipynb` and run the cells from top to bottom. Nothing else has to be changed: all results are written to `results/08_snrnaseq/<step>/`; commit and push them to bring them back to the other computer.

## Input files

| File | Content |
|---|---|
| `results/04_ppre_score/PPRE_gene_scores_sitecount.csv` | PPRE score per gene: sites per promoter (`n_sites`), promoter length and GC, `length_bin`, `gc_tertile`, `PPRE_score_percentile`, 95% interval; made by `code/04_ppre_score_and_gene_lists.Rmd` |
| `results/04_ppre_score/PPRE_sitecount_ranked.bed` | candidate genes (protein coding, expressed in cardiomyocytes), ranked by the score; ties keep the file order; made by the same file |
| `data/controls/random_motif42_gene_counts.csv.gz` | sites per gene for the 500 control scores (made with `code/random_motif_null/`) |
| `ACM_DCM_snRNAseq.h5ad` | the atlas of ACM/DCM hearts from the CELLxGENE data portal, not in this repository (see above) |

## The score

Number of PPRE sites per gene promoter (42 human PPAR/RXR motifs, FIMO p < 1e-4, -3000 to +1000 bp of a TSS, hits within 10 bp merged into one site),
as a percentile among genes of similar promoter: 100 groups by promoter length x 3 groups by GC content.

## Status

* This analysis runs on MyDRE, where the atlas file is. It is not run by the R steps and it was not re-run for the layout of this repository (only the code was tested on fake data).
  The tables in `results/08_snrnaseq/` come from the MyDRE run of 17-19 December 2026; step 4 (gene-level slopes against the 500 control scores) and the numbers that depend on it were run again on 21 December 2026.
* The control counts (`random_motif42_gene_counts.csv.gz`) of the earlier (Ensembl) promoter windows were replaced by the file in `data/controls/` (made by `code/random_motif_null/`), counted on the UCSC windows
  of the score, like the score itself (per-gene correlation with the old counts 0.99, mean 158.7 instead of 154.2 sites per gene). The re-run of step 4 used this new file.
