# snRNA-seq analysis of the PPRE candidate genes (step 8)

This code runs on MyDRE; its results go to `results/08_snrnaseq/` (one folder per step, named after the python file; contents are listed in `results/README.md`).
Open `run_snrna_analysis.ipynb` in JupyterLab and run the cells from top to bottom (each step is a separate python file, so memory is released after every step). Paths and settings are in `settings.py`.

| Step | File | What it does |
|---|---|---|
| 1 | `step1_cluster_cardiomyocytes.py` | clusters the ventricular cardiomyocytes (skipped if `data_external/vcm_clustered.h5ad` exists) |
| 2 | `step2_atlas_figures.py` | atlas figures and depth numbers |
| 3 | `step3_cluster_tests.py` | cluster effects (mixed model and paired test over donors), per-gene test, random gene sets, re-clustering |
| 4 | `step4_gene_level_tests.py` | gene-level slopes against 500 control scores |
| 5 | `step5_celltype_checks.py` | cell-type checks (adipocytes) |
| 6 | `step6_receptor_gating_and_variability.py` | receptor gating and variability |
| 7 | `step7_separate_panels.py` | separate figure panels |
| 8 | `step8_receptor_positive_genes.py` | high-PPRE genes in receptor-positive and -negative nuclei |
| 9 | `step9_receptor_umaps.py` | expression of PPARA/D/G and RXRA/B/G on the UMAP of all nuclei |

The manuscript figures (4, 5 and the supplementary figures on the cardiomyocyte states) are drawn in R from these tables by `code/07_figures_and_numbers.Rmd`.
`make_fake_data.py` makes a small fake atlas to test that the code runs (`python make_fake_data.py fake_data`; set the environment variable `SNRNA_DIR` to that folder; results go to `fake_data/results/08_snrnaseq/`).

## Running on MyDRE

1. `git pull` in the repository folder. This brings the score table and gene list (`results/04_ppre_score/`) and the control counts (`data/controls/random_motif33_gene_counts.csv.gz`).
2. The atlas `ACM_DCM_snRNAseq.h5ad` is found in `data_external/` or in the folder `Section2_snRNAseq` next to the repository (`settings.py` tries both; set `SNRNA_ATLAS` for another place).
3. Run the notebook. Nothing else has to be changed; commit and push `results/08_snrnaseq/` to bring the results back to the other computer.

## Input files

| File | Content |
|---|---|
| `results/04_ppre_score/PPRE_gene_scores_sitecount.csv` | PPRE score per gene: sites per promoter (`n_sites`), promoter length and GC, `length_bin`, `gc_tertile`, `PPRE_score_percentile`, 95% interval (step 4 of the R steps) |
| `results/04_ppre_score/PPRE_sitecount_ranked.bed` | candidate genes (protein coding, expressed in cardiomyocytes) ranked by the score; ties keep the file order |
| `data/controls/random_motif33_gene_counts.csv.gz` | sites per gene for the 500 control scores (`code/random_motif_null/`) |
| `ACM_DCM_snRNAseq.h5ad` | atlas of ACM/DCM hearts from the CELLxGENE data portal; not in this repository |

## The score

Number of PPRE sites per gene promoter (33 human PPAR/RXR motifs, FIMO p < 1e-4, -3000 to +1000 bp of a TSS, hits within 10 bp merged into one site),
as a percentile among genes of similar promoter: 100 groups by promoter length x 3 groups by GC content.

## Status

* The analysis is not run by the R steps. It was run on MyDRE with the 33 motifs on 31 December 2026. Step 1 is skipped when `data_external/vcm_clustered.h5ad` exists (the clustering does not depend on the motifs).
  `check_donor_labels/` and `step9_receptor_umaps/` do not depend on the motifs, so their results of December 2026 are still valid.
* The control counts of the earlier (Ensembl) promoter windows were replaced by the file in `data/controls/`, counted on the UCSC windows of the score (per-gene correlation with the old counts 0.99,
  mean 158.7 instead of 154.2 sites per gene for the 42-motif sets). With 33 motifs the mean is 126.7.
