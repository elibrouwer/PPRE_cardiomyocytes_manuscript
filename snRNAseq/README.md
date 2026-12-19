# snRNA-seq analysis of the PPRE candidate genes (step 8)

Everything that is run on MyDRE is in this folder. Open `run_snrna_analysis.ipynb` in JupyterLab and run the cells from top to bottom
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

Output goes to `snRNAseq/results/`. `make_fake_data.py` makes a small fake atlas to test that the code runs (`python make_fake_data.py fake_data`, see its header).
The two large output tables (`cardiomyocyte_scores.csv`, `atlas_module_scores.csv.gz`) are not on GitHub (Zenodo, DOI will be added). After running step 2 they are in
`snRNAseq/results/`; step 7 of the R pipeline (`code/07_figures_and_numbers.Rmd`) reads them from `data_external/figures_4_5/`, so copy them there.

## Input files

| File | Content |
|---|---|
| `results/PPRE_gene_scores_sitecount.csv` | PPRE score per gene: sites per promoter (`n_sites`), promoter length and GC, `length_bin`, `gc_tertile`, `PPRE_score_percentile`, 95% interval; made by `code/04_ppre_score_and_gene_lists.Rmd` |
| `results/PPRE_sitecount_ranked.bed` | candidate genes (protein coding, expressed in cardiomyocytes), ranked by the score; ties keep the file order; made by the same file |
| `data_external/figures_4_5/random_motif42_gene_counts.csv.gz` | sites per gene for the 500 control scores (made with `code/random_motif_null/`) |
| `data_external/ACM_DCM_snRNAseq.h5ad` | the atlas of ACM/DCM hearts from the CELLxGENE data portal, not in this repository (another place can be given with the environment variable `SNRNA_ATLAS`) |

## The score

Number of PPRE sites per gene promoter (42 human PPAR/RXR motifs, FIMO p < 1e-4, -3000 to +1000 bp of a TSS, hits within 10 bp merged into one site),
as a percentile among genes of similar promoter: 100 groups by promoter length x 3 groups by GC content.

Known limitation: `random_motif42_gene_counts.csv.gz` was counted on the earlier (Ensembl) promoter windows, the score on the UCSC windows of the R pipeline.
