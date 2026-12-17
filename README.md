# snRNA-seq analysis of the PPRE candidate genes (MyDRE)

Everything that is run on MyDRE is in `MyDRE_simple/`. Open `MyDRE_simple/run_snrna_analysis.ipynb` in JupyterLab and run the cells from top to bottom
(each step is a separate python file, so memory is released after every step). Paths and settings are in `MyDRE_simple/settings.py`.

```
git pull
# JupyterLab: MyDRE_simple/run_snrna_analysis.ipynb
```

| Step | File | What it does |
|---|---|---|
| 1 | `step1_cluster_cardiomyocytes.py` | clusters the ventricular cardiomyocytes (skipped if `Results/vcm_clustered.h5ad` exists) |
| 2 | `step2_atlas_figures.py` | atlas figures and depth numbers |
| 3 | `step3_cluster_tests.py` | cluster effects, per-gene test, random gene sets, re-clustering |
| 4 | `step4_gene_level_tests.py` | gene-level slopes against 500 control scores |
| 5 | `step5_celltype_checks.py` | cell-type checks (adipocytes) |
| 6 | `step6_receptor_gating_and_variability.py` | receptor gating and variability |
| 7 | `step7_separate_panels.py` | separate Figure 3 panels |
| 8 | `step8_receptor_positive_genes.py` | high-PPRE genes in receptor-positive and -negative nuclei |

Output goes to `Results_simple/`. `make_fake_data.py` makes a small fake atlas to test that the code runs (`python make_fake_data.py fake_data`, see its header).

## Input files (in this folder)

| File | Content |
|---|---|
| `PPRE_gene_scores_sitecount_100bins.csv` | PPRE score per gene: sites per promoter (`n_sites`), promoter length and GC, `length_bin`, `gc_tertile`, `PPRE_score_percentile`, 95% interval |
| `lists_100bins/PPRE_sitecount_100bins_ranked_CM_protein_coding.bed` | candidate genes (protein coding, expressed in cardiomyocytes), ranked by the score; ties keep the file order |
| `random_motif42_gene_counts.csv` | sites per gene for the 500 control scores (made with `random_motif_null/`) |
| `ACM_DCM_snRNAseq.h5ad` | the atlas, not in this repository (path in `settings.py`) |

## The score

Number of PPRE sites per gene promoter (42 human PPAR/RXR motifs, FIMO p <= 1e-4, -3000 to +1000 bp of a TSS, hits within 10 bp merged into one site),
as a percentile among genes of similar promoter: 100 groups of equal size by promoter length x 3 groups by GC content.
Since 2026-12-17 the length groups are 100 instead of 10: in the longest length decile the score still rose with promoter length (Spearman 0.41 within that decile);
with 100 groups that dependence is gone (0.01) and the AUROC for agonist responders in hepatocytes is unchanged. The number of sites per gene did not change.
The table and list are made by notebooks 04 and 05 of the `publication` branch (the R pipeline).

Known limitation: `random_motif42_gene_counts.csv` was counted on the earlier (Ensembl) promoter windows, the score on the UCSC windows of the R pipeline.
Before 2026-12-17 the files in this folder were `PPRE_gene_scores_sitecount_p0.0001.csv` (10 length groups) and `lists_p1e-4/`; they are in the git history (tag `voor-opruiming-2026-12-17`).
