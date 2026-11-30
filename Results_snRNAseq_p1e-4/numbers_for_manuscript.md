# snRNA-seq results for the final PPRE score (generated; do not edit by hand)

Status: RUNNING, last update 2026-11-30 13:15

Every number below was written by `run_snrnaseq_figures.py`; tables are in `tables/`. Effect sizes of the cluster model: `tables/pseudobulk_mixedlm_effect_sizes.csv`.

## gene list
- genes in top list: 2000
- file: c:\Users\Eli.Brouwer\PPRE_cardiomyocytes_manuscript\lists_p1e-4\PPRE_sitecount_p1e-4_ranked_CM_protein_coding.bed

## cohort
- clustered nuclei: 311418
- donors: 79
- clusters: ['0', '1', '2', '3', '4', '5']
- donor-level Spearman rho (score vs nuclei per donor), p: -0.027, 0.81
- donor pseudobulks kept per cluster (n_cells >= minimum): cluster 0.0: 70 of 79; cluster 1.0: 66 of 79; cluster 2.0: 68 of 79; cluster 3.0: 68 of 79; cluster 4.0: 71 of 79; cluster 5.0: 22 of 79
- share of nuclei that are cardiomyocytes per donor (%): mean 31.6, SD 17.2, range 2.3 to 87.1 (all donors, 79)

## composition
- True

## overlap with cardiomyocytes
- candidate genes detected in CMs: 14705
- share detected (%): 99.6
- genes detected only in diseased samples: 11
- note: the candidate list is already restricted to genes expressed in GTEx cardiomyocytes, so the share is high by construction

## depth
- R2 of module score on log transcripts: 0.701

## sub-state selection (pre-set rule)
- reference cluster: 0
- selected cluster: 5
- approx % CPM change: 9.8
- p_adj: 5.452901368524361e-31

## per-gene DE
- genes tested: 1683
- significant (padj < 0.05): 622
- of which higher in the target cluster: 514

## sub-state details
- atlas cell state most common in the target cluster: vCM1.3 (73% of its nuclei)
- top differentially expressed genes of the target cluster (first 10): ENSG00000223930, GPC5, GRIK2, KLRD1, KCNMB2, BMPR1B, HS6ST3, MYL4, ENSG00000254186, VLDLR-AS1
- BMPR1B / GPC5 among its top markers: BMPR1B: yes, GPC5: yes
- genes with mean CPM >= 1 in either cluster: significant, higher in target: 619 significant of 1567; 513 higher (82.9%)
- genes with mean CPM >= 5 in either cluster: significant, higher in target: 529 significant of 1162; 424 higher (80.2%)
- genes with mean CPM >= 10 in either cluster: significant, higher in target: 433 significant of 918; 335 higher (77.4%)
- genes with mean CPM >= 20 in either cluster: significant, higher in target: 345 significant of 683; 260 higher (75.4%)

## signature genes
- genes: 517

## genotype enrichment
- RBM20 donors: 8
- other donors: 71
- Mann-Whitney p: 0.053

## re-clustering robustness
- re-clustering runs completed: 5
- n_neighbors tried: 10, 15, 20, 30, 50
- runs in which the matched target cluster keeps a positive effect with p < 0.05: 3 of 5
- median cell overlap of the matched cluster: 0.97
- effect range of the matched cluster (% CPM change): 0.0 to 11.3

## random gene-set control
- draws completed: 200
- observed largest effect (% CPM change): 9.8
- random sets: median / 95th percentile of the largest effect (% CPM change): 11.3 / 12.1
- empirical p (selection-aware): 1.0
- matching: mean expression decile, drawn from the other candidate genes
