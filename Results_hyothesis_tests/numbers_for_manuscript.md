# snRNA-seq results for the final PPRE score (generated; do not edit by hand)

Status: RUNNING, last update 2026-10-28 12:47

Every number below was written by `run_snrnaseq_figures.py`; tables are in `tables/`. Effect sizes of the cluster model: `tables/pseudobulk_mixedlm_effect_sizes.csv`.

## gene list
- genes in top list: 2000
- file: C:\Users\Eli.Brouwer\PPRE_cardiomyocytes_manuscript\PPRE_sitesperkb_ranked.bed

## cohort
- clustered nuclei: 311418
- donors: 79
- clusters: ['0', '1', '2', '3', '4', '5']
- donor-level Spearman rho (score vs nuclei per donor), p: 0.044, 0.7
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
- R2 of module score on log transcripts: 0.255

## sub-state selection (pre-set rule)
- reference cluster: 0
- selected cluster: 4
- approx % CPM change: 3.8
- p_adj: 5.0598442930110196e-11

## per-gene DE
- genes tested: 1544
- significant (padj < 0.05): 465
- of which higher in the target cluster: 433

## sub-state details
- atlas cell state most common in the target cluster: vCM1.0 (43% of its nuclei)
- top differentially expressed genes of the target cluster (first 10): MYL2, MT-CO1, SORBS2, TNNI3, MT-CO3, SLC8A1, TNNT2, PALLD, MYOM1, TPM1
- BMPR1B / GPC5 among its top markers: BMPR1B: no, GPC5: no
- genes with mean CPM >= 1 in either cluster: significant, higher in target: 435 significant of 1301; 405 higher (93.1%)
- genes with mean CPM >= 5 in either cluster: significant, higher in target: 329 significant of 827; 304 higher (92.4%)
- genes with mean CPM >= 10 in either cluster: significant, higher in target: 245 significant of 553; 227 higher (92.7%)
- genes with mean CPM >= 20 in either cluster: significant, higher in target: 168 significant of 332; 155 higher (92.3%)

## signature genes
- genes: 141

## genotype enrichment
- RBM20 donors: 8
- other donors: 71
- Mann-Whitney p: 0.0381

## re-clustering robustness
- re-clustering runs completed: 5
- n_neighbors tried: 10, 15, 20, 30, 50
- runs in which the matched target cluster keeps a positive effect with p < 0.05: 4 of 5
- median cell overlap of the matched cluster: 0.69
- effect range of the matched cluster (% CPM change): -0.6 to 3.8

## random gene-set control
- draws completed: 200
- observed largest effect (% CPM change): 3.8
- random sets: median / 95th percentile of the largest effect (% CPM change): 13.8 / 14.7
- empirical p (selection-aware): 1.0
- matching: mean expression decile, drawn from the other candidate genes
