# Note on the score table (R notebook versus the first Python table)

The score of this repository is calculated in `Objective1_motifs_and_cistrome/04_ppre_score_human42.Rmd`: every transcript of the UCSC knownGene
annotation (hg38) gets a promoter window from 3 kb upstream to 1 kb downstream of its TSS, and the FIMO hits (p <= 1e-4) are assigned to every
gene with a window around the hit.

An earlier version of the score table was calculated in Python with a TSS table that was derived from the annotation of the 30-motif, repeat-masked run.
That table lacks some TSSs (TSSs without a promoter hit in that run), so the number of sites was too low for genes with many TSSs. The two tables
(19,329 genes in common) compare as follows:

| | R notebook (this repository) | first Python table |
|---|---|---|
| genes with a score | 19,493 | 19,332 |
| genes with the same number of sites | 87.4% | |
| genes with more sites in R / fewer sites in R | 2,359 / 72 | |
| genes with a different number of sites, by number of TSSs (1 / 2 / 3-4 / 5-8 / >8) | 0.4% / 3.3% / 7.1% / 12.8% / 23.6% | |
| Spearman correlation of the number of sites | 0.989 | |
| Spearman correlation of the score (percentile) | 0.956 | |
| overlap of the top 2,000 genes | 1,788 | |

The performance of the score in the tests does not depend on this (AUROC for the top 5% / 1% of genes that respond to a PPAR agonist in human
hepatocytes, and for the published PPRE genes):

| | GSE17251 5% | GSE17251 1% | GSE53399 5% | GSE53399 1% | published PPRE genes |
|---|---|---|---|---|---|
| R notebook | 0.533 | 0.582 | 0.529 | 0.567 | 0.589 |
| first Python table | 0.531 | 0.592 | 0.530 | 0.557 | 0.585 |

The gene lists and numbers that depend on the exact ranking (top-2,000 module in the snRNA-seq analysis, ORA, positions of single genes) have to be
calculated from the table of the R notebook.

## Hit threshold of the score (update)

The score table in `results/` and `data/tables/` now uses all FIMO hits (p <= 1e-4, the threshold of the genome scan; `score_thresh` in `paths.R`), so the
catalogue of hits and the score use the same threshold. The table calculated with p <= 1e-5 is kept as `data/tables/PPRE_gene_scores_sitecount_p1e5.csv`.
The two versions rank genes differently (Spearman correlation of the percentile 0.52; 850 of the top 2,000 genes in common; number of sites rho 0.93), and the position of single reference genes
changes (for example RXRB from the 87th to the 14th percentile, CPT1A from the 57th to the 42nd). The first Python table (comparison above) was calculated with p <= 1e-5.
Numbers in notebooks 07 to 13 and in the snRNA-seq gene lists (`Objective2_snRNAseq/gene_lists/`) were calculated with the 1e-5 table and have not been recalculated with the 1e-4 table.
