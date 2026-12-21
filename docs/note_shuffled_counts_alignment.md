# Note: row alignment of the shuffled-motif site counts (20 December 2026)

`data/tables/site_counts_real_and_shuffled_motifs.csv.gz` (input of the permutation test in `code/05_score_evaluation.Rmd`) was rebuilt on 20 December 2026.

**What was wrong.** The version of 19 December 2026 combined the counts of the real, 5 permuted and the reversed motifs (made on 14 December, genes in the order of the score table of that day)
with the counts of the 100 shuffled copies (made on 18 December, genes in the order of the score table after it had been re-sorted on 17 December) by row position. The 100 shuffled columns
therefore belonged to other genes than the gene columns of the table. A sign of this: the counts of the shuffled copies had no correlation with the promoter length (r = -0.002), whereas the counts of the real,
permuted and reversed motifs do (r = 0.70 to 0.76).

**What was done.** `count_compact.py` (in `code/promoter_window_scans/`) now takes the genes and their order from the table of the real motifs (`count_sites.py`), so that all columns of the table belong to the same genes.
The counts themselves are unchanged (the rebuilt shuffled columns are identical to the stored counts of 18 December in the gene order of the score table; r with promoter length is now 0.77).
The old table is kept outside the repository (`Claude outputs/score_fix/site_counts_real_and_shuffled_motifs_MISALIGNED_2026-12-19.csv.gz`).

**Effect on the permutation test** (top 5% responders to the PPARα agonist, real motifs against the 100 shuffled copies, 100 length groups x 3 GC groups; the numbers of the 19 December table in brackets).
These numbers were calculated with the evaluation script of the working folder (`final_score_eval.py`: responders = top 5% by mean log2 fold change among the 8,256 genes expressed in both datasets),
not with `05_score_evaluation.Rmd`, which defines the responders a little differently, so the numbers of the notebook will be close but not identical:

| Dataset | Real | Shuffled mean (sd) | Shuffled maximum | Gap | Permutation p |
|---|---|---|---|---|---|
| GSE17251 | 0.546 | 0.508 (0.013) [0.507 (0.002)] | 0.531 [0.512] | +0.039 [+0.039] | 0.0099 [0.0099] |
| GSE53399 | 0.542 | 0.516 (0.010) [0.506 (0.002)] | 0.537 [0.511] | +0.027 [+0.037] | 0.0099 [0.0099] |

The real motifs are still above all 100 shuffled copies, but the shuffled copies now vary five times as much and the gap in GSE53399 is smaller. `code/05_score_evaluation.Rmd` has to be knitted again
to renew the tables, the figure and the numbers of the permutation test.

**The two control tables of Figure 4C** (`data/controls/site_counts_real_shuffled.csv.gz` and `data/controls/random_motif42_gene_counts.csv.gz`) were counted on the earlier (Ensembl) promoter windows with a
rule based on the distance to the TSS, while the score uses the UCSC windows. Both were counted again on 20 December 2026 on the UCSC windows (`code/promoter_window_scans/count_sites.py`, `code/random_motif_null/count_random_sets.py`),
so real, permuted, reversed, shuffled and random motifs are now all counted in the same windows (19,541 genes instead of 19,332). The counts of the real motifs are the `n_sites` of the score table for every gene;
the 500 random sets correlate 0.99 per gene with the old counts (mean 158.7 instead of 154.2 sites per gene). Figure 4C, step 7 and step 4 of the snRNA-seq analysis have to be run again to renew their numbers.

## Re-run of steps 5 and 7 (20 December 2026)

* Step 5 was already run on the corrected table (permutation test unchanged: real 0.546 / 0.542 against shuffled means 0.508 / 0.516).
* Step 7 was re-run with the UCSC-window control tables: Figure 4C now ranks 19,541 genes (before 19,329).
* Step 5 did not rename LASS1 to CERS1 (step 7 did), so Figure 4B used 56 published genes and Figure 4C 57. Step 5 now renames it: 57 genes in both panels,
  Figure 4B PPRE score AUROC 0.628 (0.558-0.690), before 0.624 (0.555-0.698).
* Steps 5 and 7 need R 4.5.2 (the saved GRanges objects need the Seqinfo package). `promoter_windows_by_gene.rds` is not in the repository; step 4 makes it.
