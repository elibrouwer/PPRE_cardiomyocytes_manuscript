# 02_atlas_gene_level_tests.py (run on MyDRE)

```
python 02_atlas_gene_level_tests.py --h5ad Results/vcm_clustered.h5ad --score-bed v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed --out Results_gene_level
python 02_atlas_gene_level_tests.py --test        # synthetic data, about 10 s, no atlas needed
```

Needs the clustered cardiomyocyte object the runner reuses (raw counts in `.raw`; obs columns `donor_id`, `disease`, `cell_states`, `leiden_final`; gene ids as var names, symbols in `var['feature_name']`). Packages: numpy, pandas, scipy, patsy, scanpy, matplotlib.

What it does (all on donor-level pseudobulk of cardiomyocytes):
1. Effect (t value) of every expressed gene for each contrast (disease vs normal; each atlas cell state vs the other states; cluster 5 vs 0), regressed on the PPRE score with expression as covariate. The p value comes from permuting donors (sign flips for paired contrasts, label shuffles for disease), which keeps the correlation between genes. Shuffled-label calibration is printed (expected about 5%).
2. Every model with and without donor covariates (sex, age, region, cohort, genotype; found automatically, the log lists what was found; genotype is left out of the disease models because it is nearly identical to disease).
3. Co-variation of every gene with PPARA, PPARD, RXRA, RXRB and RXRG across donors (partial Spearman), regressed on the score.
4. Positive control (11 known PPAR targets) and a spike-in of +2, +5 and +10% on the top list (detection rate; the 0% row is the false-positive rate).

Primary contrast, fixed in advance: vCM1.3 against the other cardiomyocyte states. Output: `tables/`, `figures/G1-G3`, `numbers_gene_level_atlas.md`, `run_log.txt`.

Tested on synthetic data only (planted effect found, null disease contrasts not significant, shuffled-label calibration 7% of 30 runs, spike-in false positives 0 of 20). Not tested on the real atlas: the exact obs column names (the script stops with a clear message if one is missing). Nothing is pushed by the script.

## Version 2 (2026-11-23): changes to make the analysis publishable

1. **Score.** `--score-csv PPRE_gene_scores_sitecount.csv` uses the benchmarked score table (percentile within promoter-length decile x GC tertile, ties by number of sites). The notebook05 list used so far correlates only 0.58 (Spearman) with it and 0.36 with the number of sites, so the snRNA-seq tests were not run on the score that is benchmarked in the hepatocyte data.
2. **Adjusted primary analysis.** The score is adjusted for log promoter length and promoter GC in addition to expression (`--no-adjust` restores the old behaviour). The table also lists the unadjusted slope. The slopes of version 1 followed promoter GC (r = 0.80 across states) and the primary contrast changed sign after adjustment.
3. **Multiplicity.** `p_BH_covariate_models` and `p_Holm_covariate_models` over the covariate models. The primary contrast stays vCM1.3 against the other states (fixed before the data were seen); all other rows are secondary.
4. **Controls** (`03_controls_atlas_mydre.py --control-csv ...`): permuted PWMs (`permuted_PWM_gene_counts.csv`, 10 sets) and random non-PPAR motifs (`random_motif_null/`, 20 sets matched on width, information content and GC; built with `make_random_motif_sets.py`, scanned with `wsl_run_rand_queue.sh`, exported with `15_score_ctrl_pwms.R` and `export_control_counts.R`). The output lists where the PPRE slope falls among the control slopes (rank p = (1 + number of controls at least as extreme) / (1 + number of controls)); with 20 sets the smallest possible value is 0.048.
5. **Notebook.** The last section of `run_02_atlas_gene_level_tests.ipynb` runs version 2 end to end.

Tested on synthetic data only (planted effect found, calibration 7% of 30 shuffled runs, spike-in false positives 0 of 20).
