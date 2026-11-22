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
