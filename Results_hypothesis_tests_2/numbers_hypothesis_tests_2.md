# Pre-specified donor-level tests 3 and 4 of the final PPRE gene list: variability and coherence (generated; do not edit by hand)

Donors: 76 (dilated cardiomyopathy 49; normal 18; arrhythmogenic right ventricular cardiomyopathy 8; non-compaction cardiomyopathy 1). PPRE genes: 1999. Random sets per test: 10000. Bonferroni threshold for the two primary tests: 0.025.

```
     status                                                                                           test  statistic  random_mean  random_sd  random_2.5%  random_97.5%  p_empirical  n_random_sets  significant_at_0.025
    primary Test 3: excess between-donor variability (mean of the mean-adjusted log MAD of the PPRE genes)     0.0348       0.0144     0.0173      -0.0205        0.0472       0.2392          10000                   0.0
    primary                             Test 4: coherence (mean pairwise correlation among the PPRE genes)     0.0487       0.0513     0.0016       0.0483        0.0544       0.0976          10000                   0.0
descriptive                           share of variance of the first principal component of the PPRE genes     0.1173       0.1177     0.0027       0.1125        0.1231       0.8635          10000                   NaN
descriptive                                             excess variability, normal donors only (18 donors)     0.0476       0.0142     0.0185      -0.0228        0.0491       0.0687          10000                   NaN
descriptive                                           coherence, normal donors only (18 donors; 2000 sets)     0.0540       0.0589     0.0026       0.0542        0.0642       0.0540           2000                   NaN
descriptive                                   Test 3 again, null matched on expression decile x GC tertile     0.0348       0.0111     0.0170      -0.0232        0.0428       0.1601          10000                   NaN
descriptive                       Test 4 again, null matched on expression decile x GC tertile (2000 sets)     0.0487       0.0518     0.0015       0.0489        0.0548       0.0420           2000                   NaN
```
