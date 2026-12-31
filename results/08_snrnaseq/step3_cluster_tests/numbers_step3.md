# Cluster tests

## donor level
- donors: 79
- Spearman rho of score with nuclei per donor: 0.036 (p = 0.75)

## clusters
- reference cluster: 0
- donors per cluster: {'0': 70, '1': 66, '2': 68, '3': 68, '4': 71, '5': 22}

## mixed model
- cluster 1: 0.1% (adjusted p = 0.87)
- cluster 2: 0.3% (adjusted p = 0.68)
- cluster 3: 4.2% (adjusted p = 3e-15)
- cluster 4: 3.4% (adjusted p = 1.8e-10)
- cluster 5: 8.6% (adjusted p = 1.7e-25)

## disease terms (log2)
- C(disease, Treatment(reference='normal'))[T.arrhythmogenic right ventricular cardiomyopathy]: 0.037 (p = 0.30)
- C(disease, Treatment(reference='normal'))[T.dilated cardiomyopathy]: 0.033 (p = 0.14)
- C(disease, Treatment(reference='normal'))[T.non-compaction cardiomyopathy]: -0.050 (p = 0.55)

## paired test over donors
- cluster 1: 0.1% (95% CI -0.7 to 0.9), higher in 32 of 66 donors, adjusted p = 0.97
- cluster 2: 0.2% (95% CI -0.3 to 0.6), higher in 40 of 67 donors, adjusted p = 0.11
- cluster 3: 4.3% (95% CI 3.6 to 5.0), higher in 66 of 68 donors, adjusted p = 1.2e-11
- cluster 4: 3.3% (95% CI 2.5 to 4.2), higher in 63 of 70 donors, adjusted p = 1.8e-09
- cluster 5: 9.1% (95% CI 5.4 to 12.9), higher in 22 of 22 donors, adjusted p = 7.9e-07

## target cluster
- cluster: 5
- effect %: 8.6

## per-gene test
- donors with both clusters: 22
- genes tested: 1710
- significant: 590
- of these higher in target: 483

## random gene sets
- top list, largest cluster effect %: 8.6
- random sets: 200
- median largest effect %: 10.9
- 95th percentile %: 11.7
- empirical p (largest effect): 1.0
- median effect in the target cluster %: 10.9
- empirical p (target cluster): 1.0

## re-clustering
- runs: 5
- runs with positive effect and p < 0.05: 3
- effect range %: 0.0 to 9.8
