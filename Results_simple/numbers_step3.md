# Cluster tests

## donor level
- donors: 79
- Spearman rho of score with nuclei per donor: 0.001 (p = 1)

## clusters
- reference cluster: 0
- donors per cluster: {'0': 70, '1': 66, '2': 68, '3': 68, '4': 71, '5': 22}

## mixed model
- cluster 1: 0.2% (adjusted p = 0.79)
- cluster 2: 0.3% (adjusted p = 0.79)
- cluster 3: 4.4% (adjusted p = 5.8e-15)
- cluster 4: 3.7% (adjusted p = 2.6e-11)
- cluster 5: 10.0% (adjusted p = 2e-30)

## disease terms (log2)
- C(disease, Treatment(reference='normal'))[T.arrhythmogenic right ventricular cardiomyopathy]: 0.040 (p = 0.27)
- C(disease, Treatment(reference='normal'))[T.dilated cardiomyopathy]: 0.037 (p = 0.10)
- C(disease, Treatment(reference='normal'))[T.non-compaction cardiomyopathy]: -0.035 (p = 0.67)

## target cluster
- cluster: 5
- effect %: 10.0

## per-gene test
- donors with both clusters: 22
- genes tested: 1676
- significant: 606
- of these higher in target: 507

## random gene sets
- top list, largest cluster effect %: 10.0
- random sets: 200
- median largest effect %: 11.4
- 95th percentile %: 12.4
- empirical p (largest effect): 1.0
- median effect in the target cluster %: 11.4
- empirical p (target cluster): 1.0

## re-clustering
- runs: 5
- runs with positive effect and p < 0.05: 3
- effect range %: 0.0 to 11.5
