# Cluster tests

## donor level
- donors: 79
- Spearman rho of score with nuclei per donor: -0.027 (p = 0.81)

## clusters
- reference cluster: 0
- donors per cluster: {'0': 70, '1': 66, '2': 68, '3': 68, '4': 71, '5': 22}

## mixed model
- cluster 1: 0.4% (adjusted p = 0.58)
- cluster 2: 0.2% (adjusted p = 0.65)
- cluster 3: 4.4% (adjusted p = 6.3e-16)
- cluster 4: 3.9% (adjusted p = 7.8e-13)
- cluster 5: 9.8% (adjusted p = 3.4e-31)

## disease terms (log2)
- C(disease, Treatment(reference='normal'))[T.arrhythmogenic right ventricular cardiomyopathy]: 0.045 (p = 0.22)
- C(disease, Treatment(reference='normal'))[T.dilated cardiomyopathy]: 0.042 (p = 0.06)
- C(disease, Treatment(reference='normal'))[T.non-compaction cardiomyopathy]: -0.036 (p = 0.67)

## target cluster
- cluster: 5
- effect %: 9.8

## per-gene test
- donors with both clusters: 22
- genes tested: 1683
- significant: 622
- of these higher in target: 514

## random gene sets
- top list, largest cluster effect %: 9.8
- random sets: 200
- median largest effect %: 11.4
- 95th percentile %: 12.1
- empirical p (largest effect): 1.0
- median effect in the target cluster %: 11.4
- empirical p (target cluster): 1.0

## re-clustering
- runs: 5
- runs with positive effect and p < 0.05: 3
- effect range %: 0.0 to 11.3
