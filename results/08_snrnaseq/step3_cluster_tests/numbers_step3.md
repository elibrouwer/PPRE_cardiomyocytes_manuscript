# Cluster tests

## donor level
- donors: 79
- Spearman rho of score with nuclei per donor: 0.001 (p = 0.99)

## clusters
- reference cluster: 0
- donors per cluster: {'0': 70, '1': 66, '2': 68, '3': 68, '4': 71, '5': 22}

## mixed model
- cluster 1: 0.0% (adjusted p = 0.99)
- cluster 2: 0.3% (adjusted p = 0.8)
- cluster 3: 4.5% (adjusted p = 2.2e-15)
- cluster 4: 3.7% (adjusted p = 3.1e-11)
- cluster 5: 10.1% (adjusted p = 2e-30)

## disease terms (log2)
- C(disease, Treatment(reference='normal'))[T.arrhythmogenic right ventricular cardiomyopathy]: 0.042 (p = 0.25)
- C(disease, Treatment(reference='normal'))[T.dilated cardiomyopathy]: 0.038 (p = 0.09)
- C(disease, Treatment(reference='normal'))[T.non-compaction cardiomyopathy]: -0.033 (p = 0.69)

## target cluster
- cluster: 5
- effect %: 10.1

## per-gene test
- donors with both clusters: 22
- genes tested: 1678
- significant: 606
- of these higher in target: 508

## random gene sets
- top list, largest cluster effect %: 10.1
- random sets: 200
- median largest effect %: 10.8
- 95th percentile %: 11.7
- empirical p (largest effect): 0.9254
- median effect in the target cluster %: 10.8
- empirical p (target cluster): 0.9254

## re-clustering
- runs: 5
- runs with positive effect and p < 0.05: 3
- effect range %: 0.0 to 11.5
