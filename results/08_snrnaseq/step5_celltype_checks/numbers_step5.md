# Cell-type checks

## 1. top list against random gene sets
- cardiac neuron: n_nuclei_used = 9.59e+03, excess_over_random = 0.00841, z = 2.29
- endothelial cell: n_nuclei_used = 2e+04, excess_over_random = 0.00827, z = 2.55
- lymphocyte: n_nuclei_used = 1.67e+04, excess_over_random = 0.00749, z = 1.97
- myeloid cell: n_nuclei_used = 2e+04, excess_over_random = 0.00437, z = 1.03
- adipocyte: n_nuclei_used = 2.58e+03, excess_over_random = 0.00306, z = 0.691
- unknown: n_nuclei_used = 2e+04, excess_over_random = 0.00256, z = 1.01
- mast cell: n_nuclei_used = 2.11e+03, excess_over_random = 0.000116, z = 0.0317
- cardiac muscle cell: n_nuclei_used = 2e+04, excess_over_random = -0.000262, z = -0.0657
- fibroblast of cardiac tissue: n_nuclei_used = 2e+04, excess_over_random = -0.00041, z = -0.12
- mural cell: n_nuclei_used = 2e+04, excess_over_random = -0.0045, z = -1.18

## 2. depth
- myeloid cell: median_depth = 2e+03, median_remainder_after_depth = 0.00833, spearman_score_vs_depth_within_type = 0.892
- endothelial cell: median_depth = 1.39e+03, median_remainder_after_depth = 0.00676, spearman_score_vs_depth_within_type = 0.896
- cardiac neuron: median_depth = 1.45e+03, median_remainder_after_depth = 0.00496, spearman_score_vs_depth_within_type = 0.916
- lymphocyte: median_depth = 1.09e+03, median_remainder_after_depth = 0.00398, spearman_score_vs_depth_within_type = 0.798
- unknown: median_depth = 2.42e+03, median_remainder_after_depth = 0.00293, spearman_score_vs_depth_within_type = 0.894
- fibroblast of cardiac tissue: median_depth = 2.21e+03, median_remainder_after_depth = 0.00292, spearman_score_vs_depth_within_type = 0.917
- adipocyte: median_depth = 4.26e+03, median_remainder_after_depth = 0.00021, spearman_score_vs_depth_within_type = 0.886
- mast cell: median_depth = 1.02e+03, median_remainder_after_depth = -0.00604, spearman_score_vs_depth_within_type = 0.814
- mural cell: median_depth = 1.51e+03, median_remainder_after_depth = -0.0107, spearman_score_vs_depth_within_type = 0.823
- cardiac muscle cell: median_depth = 5.27e+03, median_remainder_after_depth = -0.0157, spearman_score_vs_depth_within_type = 0.82

## 3. donor level (donors with >= 20 nuclei)
- cardiac muscle cell: donors = 71, median_donor_score = 0.145, median_CM_marker_expression = 2.44
- adipocyte: donors = 30, median_donor_score = 0.145, median_CM_marker_expression = 0.292
- unknown: donors = 79, median_donor_score = 0.133, median_CM_marker_expression = 0.852
- fibroblast of cardiac tissue: donors = 78, median_donor_score = 0.131, median_CM_marker_expression = 0.334
- myeloid cell: donors = 77, median_donor_score = 0.127, median_CM_marker_expression = 0.342
- cardiac neuron: donors = 72, median_donor_score = 0.118, median_CM_marker_expression = 0.454
- endothelial cell: donors = 79, median_donor_score = 0.115, median_CM_marker_expression = 0.475
- lymphocyte: donors = 73, median_donor_score = 0.101, median_CM_marker_expression = 0.419
- mural cell: donors = 79, median_donor_score = 0.1, median_CM_marker_expression = 0.394
- mast cell: donors = 26, median_donor_score = 0.0901, median_CM_marker_expression = 0.366

## 3. adipocyte against cardiomyocyte, same donor
- donors with both: 29
- adipocyte higher in: 17 donors
- Wilcoxon p: 0.0138
