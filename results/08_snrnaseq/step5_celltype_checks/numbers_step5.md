# Cell-type checks

## 1. top list against random gene sets
- endothelial cell: n_nuclei_used = 2e+04, excess_over_random = 0.0101, z = 3.26
- lymphocyte: n_nuclei_used = 1.67e+04, excess_over_random = 0.00919, z = 2.99
- cardiac neuron: n_nuclei_used = 9.59e+03, excess_over_random = 0.00785, z = 2.29
- myeloid cell: n_nuclei_used = 2e+04, excess_over_random = 0.00518, z = 1.33
- unknown: n_nuclei_used = 2e+04, excess_over_random = 0.00374, z = 1.55
- cardiac muscle cell: n_nuclei_used = 2e+04, excess_over_random = 0.00253, z = 0.57
- mast cell: n_nuclei_used = 2.11e+03, excess_over_random = 0.00251, z = 0.688
- adipocyte: n_nuclei_used = 2.58e+03, excess_over_random = 0.00213, z = 0.506
- fibroblast of cardiac tissue: n_nuclei_used = 2e+04, excess_over_random = -0.00176, z = -0.46
- mural cell: n_nuclei_used = 2e+04, excess_over_random = -0.0036, z = -1.14

## 2. depth
- myeloid cell: median_depth = 2e+03, median_remainder_after_depth = 0.00858, spearman_score_vs_depth_within_type = 0.89
- endothelial cell: median_depth = 1.39e+03, median_remainder_after_depth = 0.0074, spearman_score_vs_depth_within_type = 0.894
- lymphocyte: median_depth = 1.09e+03, median_remainder_after_depth = 0.00476, spearman_score_vs_depth_within_type = 0.797
- cardiac neuron: median_depth = 1.45e+03, median_remainder_after_depth = 0.00413, spearman_score_vs_depth_within_type = 0.917
- unknown: median_depth = 2.42e+03, median_remainder_after_depth = 0.00315, spearman_score_vs_depth_within_type = 0.896
- fibroblast of cardiac tissue: median_depth = 2.21e+03, median_remainder_after_depth = 0.000687, spearman_score_vs_depth_within_type = 0.915
- adipocyte: median_depth = 4.26e+03, median_remainder_after_depth = -0.00139, spearman_score_vs_depth_within_type = 0.886
- mast cell: median_depth = 1.02e+03, median_remainder_after_depth = -0.00461, spearman_score_vs_depth_within_type = 0.815
- mural cell: median_depth = 1.51e+03, median_remainder_after_depth = -0.0106, spearman_score_vs_depth_within_type = 0.822
- cardiac muscle cell: median_depth = 5.27e+03, median_remainder_after_depth = -0.0144, spearman_score_vs_depth_within_type = 0.82

## 3. donor level (donors with >= 20 nuclei)
- cardiac muscle cell: donors = 71, median_donor_score = 0.146, median_CM_marker_expression = 2.44
- adipocyte: donors = 30, median_donor_score = 0.142, median_CM_marker_expression = 0.292
- unknown: donors = 79, median_donor_score = 0.132, median_CM_marker_expression = 0.852
- fibroblast of cardiac tissue: donors = 78, median_donor_score = 0.13, median_CM_marker_expression = 0.334
- myeloid cell: donors = 77, median_donor_score = 0.127, median_CM_marker_expression = 0.342
- cardiac neuron: donors = 72, median_donor_score = 0.117, median_CM_marker_expression = 0.454
- endothelial cell: donors = 79, median_donor_score = 0.115, median_CM_marker_expression = 0.475
- lymphocyte: donors = 73, median_donor_score = 0.102, median_CM_marker_expression = 0.419
- mural cell: donors = 79, median_donor_score = 0.1, median_CM_marker_expression = 0.394
- mast cell: donors = 26, median_donor_score = 0.0928, median_CM_marker_expression = 0.366

## 3. adipocyte against cardiomyocyte, same donor
- donors with both: 29
- adipocyte higher in: 17 donors
- Wilcoxon p: 0.0455
