# Cell-type checks

## 1. top list against random gene sets
- endothelial cell: n_nuclei_used = 2e+04, excess_over_random = 0.0208, z = 5.4
- cardiac neuron: n_nuclei_used = 9.59e+03, excess_over_random = 0.0207, z = 4.8
- adipocyte: n_nuclei_used = 2.58e+03, excess_over_random = 0.0204, z = 4.4
- unknown: n_nuclei_used = 2e+04, excess_over_random = 0.0156, z = 5.02
- lymphocyte: n_nuclei_used = 1.67e+04, excess_over_random = 0.0146, z = 4.21
- cardiac muscle cell: n_nuclei_used = 2e+04, excess_over_random = 0.0138, z = 3.01
- fibroblast of cardiac tissue: n_nuclei_used = 2e+04, excess_over_random = 0.013, z = 3.18
- myeloid cell: n_nuclei_used = 2e+04, excess_over_random = 0.0129, z = 3.04
- mast cell: n_nuclei_used = 2.11e+03, excess_over_random = 0.00918, z = 2.61
- mural cell: n_nuclei_used = 2e+04, excess_over_random = 0.00675, z = 1.7

## 2. depth
- endothelial cell: median_depth = 1.39e+03, median_remainder_after_depth = 0.00933, spearman_score_vs_depth_within_type = 0.912
- cardiac neuron: median_depth = 1.45e+03, median_remainder_after_depth = 0.00709, spearman_score_vs_depth_within_type = 0.93
- myeloid cell: median_depth = 2e+03, median_remainder_after_depth = 0.00537, spearman_score_vs_depth_within_type = 0.903
- fibroblast of cardiac tissue: median_depth = 2.21e+03, median_remainder_after_depth = 0.00479, spearman_score_vs_depth_within_type = 0.929
- unknown: median_depth = 2.42e+03, median_remainder_after_depth = 0.00359, spearman_score_vs_depth_within_type = 0.904
- adipocyte: median_depth = 4.26e+03, median_remainder_after_depth = 0.00252, spearman_score_vs_depth_within_type = 0.892
- lymphocyte: median_depth = 1.09e+03, median_remainder_after_depth = 0.00112, spearman_score_vs_depth_within_type = 0.82
- mast cell: median_depth = 1.02e+03, median_remainder_after_depth = -0.00715, spearman_score_vs_depth_within_type = 0.824
- mural cell: median_depth = 1.51e+03, median_remainder_after_depth = -0.00962, spearman_score_vs_depth_within_type = 0.844
- cardiac muscle cell: median_depth = 5.27e+03, median_remainder_after_depth = -0.0158, spearman_score_vs_depth_within_type = 0.817

## 3. donor level (donors with >= 20 nuclei)
- adipocyte: donors = 30, median_donor_score = 0.174, median_CM_marker_expression = 0.292
- cardiac muscle cell: donors = 71, median_donor_score = 0.171, median_CM_marker_expression = 2.44
- fibroblast of cardiac tissue: donors = 78, median_donor_score = 0.155, median_CM_marker_expression = 0.334
- unknown: donors = 79, median_donor_score = 0.154, median_CM_marker_expression = 0.852
- myeloid cell: donors = 77, median_donor_score = 0.144, median_CM_marker_expression = 0.342
- cardiac neuron: donors = 72, median_donor_score = 0.139, median_CM_marker_expression = 0.454
- endothelial cell: donors = 79, median_donor_score = 0.136, median_CM_marker_expression = 0.475
- mural cell: donors = 79, median_donor_score = 0.121, median_CM_marker_expression = 0.394
- lymphocyte: donors = 73, median_donor_score = 0.114, median_CM_marker_expression = 0.419
- mast cell: donors = 26, median_donor_score = 0.105, median_CM_marker_expression = 0.366

## 3. adipocyte against cardiomyocyte, same donor
- donors with both: 29
- adipocyte higher in: 20 donors
- Wilcoxon p: 0.00444
