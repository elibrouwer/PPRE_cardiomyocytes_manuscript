# Cell-type checks

## 1. top list against random gene sets
- lymphocyte: n_nuclei_used = 1.67e+04, excess_over_random = 0.00959, z = 2.73
- mast cell: n_nuclei_used = 2.11e+03, excess_over_random = 0.00653, z = 1.64
- myeloid cell: n_nuclei_used = 2e+04, excess_over_random = 0.00643, z = 1.5
- endothelial cell: n_nuclei_used = 2e+04, excess_over_random = 0.00573, z = 1.53
- adipocyte: n_nuclei_used = 2.58e+03, excess_over_random = 0.0043, z = 0.969
- unknown: n_nuclei_used = 2e+04, excess_over_random = 4.94e-05, z = 0.0172
- cardiac neuron: n_nuclei_used = 9.59e+03, excess_over_random = -0.00135, z = -0.321
- cardiac muscle cell: n_nuclei_used = 2e+04, excess_over_random = -0.0037, z = -0.843
- mural cell: n_nuclei_used = 2e+04, excess_over_random = -0.00506, z = -1.32
- fibroblast of cardiac tissue: n_nuclei_used = 2e+04, excess_over_random = -0.00553, z = -1.35

## 2. depth
- myeloid cell: median_depth = 2e+03, median_remainder_after_depth = 0.0127, spearman_score_vs_depth_within_type = 0.895
- lymphocyte: median_depth = 1.09e+03, median_remainder_after_depth = 0.00656, spearman_score_vs_depth_within_type = 0.801
- endothelial cell: median_depth = 1.39e+03, median_remainder_after_depth = 0.00543, spearman_score_vs_depth_within_type = 0.905
- adipocyte: median_depth = 4.26e+03, median_remainder_after_depth = 0.00306, spearman_score_vs_depth_within_type = 0.891
- unknown: median_depth = 2.42e+03, median_remainder_after_depth = 0.00306, spearman_score_vs_depth_within_type = 0.887
- mast cell: median_depth = 1.02e+03, median_remainder_after_depth = 0.0013, spearman_score_vs_depth_within_type = 0.833
- fibroblast of cardiac tissue: median_depth = 2.21e+03, median_remainder_after_depth = -0.000188, spearman_score_vs_depth_within_type = 0.918
- cardiac neuron: median_depth = 1.45e+03, median_remainder_after_depth = -0.00141, spearman_score_vs_depth_within_type = 0.919
- mural cell: median_depth = 1.51e+03, median_remainder_after_depth = -0.00996, spearman_score_vs_depth_within_type = 0.836
- cardiac muscle cell: median_depth = 5.27e+03, median_remainder_after_depth = -0.0169, spearman_score_vs_depth_within_type = 0.821

## 3. donor level (donors with >= 20 nuclei)
- adipocyte: donors = 30, median_donor_score = 0.151, median_CM_marker_expression = 0.292
- cardiac muscle cell: donors = 71, median_donor_score = 0.146, median_CM_marker_expression = 2.44
- unknown: donors = 79, median_donor_score = 0.135, median_CM_marker_expression = 0.852
- myeloid cell: donors = 77, median_donor_score = 0.133, median_CM_marker_expression = 0.342
- fibroblast of cardiac tissue: donors = 78, median_donor_score = 0.131, median_CM_marker_expression = 0.334
- endothelial cell: donors = 79, median_donor_score = 0.116, median_CM_marker_expression = 0.475
- cardiac neuron: donors = 72, median_donor_score = 0.113, median_CM_marker_expression = 0.454
- lymphocyte: donors = 73, median_donor_score = 0.106, median_CM_marker_expression = 0.419
- mural cell: donors = 79, median_donor_score = 0.103, median_CM_marker_expression = 0.394
- mast cell: donors = 26, median_donor_score = 0.0998, median_CM_marker_expression = 0.366

## 3. adipocyte against cardiomyocyte, same donor
- donors with both: 29
- adipocyte higher in: 25 donors
- Wilcoxon p: 0.000242
