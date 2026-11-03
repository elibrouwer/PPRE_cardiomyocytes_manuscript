# Re-normalised cardiomyocyte clustering (generated; do not edit by hand)

## Criteria that do not use the PPRE result

| variant | n_clusters | smallest_cluster | max_top_donor_share | min_effective_donors | cramers_v_donor | cramers_v_disease | eta2_depth | ari_nn_mean | ari_nn_min | ari_subsample_mean |
|---|---|---|---|---|---|---|---|---|---|---|
| atlas_pca | 5 | 5525 | 0.086 | 47.565 | 0.12 | 0.074 | 0.592 | 0.587 | 0.429 | 0.51 |
| renorm_harmony_noppre | 4 | 21039 | 0.075 | 48.779 | 0.149 | 0.056 | 0.478 | 0.452 | 0.368 | 0.472 |

Stability: ARI against the nn=40 clustering of the same variant (1 = identical). The old atlas-PCA clustering is the first row.

## PPRE genes per cluster (cluster minus the rest of the same donor, log2 CPM; reported, not used to choose)

| variant | cluster | n_donors | statistic | random_mean | random_sd | z | p_empirical | p_max_over_clusters |
|---|---|---|---|---|---|---|---|---|
| atlas_pca | 0 | 70 | -0.0286 | -0.0305 | 0.0012 | 1.5072 | 0.1266 | 0.2931 |
| atlas_pca | 1 | 68 | -0.0263 | -0.0274 | 0.0024 | 0.4362 | 0.6673 | 0.2931 |
| atlas_pca | 2 | 71 | -0.0354 | -0.0395 | 0.0024 | 1.7244 | 0.0838 | 0.2931 |
| atlas_pca | 3 | 70 | -0.0376 | -0.0345 | 0.0019 | -1.5822 | 0.1174 | 0.2931 |
| atlas_pca | 4 | 22 | 0.044 | 0.0459 | 0.0068 | -0.2927 | 0.7696 | 0.2931 |
| renorm_harmony_noppre | 0 | 73 | -0.0555 | -0.0585 | 0.0035 | 0.8659 | 0.3933 | 0.0008 |
| renorm_harmony_noppre | 1 | 69 | -0.0192 | -0.031 | 0.0032 | 3.6431 | 0.0008 | 0.0008 |
| renorm_harmony_noppre | 2 | 60 | -0.0734 | -0.0609 | 0.0057 | -2.2226 | 0.0278 | 0.0008 |
| renorm_harmony_noppre | 3 | 55 | 0.0389 | 0.0502 | 0.0076 | -1.4901 | 0.138 | 0.0008 |
| stored_leiden_final | 0 | 70 | -0.0506 | -0.0515 | 0.0016 | 0.5628 | 0.5779 | 0.3867 |
| stored_leiden_final | 1 | 66 | -0.0449 | -0.0473 | 0.003 | 0.7922 | 0.4287 | 0.3867 |
| stored_leiden_final | 2 | 68 | -0.0377 | -0.0346 | 0.0019 | -1.6487 | 0.0988 | 0.3867 |
| stored_leiden_final | 3 | 68 | -0.0222 | -0.0236 | 0.0023 | 0.6092 | 0.5449 | 0.3867 |
| stored_leiden_final | 4 | 71 | -0.0412 | -0.0437 | 0.0021 | 1.1892 | 0.241 | 0.3867 |
| stored_leiden_final | 5 | 22 | 0.0464 | 0.0481 | 0.0068 | -0.2467 | 0.804 | 0.3867 |
