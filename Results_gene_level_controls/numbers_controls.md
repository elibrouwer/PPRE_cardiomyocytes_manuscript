# Control scores for the gene-level tests of the PPRE score (generated; do not edit by hand)

## Part A: slopes of the gene-level effects on the score and on control scores (per SD; expression adjusted)

| contrast | PPRE | PPRE adj. length+GC | shuffled in length x GC classes (mean +- SD) | permuted-PWM controls (mean +- SD) | promoter GC | promoter length |
|---|---|---|---|---|---|---|
| cluster: 5 vs 0 | -0.046 | 0.112 | -0.122 +- 0.029 | 0.208 +- 0.021 | -1.295 | 0.877 |
| disease: arrhythmogenic right ventricular cardiomyopathy vs normal | -0.111 | 0.010 | -0.087 +- 0.013 | -0.055 +- 0.005 | -0.449 | -0.046 |
| disease: dilated cardiomyopathy vs normal | -0.033 | 0.033 | -0.046 +- 0.016 | 0.000 +- 0.009 | -0.350 | 0.118 |
| state: vCM1.0 vs other CM states | 0.044 | -0.135 | 0.123 +- 0.028 | -0.190 +- 0.023 | 0.654 | 0.028 |
| state: vCM1.1 vs other CM states | 0.677 | 0.013 | 0.548 +- 0.056 | -0.303 +- 0.033 | 2.403 | 0.372 |
| state: vCM1.2 vs other CM states | -0.402 | 0.032 | -0.373 +- 0.056 | 0.384 +- 0.031 | -1.902 | 0.194 |
| state: vCM1.3 vs other CM states | -0.159 | 0.160 | -0.250 +- 0.047 | 0.211 +- 0.031 | -2.335 | 1.385 |
| state: vCM2 vs other CM states | -0.166 | -0.041 | -0.101 +- 0.038 | -0.399 +- 0.025 | -0.432 | -0.115 |
| state: vCM3.0 vs other CM states | 0.112 | 0.017 | 0.082 +- 0.036 | 0.128 +- 0.025 | 0.410 | -0.020 |
| state: vCM3.1 vs other CM states | 0.117 | 0.030 | 0.070 +- 0.018 | 0.101 +- 0.013 | 0.459 | -0.120 |
| state: vCM4 vs other CM states | -0.122 | -0.047 | -0.042 +- 0.044 | -0.015 +- 0.033 | 1.221 | -1.946 |
| state: vCM5 vs other CM states | 0.036 | -0.010 | 0.037 +- 0.013 | 0.074 +- 0.008 | -0.101 | 0.357 |

Across the 9 state contrasts, the PPRE slope correlates with the promoter-GC slope at r = 0.80 and with the promoter-length slope at r = 0.10.
The correlation with the mean slope of the permuted-PWM controls is r = -0.50.

## Part B: co-variation with the receptors across donors (slope of the partial-Spearman z on the score, per SD)

| receptor | in scored list | PPRE (p) | PPRE adj. length+GC (p) | permuted-PWM controls (mean, min to max) | smallest detectable slope |
|---|---|---|---|---|---|
| PPARA | True | 0.0059 (0.2419) | -0.0009 (0.6287) | -0.0107 (-0.0120 to -0.0097) | 0.0142 |
| PPARD | True | 0.0146 (0.0025) | -0.0038 (0.0400) | 0.0046 (0.0035 to 0.0056) | 0.0147 |
| PPARG | True | -0.0025 (0.6532) | -0.0046 (0.0145) | -0.0041 (-0.0055 to -0.0028) | 0.0143 |
| RXRA | True | 0.0249 (0.0005) | -0.0046 (0.0100) | 0.0073 (0.0047 to 0.0089) | 0.0149 |
| RXRB | False | 0.0159 (0.0025) | 0.0009 (0.6172) | 0.0066 (0.0047 to 0.0078) | 0.0142 |
| RXRG | True | 0.0084 (0.0975) | -0.0006 (0.7196) | 0.0052 (0.0042 to 0.0063) | 0.0144 |
