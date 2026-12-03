# Control scores for the gene-level tests of the PPRE score (generated; do not edit by hand)

## Part A: slopes of the gene-level effects on the score and on control scores (per SD; expression adjusted)

| contrast | PPRE | PPRE adj. length+GC | shuffled in length x GC classes (mean +- SD) | control scores (mean +- SD) | rank p vs controls, deviation from control mean (unadj. / adj.) | z vs controls (unadj. / adj.) | promoter GC | promoter length |
|---|---|---|---|---|---|---|---|---|
| cluster: 5 vs 0 | 0.034 | 0.220 | -0.125 +- 0.025 | -0.036 +- 0.067 | 0.321 / 0.190 | 1.0 / 1.3 | -1.305 | 0.755 |
| disease: arrhythmogenic right ventricular cardiomyopathy vs normal | -0.088 | 0.002 | -0.052 +- 0.012 | -0.084 +- 0.012 | 0.776 / 0.379 | -0.3 / -0.9 | -0.437 | -0.052 |
| disease: dilated cardiomyopathy vs normal | -0.010 | 0.047 | -0.027 +- 0.015 | -0.056 +- 0.016 | 0.004 / 0.004 | 2.8 / 2.8 | -0.345 | 0.116 |
| state: vCM1.0 vs other CM states | 0.041 | -0.097 | 0.083 +- 0.028 | 0.071 +- 0.038 | 0.463 / 0.663 | -0.8 / -0.5 | 0.642 | 0.098 |
| state: vCM1.1 vs other CM states | 0.538 | 0.043 | 0.337 +- 0.056 | 0.505 +- 0.115 | 0.756 / 0.511 | 0.3 / 0.7 | 2.347 | 0.449 |
| state: vCM1.2 vs other CM states | -0.334 | 0.016 | -0.242 +- 0.056 | -0.332 +- 0.127 | 0.988 / 0.844 | -0.0 / -0.2 | -1.843 | 0.063 |
| state: vCM1.3 vs other CM states | -0.004 | 0.343 | -0.239 +- 0.047 | -0.156 +- 0.107 | 0.176 / 0.092 | 1.4 / 1.7 | -2.345 | 1.212 |
| state: vCM2 vs other CM states | -0.157 | -0.072 | -0.065 +- 0.036 | -0.121 +- 0.039 | 0.385 / 0.283 | -1.0 / -1.1 | -0.407 | -0.101 |
| state: vCM3.0 vs other CM states | 0.098 | 0.025 | 0.057 +- 0.034 | 0.110 +- 0.022 | 0.639 / 0.790 | -0.5 / -0.3 | 0.378 | 0.015 |
| state: vCM3.1 vs other CM states | 0.077 | -0.001 | 0.056 +- 0.017 | 0.078 +- 0.008 | 0.910 / 0.896 | -0.1 / 0.1 | 0.452 | -0.090 |
| state: vCM4 vs other CM states | -0.249 | -0.323 | 0.044 +- 0.042 | -0.130 +- 0.055 | 0.028 / 0.002 | -2.2 / -4.0 | 1.264 | -1.849 |
| state: vCM5 vs other CM states | 0.037 | 0.023 | 0.015 +- 0.013 | 0.050 +- 0.006 | 0.058 / 0.858 | -2.0 / -0.2 | -0.097 | 0.335 |

Across the 9 state contrasts, the PPRE slope correlates with the promoter-GC slope at r = 0.59 and with the promoter-length slope at r = 0.43.
The correlation with the mean slope of the permuted-PWM controls is r = 0.96.

## Part B: co-variation with the receptors across donors (slope of the partial-Spearman z on the score, per SD)

| receptor | in scored list | PPRE (p) | PPRE adj. length+GC (p) | permuted-PWM controls (mean, min to max) | smallest detectable slope |
|---|---|---|---|---|---|
| PPARA | True | 0.0086 (0.0705) | 0.0049 (0.0145) | 0.0038 (-0.0019 to 0.0093) | 0.0133 |
| PPARD | True | 0.0151 (0.0015) | 0.0033 (0.1199) | 0.0112 (0.0077 to 0.0141) | 0.0131 |
| PPARG | True | -0.0015 (0.7471) | -0.0028 (0.1684) | 0.0007 (-0.0020 to 0.0031) | 0.0128 |
| RXRA | True | 0.0222 (0.0005) | 0.0018 (0.3868) | 0.0195 (0.0156 to 0.0228) | 0.0132 |
| RXRB | True | 0.0120 (0.0075) | 0.0012 (0.5742) | 0.0115 (0.0080 to 0.0142) | 0.0131 |
| RXRG | True | 0.0086 (0.0555) | 0.0027 (0.2134) | 0.0068 (0.0045 to 0.0092) | 0.0127 |
