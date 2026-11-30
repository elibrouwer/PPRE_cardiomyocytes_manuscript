# Control scores for the gene-level tests of the PPRE score (generated; do not edit by hand)

## Part A: slopes of the gene-level effects on the score and on control scores (per SD; expression adjusted)

| contrast | PPRE | PPRE adj. length+GC | shuffled in length x GC classes (mean +- SD) | control scores (mean +- SD) | rank p vs controls, deviation from control mean (unadj. / adj.) | z vs controls (unadj. / adj.) | promoter GC | promoter length |
|---|---|---|---|---|---|---|---|---|
| cluster: 5 vs 0 | -0.004 | 0.165 | -0.115 +- 0.024 | -0.036 +- 0.067 | 0.621 / 0.467 | 0.5 / 0.7 | -1.306 | 0.888 |
| disease: arrhythmogenic right ventricular cardiomyopathy vs normal | -0.081 | 0.014 | -0.047 +- 0.012 | -0.084 +- 0.012 | 0.832 / 0.990 | 0.2 / -0.0 | -0.438 | -0.032 |
| disease: dilated cardiomyopathy vs normal | -0.033 | 0.021 | -0.022 +- 0.015 | -0.056 +- 0.016 | 0.160 / 0.134 | 1.4 / 1.5 | -0.346 | 0.147 |
| state: vCM1.0 vs other CM states | 0.028 | -0.118 | 0.078 +- 0.028 | 0.071 +- 0.038 | 0.285 / 0.353 | -1.1 / -1.0 | 0.643 | 0.067 |
| state: vCM1.1 vs other CM states | 0.422 | -0.110 | 0.314 +- 0.050 | 0.505 +- 0.115 | 0.483 / 0.609 | -0.7 / -0.5 | 2.347 | 0.359 |
| state: vCM1.2 vs other CM states | -0.250 | 0.117 | -0.215 +- 0.056 | -0.332 +- 0.127 | 0.519 / 0.545 | 0.6 / 0.6 | -1.842 | 0.154 |
| state: vCM1.3 vs other CM states | -0.080 | 0.240 | -0.234 +- 0.047 | -0.156 +- 0.107 | 0.487 / 0.343 | 0.7 / 1.0 | -2.347 | 1.443 |
| state: vCM2 vs other CM states | -0.136 | -0.041 | -0.062 +- 0.036 | -0.121 +- 0.039 | 0.701 / 0.651 | -0.4 / -0.5 | -0.408 | -0.108 |
| state: vCM3.0 vs other CM states | 0.080 | 0.002 | 0.052 +- 0.037 | 0.110 +- 0.022 | 0.186 / 0.212 | -1.3 / -1.3 | 0.378 | -0.002 |
| state: vCM3.1 vs other CM states | 0.097 | 0.020 | 0.052 +- 0.018 | 0.078 +- 0.008 | 0.020 / 0.028 | 2.4 / 2.2 | 0.453 | -0.126 |
| state: vCM4 vs other CM states | -0.099 | -0.115 | 0.045 +- 0.041 | -0.130 +- 0.055 | 0.577 / 0.806 | 0.6 / -0.2 | 1.264 | -2.052 |
| state: vCM5 vs other CM states | 0.036 | 0.014 | 0.017 +- 0.012 | 0.050 +- 0.006 | 0.038 / 0.375 | -2.1 / -0.9 | -0.097 | 0.353 |

Across the 9 state contrasts, the PPRE slope correlates with the promoter-GC slope at r = 0.74 and with the promoter-length slope at r = 0.16.
The correlation with the mean slope of the permuted-PWM controls is r = 0.99.

## Part B: co-variation with the receptors across donors (slope of the partial-Spearman z on the score, per SD)

| receptor | in scored list | PPRE (p) | PPRE adj. length+GC (p) | permuted-PWM controls (mean, min to max) | smallest detectable slope |
|---|---|---|---|---|---|
| PPARA | True | 0.0030 (0.4618) | -0.0019 (0.2539) | 0.0038 (-0.0019 to 0.0093) | 0.0115 |
| PPARD | True | 0.0109 (0.0050) | -0.0029 (0.0985) | 0.0112 (0.0077 to 0.0141) | 0.0112 |
| PPARG | True | -0.0005 (0.8976) | -0.0021 (0.2334) | 0.0007 (-0.0020 to 0.0031) | 0.0112 |
| RXRA | True | 0.0188 (0.0005) | -0.0041 (0.0135) | 0.0195 (0.0156 to 0.0228) | 0.0113 |
| RXRB | True | 0.0127 (0.0030) | 0.0009 (0.6027) | 0.0115 (0.0080 to 0.0142) | 0.0115 |
| RXRG | True | 0.0074 (0.0605) | 0.0006 (0.7091) | 0.0068 (0.0045 to 0.0092) | 0.0111 |
