# Gene-level tests of the PPRE score on the atlas (generated; do not edit by hand)

Primary contrast, fixed in advance: vCM1.3 vs the other cardiomyocyte states (donor-paired, with covariates). Everything else is secondary.
Covariate columns used: {'sex': 'sex', 'age': 'development_stage', 'region': 'tissue', 'genotype': 'Primary.Genetic.Diagnosis'}. Donor-level permutations: 10000 (sign flips for paired contrasts, label shuffles for disease and receptors). Top list: first 2000 genes of the score file.
Calibration with shuffled disease labels: p < 0.05 in 7% of 30 runs (expected about 5%).

## Slope of the gene-level t on the PPRE score (per SD of the score, expression adjusted)

- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | covariates: slope -0.111, p = 0.0217; smallest detectable slope (80% power) 0.137; top list mean adjusted t -0.094, p = 0.1660; known targets mean adjusted t 0.02, p = 0.9784
- disease: dilated cardiomyopathy vs normal | covariates: slope -0.033, p = 0.4283; smallest detectable slope (80% power) 0.116; top list mean adjusted t -0.043, p = 0.5018; known targets mean adjusted t -0.99, p = 0.1808
- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | no covariates: slope -0.122, p = 0.0066; smallest detectable slope (80% power) 0.127; top list mean adjusted t -0.127, p = 0.0529; known targets mean adjusted t 0.21, p = 0.7894
- disease: dilated cardiomyopathy vs normal | no covariates: slope -0.049, p = 0.2434; smallest detectable slope (80% power) 0.116; top list mean adjusted t -0.069, p = 0.2858; known targets mean adjusted t -0.97, p = 0.1664
- state: vCM1.0 vs other CM states | covariates: slope 0.044, p = 0.0127; smallest detectable slope (80% power) 0.050; top list mean adjusted t 0.080, p = 0.0144; known targets mean adjusted t -0.83, p = 0.0430
- state: vCM1.0 vs other CM states | no covariates: slope 0.038, p = 0.0424; smallest detectable slope (80% power) 0.053; top list mean adjusted t 0.067, p = 0.0817; known targets mean adjusted t -0.80, p = 0.0673
- state: vCM1.1 vs other CM states | covariates: slope 0.676, p = 0.0001; smallest detectable slope (80% power) 0.168; top list mean adjusted t 0.847, p = 0.0001; known targets mean adjusted t 4.79, p = 0.0001
- state: vCM1.1 vs other CM states | no covariates: slope 0.603, p = 0.0001; smallest detectable slope (80% power) 0.151; top list mean adjusted t 0.757, p = 0.0001; known targets mean adjusted t 3.96, p = 0.0001
- state: vCM1.2 vs other CM states | covariates: slope -0.402, p = 0.0001; smallest detectable slope (80% power) 0.099; top list mean adjusted t -0.411, p = 0.0001; known targets mean adjusted t -7.02, p = 0.0001
- state: vCM1.2 vs other CM states | no covariates: slope -0.313, p = 0.0001; smallest detectable slope (80% power) 0.098; top list mean adjusted t -0.314, p = 0.0001; known targets mean adjusted t -5.53, p = 0.0001
- state: vCM1.3 vs other CM states | covariates [PRIMARY]: slope -0.159, p = 0.0001; smallest detectable slope (80% power) 0.053; top list mean adjusted t -0.166, p = 0.0001; known targets mean adjusted t -4.84, p = 0.0001
- state: vCM1.3 vs other CM states | no covariates: slope -0.147, p = 0.0001; smallest detectable slope (80% power) 0.063; top list mean adjusted t -0.167, p = 0.0001; known targets mean adjusted t -3.97, p = 0.0001
- state: vCM2 vs other CM states | covariates: slope -0.166, p = 0.0001; smallest detectable slope (80% power) 0.068; top list mean adjusted t -0.343, p = 0.0001; known targets mean adjusted t 2.99, p = 0.0001
- state: vCM2 vs other CM states | no covariates: slope -0.155, p = 0.0001; smallest detectable slope (80% power) 0.068; top list mean adjusted t -0.331, p = 0.0001; known targets mean adjusted t 2.85, p = 0.0001
- state: vCM3.0 vs other CM states | covariates: slope 0.112, p = 0.0001; smallest detectable slope (80% power) 0.053; top list mean adjusted t 0.172, p = 0.0001; known targets mean adjusted t -2.56, p = 0.0001
- state: vCM3.0 vs other CM states | no covariates: slope 0.101, p = 0.0001; smallest detectable slope (80% power) 0.054; top list mean adjusted t 0.151, p = 0.0001; known targets mean adjusted t -2.65, p = 0.0001
- state: vCM3.1 vs other CM states | covariates: slope 0.117, p = 0.0001; smallest detectable slope (80% power) 0.072; top list mean adjusted t 0.192, p = 0.0001; known targets mean adjusted t 3.97, p = 0.0001
- state: vCM3.1 vs other CM states | no covariates: slope 0.112, p = 0.0001; smallest detectable slope (80% power) 0.079; top list mean adjusted t 0.168, p = 0.0001; known targets mean adjusted t 3.24, p = 0.0001
- state: vCM4 vs other CM states | covariates: slope -0.122, p = 0.0001; smallest detectable slope (80% power) 0.068; top list mean adjusted t -0.117, p = 0.0004; known targets mean adjusted t 3.67, p = 0.0001
- state: vCM4 vs other CM states | no covariates: slope -0.127, p = 0.0001; smallest detectable slope (80% power) 0.067; top list mean adjusted t -0.135, p = 0.0002; known targets mean adjusted t 3.71, p = 0.0001
- state: vCM5 vs other CM states | covariates: slope 0.036, p = 0.0362; smallest detectable slope (80% power) 0.048; top list mean adjusted t 0.016, p = 0.5084; known targets mean adjusted t -0.65, p = 0.1084
- state: vCM5 vs other CM states | no covariates: slope 0.036, p = 0.0354; smallest detectable slope (80% power) 0.048; top list mean adjusted t 0.016, p = 0.5014; known targets mean adjusted t -0.65, p = 0.1044
- cluster: 5 vs 0 | covariates: slope -0.046, p = 0.0175; smallest detectable slope (80% power) 0.057; top list mean adjusted t -0.042, p = 0.2236; known targets mean adjusted t -2.89, p = 0.0001
- cluster: 5 vs 0 | no covariates: slope -0.030, p = 0.2359; smallest detectable slope (80% power) 0.069; top list mean adjusted t -0.080, p = 0.0438; known targets mean adjusted t -2.00, p = 0.0001

## Co-variation with the receptors across donors (partial Spearman, Fisher z, slope on the score)

- PPARA: slope 0.0059, p = 0.2621; top list mean adjusted z 0.0031, p = 0.6961
- PPARD: slope 0.0146, p = 0.0048; top list mean adjusted z 0.0168, p = 0.0346
- RXRA: slope 0.0249, p = 0.0001; top list mean adjusted z 0.0341, p = 0.0001
- RXRG: slope 0.0085, p = 0.1075; top list mean adjusted z 0.0144, p = 0.0711

## Spike-in (detection rate of the slope test, p < 0.05; the 0% row is the false-positive rate)

- +0% on the top list: 4% of 50 bootstrap repeats
- +2% on the top list: 100% of 50 bootstrap repeats
- +5% on the top list: 100% of 50 bootstrap repeats
- +10% on the top list: 100% of 50 bootstrap repeats