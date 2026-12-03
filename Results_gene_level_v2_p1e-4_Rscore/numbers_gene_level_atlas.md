# Gene-level tests of the PPRE score on the atlas (generated; do not edit by hand)

Primary contrast, fixed in advance: vCM1.3 vs the other cardiomyocyte states (donor-paired, with covariates). Everything else is secondary.
Covariate columns used: {'sex': 'sex', 'age': 'development_stage', 'region': 'tissue', 'genotype': 'Primary.Genetic.Diagnosis'}. Donor-level permutations: 10000 (sign flips for paired contrasts, label shuffles for disease and receptors). Top list: first 2000 genes of the score file.
Calibration with shuffled disease labels: p < 0.05 in 0% of 30 runs (expected about 5%).

## Slope of the gene-level t on the PPRE score (per SD of the score; adjusted for expression and for promoter length and GC; BH and Holm over the covariate models)

- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | covariates: slope 0.002 (without the length/GC adjustment -0.088), p = 0.9155, BH 0.9155, Holm 1.0000; smallest detectable slope (80% power) 0.048; top list mean adjusted t 0.092, p = 0.0008; known targets mean adjusted t 0.21, p = 0.7810
- disease: dilated cardiomyopathy vs normal | covariates: slope 0.047 (without the length/GC adjustment -0.010), p = 0.0110, BH 0.0189, Holm 0.0660; smallest detectable slope (80% power) 0.052; top list mean adjusted t 0.087, p = 0.0016; known targets mean adjusted t -0.76, p = 0.2892
- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | no covariates: slope 0.002 (without the length/GC adjustment -0.093), p = 0.9002; smallest detectable slope (80% power) 0.044; top list mean adjusted t 0.077, p = 0.0004; known targets mean adjusted t 0.44, p = 0.5685
- disease: dilated cardiomyopathy vs normal | no covariates: slope 0.032 (without the length/GC adjustment -0.024), p = 0.1003; smallest detectable slope (80% power) 0.055; top list mean adjusted t 0.068, p = 0.0250; known targets mean adjusted t -0.73, p = 0.2821
- state: vCM1.0 vs other CM states | covariates: slope -0.097 (without the length/GC adjustment 0.041), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.035; top list mean adjusted t -0.115, p = 0.0001; known targets mean adjusted t -1.06, p = 0.0065
- state: vCM1.0 vs other CM states | no covariates: slope -0.089 (without the length/GC adjustment 0.033), p = 0.0001; smallest detectable slope (80% power) 0.034; top list mean adjusted t -0.106, p = 0.0001; known targets mean adjusted t -1.00, p = 0.0163
- state: vCM1.1 vs other CM states | covariates: slope 0.043 (without the length/GC adjustment 0.538), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.028; top list mean adjusted t -0.122, p = 0.0001; known targets mean adjusted t 3.78, p = 0.0001
- state: vCM1.1 vs other CM states | no covariates: slope 0.036 (without the length/GC adjustment 0.484), p = 0.0003; smallest detectable slope (80% power) 0.029; top list mean adjusted t -0.109, p = 0.0001; known targets mean adjusted t 3.07, p = 0.0001
- state: vCM1.2 vs other CM states | covariates: slope 0.016 (without the length/GC adjustment -0.334), p = 0.0600, BH 0.0800, Holm 0.2400; smallest detectable slope (80% power) 0.024; top list mean adjusted t 0.239, p = 0.0001; known targets mean adjusted t -6.07, p = 0.0001
- state: vCM1.2 vs other CM states | no covariates: slope 0.029 (without the length/GC adjustment -0.259), p = 0.0013; smallest detectable slope (80% power) 0.027; top list mean adjusted t 0.221, p = 0.0001; known targets mean adjusted t -4.75, p = 0.0001
- state: vCM1.3 vs other CM states | covariates [PRIMARY]: slope 0.342 (without the length/GC adjustment -0.005), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.092; top list mean adjusted t 0.478, p = 0.0001; known targets mean adjusted t -3.27, p = 0.0001
- state: vCM1.3 vs other CM states | no covariates: slope 0.302 (without the length/GC adjustment -0.009), p = 0.0001; smallest detectable slope (80% power) 0.083; top list mean adjusted t 0.428, p = 0.0001; known targets mean adjusted t -2.56, p = 0.0001
- state: vCM2 vs other CM states | covariates: slope -0.072 (without the length/GC adjustment -0.158), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.038; top list mean adjusted t -0.123, p = 0.0001; known targets mean adjusted t 3.08, p = 0.0001
- state: vCM2 vs other CM states | no covariates: slope -0.065 (without the length/GC adjustment -0.147), p = 0.0001; smallest detectable slope (80% power) 0.035; top list mean adjusted t -0.117, p = 0.0001; known targets mean adjusted t 2.94, p = 0.0001
- state: vCM3.0 vs other CM states | covariates: slope 0.025 (without the length/GC adjustment 0.098), p = 0.0160, BH 0.0240, Holm 0.0800; smallest detectable slope (80% power) 0.030; top list mean adjusted t -0.007, p = 0.7346; known targets mean adjusted t -2.69, p = 0.0001
- state: vCM3.0 vs other CM states | no covariates: slope 0.018 (without the length/GC adjustment 0.087), p = 0.1154; smallest detectable slope (80% power) 0.032; top list mean adjusted t -0.025, p = 0.3076; known targets mean adjusted t -2.77, p = 0.0001
- state: vCM3.1 vs other CM states | covariates: slope -0.001 (without the length/GC adjustment 0.077), p = 0.8895, BH 0.9155, Holm 1.0000; smallest detectable slope (80% power) 0.026; top list mean adjusted t 0.004, p = 0.7955; known targets mean adjusted t 3.72, p = 0.0001
- state: vCM3.1 vs other CM states | no covariates: slope 0.004 (without the length/GC adjustment 0.077), p = 0.8187; smallest detectable slope (80% power) 0.041; top list mean adjusted t -0.003, p = 0.9051; known targets mean adjusted t 3.01, p = 0.0001
- state: vCM4 vs other CM states | covariates: slope -0.322 (without the length/GC adjustment -0.248), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.118; top list mean adjusted t -0.314, p = 0.0001; known targets mean adjusted t 2.34, p = 0.0001
- state: vCM4 vs other CM states | no covariates: slope -0.305 (without the length/GC adjustment -0.245), p = 0.0001; smallest detectable slope (80% power) 0.110; top list mean adjusted t -0.296, p = 0.0001; known targets mean adjusted t 2.48, p = 0.0001
- state: vCM5 vs other CM states | covariates: slope 0.024 (without the length/GC adjustment 0.037), p = 0.1184, BH 0.1421, Holm 0.3552; smallest detectable slope (80% power) 0.044; top list mean adjusted t -0.044, p = 0.0372; known targets mean adjusted t -0.47, p = 0.2011
- state: vCM5 vs other CM states | no covariates: slope 0.024 (without the length/GC adjustment 0.037), p = 0.1204; smallest detectable slope (80% power) 0.044; top list mean adjusted t -0.044, p = 0.0334; known targets mean adjusted t -0.47, p = 0.1935
- cluster: 5 vs 0 | covariates: slope 0.220 (without the length/GC adjustment 0.034), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.101; top list mean adjusted t 0.320, p = 0.0001; known targets mean adjusted t -1.97, p = 0.0001
- cluster: 5 vs 0 | no covariates: slope 0.168 (without the length/GC adjustment 0.027), p = 0.0001; smallest detectable slope (80% power) 0.088; top list mean adjusted t 0.199, p = 0.0001; known targets mean adjusted t -1.32, p = 0.0017

## Co-variation with the receptors across donors (partial Spearman, Fisher z, slope on the score)

- PPARA: slope 0.0053, p = 0.0167; top list mean adjusted z 0.0029, p = 0.4492
- PPARD: slope 0.0037, p = 0.0993; top list mean adjusted z -0.0009, p = 0.8124
- RXRA: slope 0.0015, p = 0.4920; top list mean adjusted z -0.0041, p = 0.2821
- RXRB: slope 0.0009, p = 0.6946; top list mean adjusted z 0.0018, p = 0.6253
- RXRG: slope 0.0028, p = 0.2144; top list mean adjusted z 0.0058, p = 0.1127

## Spike-in (detection rate of the slope test, p < 0.05; the 0% row is the false-positive rate)

- +0% on the top list: 10% of 50 bootstrap repeats
- +2% on the top list: 100% of 50 bootstrap repeats
- +5% on the top list: 100% of 50 bootstrap repeats
- +10% on the top list: 100% of 50 bootstrap repeats