# Gene-level tests of the PPRE score on the atlas (generated; do not edit by hand)

Primary contrast, fixed in advance: vCM1.3 vs the other cardiomyocyte states (donor-paired, with covariates). Everything else is secondary.
Covariate columns used: {'sex': 'sex', 'age': 'development_stage', 'region': 'tissue', 'genotype': 'Primary.Genetic.Diagnosis'}. Donor-level permutations: 10000 (sign flips for paired contrasts, label shuffles for disease and receptors). Top list: first 2000 genes of the score file.
Calibration with shuffled disease labels: p < 0.05 in 3% of 30 runs (expected about 5%).

## Slope of the gene-level t on the PPRE score (per SD of the score; adjusted for expression and for promoter length and GC; BH and Holm over the covariate models)

- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | covariates: slope 0.014 (without the length/GC adjustment -0.081), p = 0.2800, BH 0.3054, Holm 0.5599; smallest detectable slope (80% power) 0.036; top list mean adjusted t 0.049, p = 0.1073; known targets mean adjusted t 0.22, p = 0.7750
- disease: dilated cardiomyopathy vs normal | covariates: slope 0.021 (without the length/GC adjustment -0.033), p = 0.1433, BH 0.1719, Holm 0.4299; smallest detectable slope (80% power) 0.041; top list mean adjusted t 0.012, p = 0.7012; known targets mean adjusted t -0.75, p = 0.2931
- disease: arrhythmogenic right ventricular cardiomyopathy vs normal | no covariates: slope -0.002 (without the length/GC adjustment -0.100), p = 0.8926; smallest detectable slope (80% power) 0.035; top list mean adjusted t 0.016, p = 0.5750; known targets mean adjusted t 0.45, p = 0.5612
- disease: dilated cardiomyopathy vs normal | no covariates: slope 0.005 (without the length/GC adjustment -0.049), p = 0.7508; smallest detectable slope (80% power) 0.043; top list mean adjusted t -0.005, p = 0.8549; known targets mean adjusted t -0.72, p = 0.2859
- state: vCM1.0 vs other CM states | covariates: slope -0.118 (without the length/GC adjustment 0.029), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.036; top list mean adjusted t -0.146, p = 0.0001; known targets mean adjusted t -1.07, p = 0.0062
- state: vCM1.0 vs other CM states | no covariates: slope -0.107 (without the length/GC adjustment 0.023), p = 0.0001; smallest detectable slope (80% power) 0.037; top list mean adjusted t -0.138, p = 0.0001; known targets mean adjusted t -1.01, p = 0.0150
- state: vCM1.1 vs other CM states | covariates: slope -0.110 (without the length/GC adjustment 0.423), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.035; top list mean adjusted t -0.277, p = 0.0001; known targets mean adjusted t 3.74, p = 0.0001
- state: vCM1.1 vs other CM states | no covariates: slope -0.100 (without the length/GC adjustment 0.382), p = 0.0001; smallest detectable slope (80% power) 0.034; top list mean adjusted t -0.242, p = 0.0001; known targets mean adjusted t 3.03, p = 0.0001
- state: vCM1.2 vs other CM states | covariates: slope 0.117 (without the length/GC adjustment -0.250), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.036; top list mean adjusted t 0.266, p = 0.0001; known targets mean adjusted t -6.05, p = 0.0001
- state: vCM1.2 vs other CM states | no covariates: slope 0.104 (without the length/GC adjustment -0.197), p = 0.0001; smallest detectable slope (80% power) 0.034; top list mean adjusted t 0.236, p = 0.0001; known targets mean adjusted t -4.73, p = 0.0001
- state: vCM1.3 vs other CM states | covariates [PRIMARY]: slope 0.239 (without the length/GC adjustment -0.081), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.063; top list mean adjusted t 0.356, p = 0.0001; known targets mean adjusted t -3.25, p = 0.0001
- state: vCM1.3 vs other CM states | no covariates: slope 0.208 (without the length/GC adjustment -0.079), p = 0.0001; smallest detectable slope (80% power) 0.058; top list mean adjusted t 0.315, p = 0.0001; known targets mean adjusted t -2.54, p = 0.0001
- state: vCM2 vs other CM states | covariates: slope -0.041 (without the length/GC adjustment -0.136), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.031; top list mean adjusted t 0.073, p = 0.0044; known targets mean adjusted t 3.08, p = 0.0001
- state: vCM2 vs other CM states | no covariates: slope -0.037 (without the length/GC adjustment -0.127), p = 0.0003; smallest detectable slope (80% power) 0.029; top list mean adjusted t 0.071, p = 0.0031; known targets mean adjusted t 2.94, p = 0.0001
- state: vCM3.0 vs other CM states | covariates: slope 0.003 (without the length/GC adjustment 0.080), p = 0.8084, BH 0.8084, Holm 0.8084; smallest detectable slope (80% power) 0.029; top list mean adjusted t -0.076, p = 0.0008; known targets mean adjusted t -2.70, p = 0.0001
- state: vCM3.0 vs other CM states | no covariates: slope -0.004 (without the length/GC adjustment 0.069), p = 0.7583; smallest detectable slope (80% power) 0.033; top list mean adjusted t -0.088, p = 0.0002; known targets mean adjusted t -2.77, p = 0.0001
- state: vCM3.1 vs other CM states | covariates: slope 0.020 (without the length/GC adjustment 0.097), p = 0.0163, BH 0.0244, Holm 0.0815; smallest detectable slope (80% power) 0.024; top list mean adjusted t 0.015, p = 0.2877; known targets mean adjusted t 3.72, p = 0.0001
- state: vCM3.1 vs other CM states | no covariates: slope 0.017 (without the length/GC adjustment 0.090), p = 0.1018; smallest detectable slope (80% power) 0.030; top list mean adjusted t 0.000, p = 0.9864; known targets mean adjusted t 3.00, p = 0.0001
- state: vCM4 vs other CM states | covariates: slope -0.114 (without the length/GC adjustment -0.097), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.063; top list mean adjusted t -0.194, p = 0.0001; known targets mean adjusted t 2.36, p = 0.0001
- state: vCM4 vs other CM states | no covariates: slope -0.112 (without the length/GC adjustment -0.106), p = 0.0001; smallest detectable slope (80% power) 0.060; top list mean adjusted t -0.184, p = 0.0001; known targets mean adjusted t 2.49, p = 0.0001
- state: vCM5 vs other CM states | covariates: slope 0.014 (without the length/GC adjustment 0.036), p = 0.0890, BH 0.1187, Holm 0.3560; smallest detectable slope (80% power) 0.023; top list mean adjusted t -0.049, p = 0.0281; known targets mean adjusted t -0.48, p = 0.1925
- state: vCM5 vs other CM states | no covariates: slope 0.014 (without the length/GC adjustment 0.036), p = 0.0856; smallest detectable slope (80% power) 0.023; top list mean adjusted t -0.049, p = 0.0272; known targets mean adjusted t -0.48, p = 0.1851
- cluster: 5 vs 0 | covariates: slope 0.165 (without the length/GC adjustment -0.005), p = 0.0001, BH 0.0002, Holm 0.0012; smallest detectable slope (80% power) 0.074; top list mean adjusted t 0.289, p = 0.0001; known targets mean adjusted t -1.96, p = 0.0001
- cluster: 5 vs 0 | no covariates: slope 0.124 (without the length/GC adjustment -0.004), p = 0.0001; smallest detectable slope (80% power) 0.066; top list mean adjusted t 0.181, p = 0.0001; known targets mean adjusted t -1.31, p = 0.0017

## Co-variation with the receptors across donors (partial Spearman, Fisher z, slope on the score)

- PPARA: slope -0.0017, p = 0.3273; top list mean adjusted z -0.0036, p = 0.3489
- PPARD: slope -0.0026, p = 0.1335; top list mean adjusted z -0.0075, p = 0.0484
- RXRA: slope -0.0042, p = 0.0150; top list mean adjusted z -0.0104, p = 0.0064
- RXRB: slope 0.0008, p = 0.6547; top list mean adjusted z 0.0023, p = 0.5441
- RXRG: slope 0.0007, p = 0.6792; top list mean adjusted z 0.0021, p = 0.5758

## Spike-in (detection rate of the slope test, p < 0.05; the 0% row is the false-positive rate)

- +0% on the top list: 4% of 50 bootstrap repeats
- +2% on the top list: 100% of 50 bootstrap repeats
- +5% on the top list: 100% of 50 bootstrap repeats
- +10% on the top list: 100% of 50 bootstrap repeats