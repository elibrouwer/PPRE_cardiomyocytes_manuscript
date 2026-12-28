# Check of the donor labels

## sex per donor
- donors: 79
- sex label agrees: 77
- not the same or unclear: H40 (label male, expected unclear, 2127 nuclei), H5 (label female, expected unclear, 20568 nuclei)

## sex per donor, only EIF1AY and XIST
- sex label agrees: 78
- not the same or unclear: H40 (label male, expected unclear)

## sex per sample
- samples with at least 20 nuclei: 196
- sex label agrees: 194
- not the same or unclear: H40/BO_H40_LVW_premrna (label male, expected female), H5/BS_H15_RV0_premrna (label female, expected male)

## disease
- donors per disease: {'dilated cardiomyopathy': 52, 'normal': 18, 'arrhythmogenic right ventricular cardiomyopathy': 8, 'non-compaction cardiomyopathy': 1}
- donors with more than one disease label: 0
- donors with more than one sex label: 0
- donors in the table of the authors with the same status (control or diseased): 16 of 16
- different: none

## swap test: arrhythmogenic right ventricular cardiomyopathy vs normal
- donors: 8 against 18 controls
- labels as in the atlas: slope 0.004, z = -0.8
- without the donors with a wrong or unclear sex: slope 0.005, z = -0.8
- 1 swapped pairs: median z = -0.7 (95% of the repeats -2.0 to 0.3), |z| > 2 in 2.8% of the repeats
- 2 swapped pairs: median z = -0.6 (95% of the repeats -2.2 to 0.6), |z| > 2 in 5.4% of the repeats
- 4 swapped pairs: median z = -0.4 (95% of the repeats -2.1 to 1.0), |z| > 2 in 3.6% of the repeats

## swap test: dilated cardiomyopathy vs normal
- donors: 49 against 18 controls
- labels as in the atlas: slope 0.029, z = 1.0
- without the donors with a wrong or unclear sex: slope 0.029, z = 0.9
- 1 swapped pairs: median z = 1.0 (95% of the repeats 0.1 to 1.5), |z| > 2 in 0.0% of the repeats
- 2 swapped pairs: median z = 0.9 (95% of the repeats -0.3 to 1.7), |z| > 2 in 1.0% of the repeats
- 4 swapped pairs: median z = 0.8 (95% of the repeats -0.8 to 2.0), |z| > 2 in 3.0% of the repeats
