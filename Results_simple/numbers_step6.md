# Step 6: receptor gating and constitutive vs dynamic genes

## Receptor gating (A)
- nuclei PPAR-/RXR-: 105534
- nuclei PPARA+/RXR+: 27086
- nuclei PPARD+/RXR+: 7763
- nuclei PPARG+/RXR+: 11347
- PPARA+/RXR+: slope difference -0.001 log2CPM per 10 percentile points (positive -0.001, negative -0.000), 70 donors, t -1.98, p 0.052, permutation p 0.0515, BH 0.156, placebo-gate p 0.745 (50 placebo genes)
- PPARA>=2 counts/RXR+: slope difference -0.001 log2CPM per 10 percentile points (positive -0.001, negative -0.000), 67 donors, t -1.64, p 0.105, permutation p 0.11, BH 0.21, placebo-gate p 0.765 (50 placebo genes)
- PPARD+/RXR+: slope difference -0.001 log2CPM per 10 percentile points (positive -0.001, negative -0.000), 64 donors, t -1.24, p 0.221, permutation p 0.241, BH 0.265, placebo-gate p 0.745 (50 placebo genes)
- PPARD>=2 counts/RXR+: slope difference -0.002 log2CPM per 10 percentile points (positive -0.000, negative 0.002), 8 donors, t -1.43, p 0.196, permutation p 0.154, BH 0.265, placebo-gate p 0.0588 (50 placebo genes)
- PPARG+/RXR+: slope difference -0.001 log2CPM per 10 percentile points (positive -0.001, negative -0.000), 66 donors, t -2.67, p 0.00956, permutation p 0.0095, BH 0.0574, placebo-gate p 0.471 (50 placebo genes)
- PPARG>=2 counts/RXR+: slope difference -0.000 log2CPM per 10 percentile points (positive -0.001, negative -0.001), 47 donors, t -0.03, p 0.979, permutation p 0.98, BH 0.979, placebo-gate p 0.98 (50 placebo genes)

## Variability (B)
- genes in the high-PPRE set: 1352
- class counts: {'intermediate': 881, 'dynamic_switch': 278, 'constitutive': 193}
- adjusted slope of excess variance on the score (per SD of the variance): 0.0005 per percentile point
- adjusted slope of between-state share on the score: 0.0005 per percentile point
- shortlist: LRP2, PKHD1, LRMDA, FNIP2, RRAD, ATP2B4, G0S2, CKM, PCSK6, LPL, MYH6, ENAH, HS3ST5, PLCE1, HTR4, MLF1, TOGARAM2, ANTXR2, NR3C2, SAMD12, FTL, ITPR1, NAV1, HSPG2, EDA, GRAMD1B, STOX2, NCOA2, EGFL7, GREB1L, PHACTR3, SMYD3, RBMX, ANTXR1, EPN2, CDH20, ERC2, RTN4, PID1, MSN, KATNAL2, CPNE4, PAG1, ZNF827, SCMH1, APOBEC2, ZHX2, PTH1R, VMP1, AQP7B
