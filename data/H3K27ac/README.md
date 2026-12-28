# H3K27ac regions

Differentially acetylated H3K27ac regions (hg19) of human hearts. Both tables are supplementary tables published under CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). The MIT license of this repository does not apply to them.

| File | Hearts | Source |
|---|---|---|
| `HCM_differentially_regions.xlsx` | hypertrophic cardiomyopathy (truncating MYBPC3 variants) against controls | Pei et al. (2021), *Clinical Epigenetics* 13:61, https://doi.org/10.1186/s13148-021-01043-3 |
| `PLN_differentially_regions.xlsx` | PLN-R14del cardiomyopathy against controls | Table S2 of Harakalova, Pei et al. (2022), Research Square preprint, https://doi.org/10.21203/rs.3.rs-1902254/v1 |

Step 3 reads them from `data_external/H3K27ac/`, so copy both files there first. That folder also needs `hg19ToHg38.over.chain`:
unzip https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
