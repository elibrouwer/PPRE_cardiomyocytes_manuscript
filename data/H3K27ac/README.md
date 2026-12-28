# H3K27ac regions

`HCM_differentially_regions.xlsx`: differentially acetylated H3K27ac regions (hg19) between hypertrophic cardiomyopathy hearts with truncating MYBPC3 variants
and control hearts. Supplementary table from Pei et al. (2021), *Clinical Epigenetics* 13:61, https://doi.org/10.1186/s13148-021-01043-3,
published under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). The MIT license of this repository does not apply to this file.

Step 3 reads this table from `data_external/H3K27ac/`, so copy it there first. That folder also needs:

- `PLN_differentially_regions.xlsx` (not included here): regions of PLN-R14del hearts. Download `TableS2.xlsx` under "Supplementary Files" at
  https://www.researchsquare.com/article/rs-1902254/v1 (Harakalova, Pei et al. 2022, preprint, CC BY 4.0) and rename it to this file name
- `hg19ToHg38.over.chain`: unzip https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
