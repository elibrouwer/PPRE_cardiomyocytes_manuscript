# Score v3 gene lists (protein-coding, cardiomyocyte-expressed)

Ranked gene lists in the format `load_top_ppre_genes` reads (`ensembl_genes`, `score`, plus `symbol`); 15,704 genes each, higher score = more PPRE-like. Gene lists only, no patient data.

| file | score |
|---|---|
| `PPRE_v3_ranked.bed` | score v3 (length, GC and TSS-count corrected), 42-motif list |
| `PPRE_v3noTSS_ranked.bed` | score v3 without the TSS-count term |
| `PPRE_original_sum_ranked.bed` | original `PPRE_score_sum` (30 motifs), for comparison |
| `PPRE_sitecount_ranked.bed` | **final score**: number of PPRE sites in the promoter (42 motifs, hits p <= 1e-5, -3 kb to +1 kb, sites within 10 bp merged), as a percentile (0-100) among genes of similar promoter length (deciles) and GC (tertiles); many genes share a percentile, ties are broken by number of sites. Run with `python run_v3_lists.py --lists sitecount` |

Use: set `ppre_bed_path` in `Config` to one file, reload `vcm_clustered.h5ad`, and rerun only the pseudobulk, top-module-by-cell-type and depth-correction steps. Keep each list's results in its own `Results` folder.
