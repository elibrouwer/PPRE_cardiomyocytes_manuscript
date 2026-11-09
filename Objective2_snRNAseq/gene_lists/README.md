# cPPRE-RGs list (protein-coding, cardiomyocyte-expressed)

`PPRE_sitecount_ranked.bed` is the ranked list that was used for the snRNA-seq analysis of the manuscript (15,704 genes, tab separated:
`ensembl_genes`, `symbol`, `score`; higher score = more PPRE-like).

The score is the number of PPRE sites in the promoter (42 motifs, FIMO hits with p <= 1e-5, 3 kb upstream to 1 kb downstream of a TSS, hits within
10 bp merged into one site), as a percentile (0-100) among genes of similar promoter length (deciles) and GC content (tertiles). Many genes share a
percentile, so the order of tied genes is the order in the file (highest number of sites first).

This list was calculated before notebooks 04 and 05 were finished. The list that the notebooks produce is `data/tables/PPRE_sitecount_ranked_notebook05.bed`
(14,757 genes after removing 16 repeated Ensembl IDs, each a second Entrez gene such as the read-through RIPPLY2-CYB5R4; most genes are in both lists, 1,772 of the top 2,000 genes are in both). The difference is explained in
`docs/note_score_table_versions.md`. To run the snRNA-seq analysis on the list of the notebooks, give that file to `run_snrnaseq_figures.py`
(argument `--bed`) and keep the results in a separate folder.
