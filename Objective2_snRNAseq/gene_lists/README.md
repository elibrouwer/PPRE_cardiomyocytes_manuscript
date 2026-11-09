# cPPRE-RGs list (protein-coding, cardiomyocyte-expressed)

`PPRE_sitecount_ranked.bed` is the ranked list for the snRNA-seq analysis (14,757 genes, tab separated: `ensembl_genes`, `symbol`, `score`;
higher score = more PPRE-like). It is made by notebooks 04 and 05 of `Objective1_motifs_and_cistrome/` and is identical to
`data/tables/PPRE_sitecount_ranked_notebook05.bed`. `run_snrnaseq_figures.py` reads this file by default (top 2,000 genes, ties keep the file order);
no argument is needed. The notebook list had 16 repeated Ensembl IDs (each a second Entrez gene, e.g. the read-through RIPPLY2-CYB5R4); notebook 05 now keeps the best-ranked row per Ensembl ID.

The score is the number of PPRE sites in the promoter (42 motifs, FIMO hits with p <= 1e-5, 3 kb upstream to 1 kb downstream of a TSS, hits within
10 bp merged into one site), as a percentile (0-100) among genes of similar promoter length (deciles) and GC content (tertiles). Many genes share a
percentile, so the order of tied genes is the order in the file (highest number of sites first).

`PPRE_sitecount_ranked_first_table.bed` (15,704 genes) is the list of the first version of the score table (calculated in Python before the R notebooks
were finished); it was used for the first snRNA-seq run. The difference between the two tables is explained in `docs/note_score_table_versions.md`:
14,718 genes are in both lists and 1,772 of the top 2,000 genes are in both. Keep it only to compare the two runs; use `PPRE_sitecount_ranked.bed`.
