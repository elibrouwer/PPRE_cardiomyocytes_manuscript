# Random-motif control scores

Scripts that made the 500 control scores of Figure 4C and 5D (`random_motif42_gene_counts.csv.gz`): PPRE scores built in the same way from 42 random
non-nuclear-receptor HOCOMOCO motifs per set, to test whether the results are specific for the PPAR/RXR motifs.

| File | What it does |
|---|---|
| `make_random_motif_sets_42.py` | draws the random sets of 42 motifs, matched on width, information content and GC content (`rand42_sets_pairs.tsv`: motif pairs; `PPAR_RXR_42motifs_real.meme`: the real motifs) |
| `make_pool_batches.py` | writes the motifs of the pool as small MEME batch files, one FIMO scan each |
| `wsl_run_pool_queue.sh` | FIMO scan of every pool motif over the promoter windows (Linux or WSL) |
| `reduce_fimo_tsv.py` | reduces a FIMO table to the columns that are needed |
| `score_scan_hits.py` | turns the hits into sites per gene (hits within 10 bp are one site) |
| `export_control_counts.R` | collects the counts of all sets in one table |
| `v4ctrl42_pool.py` and `hit_level/` | hit-level test: is the AUC of the hits of the real motifs in ChIP-seq peaks higher than that of the pool motifs |

These are the working scripts of the control analysis. They were run on the promoter windows of the Ensembl annotation, in WSL and on a local cache folder,
and they are not run by the R steps of this repository; the scripts that scored the sets (`15_score_ctrl_pwms.R`) are not included yet.
