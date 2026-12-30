# Random-motif control scores

Scripts that made the 500 control scores of Figures 4C and 5D (`data/controls/random_motif33_gene_counts.csv.gz`): PPRE scores built in the same way from 33 random
non-nuclear-receptor HOCOMOCO motifs per set, to test whether the results are specific for the PPAR/RXR motifs.

Sites are counted in the promoter windows of the score (UCSC windows, padded by 25 bp; made by `../promoter_window_scans/`) with the same rule as the shuffled motifs: hits less than 10 bp apart are one site.

| File | What it does |
|---|---|
| `make_random_motif_sets_33.py` | draws the random sets of 33 motifs, matched on width, information content and GC content (`rand33_sets_pairs.tsv`: motif pairs; `PPAR_RXR_33motifs_real.meme`: the real motifs) |
| `make_pool_batches.py` | writes the pool motifs that are used in the sets (245) as small MEME batch files, one FIMO scan each |
| `run_pool_scan_ucsc.sh` | FIMO scan of every pool motif over the promoter windows (Linux or WSL); only the hit centres are kept |
| `count_random_sets.py` | sites per gene for the 500 sets; writes `data/controls/random_motif33_gene_counts.csv.gz` |

Run from the main folder, with `scan=data_external/promoter_window_scans`:

```
python code/random_motif_null/make_pool_batches.py code/random_motif_null/rand33_sets_pairs.tsv HOCOMOCOv11_full_HUMAN_mono_meme_format.meme $scan/pool_batches
bash code/random_motif_null/run_pool_scan_ucsc.sh $scan/pool_batches $scan/union_pad.fa genome_bg_order0.txt $scan/hits_pool
python code/random_motif_null/count_random_sets.py $scan
```

The hit-level test (are hits of the real motifs more often in ChIP-seq peaks than hits of the pool motifs) uses an earlier scan over the Ensembl promoter windows and is not needed for the counts:

| File | What it does |
|---|---|
| `wsl_run_pool_queue.sh` | FIMO scan of every pool motif over the Ensembl promoter windows (Linux or WSL) |
| `reduce_fimo_tsv.py` | reduces a FIMO table to the needed columns |
| `v4ctrl42_pool.py`, `hit_level/` | the hit-level test (AUC of real versus pool motifs in ChIP-seq peaks) |

These are working scripts; the R steps do not run them.
