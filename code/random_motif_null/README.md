# Random-motif control scores

Scripts that made the 500 control scores of Figure 4C and 5D (`random_motif42_gene_counts.csv.gz`): PPRE scores built in the same way from 42 random
non-nuclear-receptor HOCOMOCO motifs per set, to test whether the results are specific for the PPAR/RXR motifs.

The sites are counted in the promoter windows of the score of step 4 (UCSC windows, padded by 25 bp), the windows that `../promoter_window_scans/` makes
(`export_windows.R` and `make_union_fasta.py`), and with the same rules as the shuffled motifs: hits less than 10 bp apart are one site.

| File | What it does |
|---|---|
| `make_random_motif_sets_42.py` | draws the random sets of 42 motifs, matched on width, information content and GC content (`rand42_sets_pairs.tsv`: motif pairs; `PPAR_RXR_42motifs_real.meme`: the real motifs) |
| `make_pool_batches.py` | writes the motifs of the pool (289 motifs) as small MEME batch files, one FIMO scan each |
| `run_pool_scan_ucsc.sh` | FIMO scan of every pool motif over the promoter windows (Linux or WSL), only the hit centres are kept |
| `count_random_sets.py` | sites per gene for the 500 sets (the hits of 42 pool motifs together, hits within 10 bp are one site); writes `data/controls/random_motif42_gene_counts.csv.gz` |

Run from the main folder of the repository, with `scan=data_external/promoter_window_scans` (the windows and the FASTA of the windows come from `code/promoter_window_scans/`):

```
python code/random_motif_null/make_pool_batches.py code/random_motif_null/rand42_sets_pairs.tsv HOCOMOCOv11_full_HUMAN_mono_meme_format.meme $scan/pool_batches
bash code/random_motif_null/run_pool_scan_ucsc.sh $scan/pool_batches $scan/union_pad.fa genome_bg_order0.txt $scan/hits_pool
python code/random_motif_null/count_random_sets.py $scan
```

The hit-level test (are the hits of the real motifs more often in ChIP-seq peaks than the hits of the pool motifs) uses an earlier scan of the pool over the Ensembl promoter
windows. Its files are listed below; they are not needed for the counts.

| File | What it does |
|---|---|
| `wsl_run_pool_queue.sh` | FIMO scan of every pool motif over the earlier (Ensembl) promoter windows (Linux or WSL) |
| `reduce_fimo_tsv.py` | reduces a FIMO table to the columns that are needed |
| `v4ctrl42_pool.py` and `hit_level/` | hit-level test: is the AUC of the hits of the real motifs in ChIP-seq peaks higher than that of the pool motifs |

These are working scripts. They are not run by the R steps of this repository.
