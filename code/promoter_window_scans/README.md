# FIMO scans of the promoter windows (shuffled motifs)

The scripts that made the site counts of the real motifs, their shuffled copies and the reversed copy per gene:

* `data/controls/site_counts_real_shuffled.csv.gz`: real motifs, the 5 column-permuted copies of step 6 and the reversed copy (Figure 4C)
* `data/tables/site_counts_real_and_shuffled_motifs.csv.gz`: the same and 100 new shuffled copies (permutation test of step 5)

All sets are scanned with FIMO (p < 1e-4, the same settings as step 2) over the promoter windows of the score only (3 kb upstream to 1 kb downstream of every TSS, UCSC
knownGene transcripts), not over the whole genome. The windows of all genes are merged and made 25 bp wider on both sides (the longest motif is 20 bp), so that a hit with
its centre inside a window is complete. The counting is the one of step 4 (hits less than 10 bp apart are one site). For the real motifs it gives the `n_sites` of
`results/04_ppre_score/PPRE_gene_scores_sitecount.csv` for every gene (checked by `count_sites.py`).

| Step | File | What it does |
|---|---|---|
| a | `export_windows.R` | writes the promoter windows of step 4 as BED files (`gene_windows.bed`, `union_windows_pad25.bed`) |
| b | `make_union_fasta.py` | cuts the merged windows out of the Ensembl genome (the genome of step 2) |
| c | `run_scans.sh` | FIMO scan of the real motifs, the 5 column-permuted copies and the reversed copy (meme files from step 6) |
| d | `count_sites.py` | sites per gene for these 7 sets; writes `data/controls/site_counts_real_shuffled.csv.gz` |
| e | `make_shuffles.py` | 100 column-permuted copies of the 42 motifs (new seeds) |
| f | `run_shuffles.sh` | FIMO scan of the 100 shuffled sets (only the hit centres are kept) |
| g | `count_compact.py` | sites per gene for the 100 sets; writes `data/tables/site_counts_real_and_shuffled_motifs.csv.gz` |

`count_compact.py` takes the genes and their order from the table of `count_sites.py`; the counts of the shuffled sets are assigned to genes by position, so the table of the real motifs and
the table of the shuffled sets always have to come from the same run (see `docs/note_shuffled_counts_alignment.md`).

All intermediate files go to `data_external/promoter_window_scans/` (`PPRE_WINDOW_SCAN_DIR` in `paths.R`). Steps c, e and f run in Linux or WSL with MEME Suite 5.5.7; the others
need R (`GenomicRanges`, `here`) or Python 3 (`numpy`, `pandas`). Run from the main folder of the repository, with `scan=data_external/promoter_window_scans`:

```
Rscript code/promoter_window_scans/export_windows.R
python code/promoter_window_scans/make_union_fasta.py data_external/Homo_sapiens.GRCh38.dna.primary_assembly.fa $scan/union_windows_pad25.bed $scan/union_pad.fa
bash code/promoter_window_scans/run_scans.sh $scan data_external/controls/memes genome_bg_order0.txt
python code/promoter_window_scans/count_sites.py $scan
bash code/promoter_window_scans/run_shuffles.sh $scan data_external/controls/memes/real.meme genome_bg_order0.txt
python code/promoter_window_scans/count_compact.py $scan
```

The same windows and the same counting are used for the random-motif controls (`code/random_motif_null/`).
