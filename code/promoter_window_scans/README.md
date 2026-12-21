# FIMO scans of the promoter windows (shuffled motifs)

Scripts that made the site counts per gene of the real motifs, their shuffled copies and the reversed copy:

* `data/controls/site_counts_real_shuffled.csv.gz`: real motifs, the 5 column-permuted copies of step 6 and the reversed copy (Figure 4C)
* `data/tables/site_counts_real_and_shuffled_motifs.csv.gz`: the same plus 100 new shuffled copies (permutation test of step 5)

FIMO (p < 1e-4, as in step 2) scans only the promoter windows of the score (3 kb upstream to 1 kb downstream of every TSS, UCSC knownGene), not the whole genome.
The windows are merged and widened by 25 bp on both sides (the longest motif is 20 bp), so a hit with its centre in a window is complete. Counting is as in step 4 (hits less than 10 bp apart are one site);
for the real motifs it reproduces `n_sites` in `results/04_ppre_score/PPRE_gene_scores_sitecount.csv` (checked by `count_sites.py`).

| Step | File | What it does |
|---|---|---|
| a | `export_windows.R` | writes the promoter windows of step 4 as BED files |
| b | `make_union_fasta.py` | cuts the merged windows out of the Ensembl genome of step 2 |
| c | `run_scans.sh` | FIMO scan of the real motifs, the 5 column-permuted copies and the reversed copy (meme files from step 6) |
| d | `count_sites.py` | sites per gene for these 7 sets |
| e | `make_shuffles.py` | 100 new column-permuted copies of the 42 motifs |
| f | `run_shuffles.sh` | FIMO scan of the 100 shuffled sets (only the hit centres are kept) |
| g | `count_compact.py` | sites per gene for the 100 sets |

`count_compact.py` takes the genes and their order from the table of `count_sites.py` and assigns the counts of the shuffled sets by position, so both tables must come from the same run
(see `docs/note_shuffled_counts_alignment.md`).

Intermediate files go to `data_external/promoter_window_scans/` (`PPRE_WINDOW_SCAN_DIR` in `paths.R`). Steps c, e and f need Linux or WSL with MEME Suite 5.5.7; the others need R (`GenomicRanges`, `here`) or Python 3 (`numpy`, `pandas`).
Run from the main folder, with `scan=data_external/promoter_window_scans`:

```
Rscript code/promoter_window_scans/export_windows.R
python code/promoter_window_scans/make_union_fasta.py data_external/Homo_sapiens.GRCh38.dna.primary_assembly.fa $scan/union_windows_pad25.bed $scan/union_pad.fa
bash code/promoter_window_scans/run_scans.sh $scan data_external/controls/memes genome_bg_order0.txt
python code/promoter_window_scans/count_sites.py $scan
bash code/promoter_window_scans/run_shuffles.sh $scan data_external/controls/memes/real.meme genome_bg_order0.txt
python code/promoter_window_scans/count_compact.py $scan
```

The random-motif controls (`code/random_motif_null/`) use the same windows and counting.
