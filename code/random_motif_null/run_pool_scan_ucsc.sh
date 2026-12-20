#!/bin/bash
# FIMO scan of every pool motif (batches made by make_pool_batches.py) over the promoter windows of the score (UCSC windows, padded by 25 bp;
# FASTA made by ../promoter_window_scans/make_union_fasta.py). Same FIMO settings as the scan of the real motifs (p < 1e-4, order-0 genome background).
# Only the hit centres are kept: motif_id, chromosome, centre (genome position, 1-based).
# usage (Linux or WSL): bash run_pool_scan_ucsc.sh <folder with pool_batch*.meme> <windows.fa> <background file> <output folder> [parallel = 18]
# Restartable: batches that are finished are skipped. FIMO is taken from $FIMO if that is set, otherwise from the PATH.
set -u
BATCHES=$1; FASTA=$2; BG=$3; OUT=$4; P=${5:-18}
FIMO=${FIMO:-fimo}
mkdir -p "$OUT"

run_one(){
  set -o pipefail
  b=$1; [ -s "$OUT/$b.tsv.gz" ] && return
  $FIMO --text --no-qvalue --thresh 1e-4 --bgfile "$BG" "$BATCHES/$b.meme" "$FASTA" 2> "$OUT/$b.log" |
    awk -F'\t' 'NR>1 && $3!="" {split($3,a,"|"); print $1"\t"a[1]"\t"int((2*a[2]+$4+$5-1)/2)}' | gzip > "$OUT/$b.tmp" &&
    mv "$OUT/$b.tmp" "$OUT/$b.tsv.gz" && echo "$(date +%T) $b done" >> "$OUT/_done.txt"
}
export -f run_one; export BATCHES FASTA BG OUT FIMO

ls "$BATCHES"/pool_batch*.meme | xargs -n1 basename | sed 's/\.meme$//' | xargs -P "$P" -I{} bash -c 'run_one {}'
echo ALL_FINISHED >> "$OUT/_done.txt"
