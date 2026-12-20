#!/bin/bash
# FIMO scan of the real motifs, their 5 column-permuted copies and the reversed copy over the promoter windows (union_pad.fa, made by make_union_fasta.py).
# The meme files real.meme, perm01.meme ... perm05.meme and rev.meme are written by part 1 of 06_motif_controls.Rmd (folder data_external/controls/memes).
# Same settings as step 2: p < 1e-4, order-0 genome background (genome_bg_order0.txt, made by 02_fimo_scan.sh).
# usage (Linux or WSL): bash run_scans.sh <scan folder> <folder with the meme files> <background file>
#   <scan folder> is the folder with union_pad.fa; the output goes to <scan folder>/out/<set>/fimo.tsv
# FIMO is taken from $FIMO if that is set, otherwise from the PATH.
set -u
SCAN=$1; MEMES=$2; BG=$3
FIMO=${FIMO:-fimo}
mkdir -p "$SCAN/out" "$SCAN/logs"

run_one(){
  n=$1; mkdir -p "$SCAN/out/$n"
  $FIMO --text --no-qvalue --thresh 1e-4 --bgfile "$BG" "$MEMES/$n.meme" "$SCAN/union_pad.fa" > "$SCAN/out/$n/fimo.tsv" 2> "$SCAN/logs/$n.log"
  echo "$n exit=$?" >> "$SCAN/logs/_done.txt"
}
export -f run_one; export SCAN MEMES BG FIMO

printf "real\nperm01\nperm02\nperm03\nperm04\nperm05\nrev\n" | xargs -P 7 -I{} bash -c 'run_one {}'
echo ALL_DONE >> "$SCAN/logs/_done.txt"
