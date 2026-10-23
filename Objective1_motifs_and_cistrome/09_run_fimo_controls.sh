#!/bin/bash
# FIMO scan of the real motifs and of their column-permuted (5 sets) and reversed copies over the promoter windows of all genes.
# Run inside WSL / Linux with the MEME Suite (version 5.5.7) installed, after 08_make_control_motifs_human42.Rmd.
#
# Input  : <controls folder>/promoter_union.fa       (promoter windows, made by notebook 08)
#          <controls folder>/memes/{real,perm01,...,perm05,rev}.meme
#          genome_bg_order0.txt                       (order-0 background of the genome, made in 02_run_fimo_human42.sh)
# Output : <controls folder>/out/<set>/fimo.tsv
#
# Usage  : bash 09_run_fimo_controls.sh <controls folder> [background file]
#          (for example: bash 09_run_fimo_controls.sh data_external/controls genome_bg_order0.txt)
set -u
CONTROLS=${1:-data_external/controls}
BG=${2:-genome_bg_order0.txt}
mkdir -p "$CONTROLS/out" "$CONTROLS/logs"
rm -f "$CONTROLS/logs/_done.txt"

run_one () {
  n="$1"
  fimo --thresh 1e-4 --max-stored-scores 50000000 --bgfile "$BG"     --oc "$CONTROLS/out/$n" "$CONTROLS/memes/$n.meme" "$CONTROLS/promoter_union.fa" > "$CONTROLS/logs/$n.log" 2>&1
  echo "$n exit=$?" >> "$CONTROLS/logs/_done.txt"
}
export -f run_one; export CONTROLS BG

# the seven sets at the same time
printf "real\nperm01\nperm02\nperm03\nperm04\nperm05\nrev\n" | xargs -P 7 -I{} bash -c 'run_one {}'
echo ALL_DONE >> "$CONTROLS/logs/_done.txt"
