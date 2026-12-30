#!/bin/bash
# FIMO scan of the control motifs for step 6: the 33 real motifs, five column-permuted copies and the reversed copy,
# over the promoter windows of all genes.
# Run inside WSL / Linux with the MEME Suite (version 5.5.7) installed.
#
# Order  : 1. knit code/06_motif_controls.Rmd (makes the input files, then stops with a message)
#          2. run this script from the repository folder:  bash code/06_scan_controls.sh
#          3. knit code/06_motif_controls.Rmd again
# Input  : data_external/controls/promoter_union.fa   (promoter windows)
#          data_external/controls/memes/*.meme        (real, perm01 to perm05 and rev)
#          genome_bg_order0.txt                       (background of the genome, made by 02_fimo_scan.sh)
# Output : data_external/controls/out/<set>/fimo.tsv
set -u
CONTROLS=${PPRE_CONTROLS_DIR:-${PPRE_EXTERNAL_DIR:-data_external}/controls}

# stop when an input file is missing
for file in genome_bg_order0.txt "$CONTROLS"/promoter_union.fa "$CONTROLS"/memes/{real,perm01,perm02,perm03,perm04,perm05,rev}.meme; do
  [ -f "$file" ] || { echo "missing: $file"; exit 1; }
done
mkdir -p "$CONTROLS/out" "$CONTROLS/logs"
rm -f "$CONTROLS/logs/_done.txt"

run_one () {
  n="$1"
  fimo --thresh 1e-4 --max-stored-scores 50000000 --bgfile genome_bg_order0.txt \
    --oc "$CONTROLS/out/$n" "$CONTROLS/memes/$n.meme" "$CONTROLS/promoter_union.fa" > "$CONTROLS/logs/$n.log" 2>&1
  echo "$n exit=$?" >> "$CONTROLS/logs/_done.txt"
}
export -f run_one; export CONTROLS

# seven sets at the same time (they need little memory, because only the promoters are scanned); this takes a few hours
printf "real\nperm01\nperm02\nperm03\nperm04\nperm05\nrev\n" | xargs -P 7 -I{} bash -c 'run_one {}'
echo ALL_DONE >> "$CONTROLS/logs/_done.txt"
