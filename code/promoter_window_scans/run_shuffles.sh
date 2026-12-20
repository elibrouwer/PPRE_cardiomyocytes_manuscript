#!/bin/bash
# 100 shuffled motif sets (make_shuffles.py) scanned with FIMO over the promoter windows (union_pad.fa); only the hit centres are kept (chromosome, genome position),
# 14 scans in parallel. Same settings as run_scans.sh.
# usage (Linux or WSL): bash run_shuffles.sh <scan folder> <real.meme> <background file> [parallel = 14]
#   <scan folder> is the folder with union_pad.fa; the output goes to <scan folder>/hits100/sNNN.txt.gz
# Restartable: sets that are finished are skipped. FIMO is taken from $FIMO if that is set, otherwise from the PATH.
set -u
SCAN=$1; REAL=$2; BG=$3; P=${4:-14}
FIMO=${FIMO:-fimo}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$SCAN/shuf" "$SCAN/hits100" "$SCAN/logs100"
python3 "$HERE/make_shuffles.py" "$REAL" "$SCAN/shuf"

run_one(){
  set -o pipefail
  n=$1; [ -s "$SCAN/hits100/$n.txt.gz" ] && return
  # FIMO text output: column 3 = sequence name (<chromosome>|<start of the window>), 4 and 5 = start and stop of the hit within the window (1-based)
  $FIMO --text --no-qvalue --thresh 1e-4 --bgfile "$BG" "$SCAN/shuf/$n.meme" "$SCAN/union_pad.fa" 2> "$SCAN/logs100/$n.log" |
    awk -F'\t' 'NR>1 && $3!="" {split($3,a,"|"); print a[1]"\t"int((2*a[2]+$4+$5-1)/2)}' | gzip > "$SCAN/hits100/$n.tmp" &&
    mv "$SCAN/hits100/$n.tmp" "$SCAN/hits100/$n.txt.gz" && echo "$n done" >> "$SCAN/logs100/_done.txt"
}
export -f run_one; export SCAN BG FIMO

seq -f "s%03g" 1 100 | xargs -P "$P" -I{} bash -c 'run_one {}'
echo ALL_FINISHED >> "$SCAN/logs100/_done.txt"
