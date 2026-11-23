#!/bin/bash
# wsl_run_rand_queue.sh -- scan the real promoter windows with the random non-PPAR motif sets (observed scan only; no shuffled nulls are needed for the gene-level control scores).
# Same FIMO settings, background and promoter windows as the earlier column-permuted control scans (wsl_run_rep_ctrl.py, mode obs, p <= 1e-4). Restartable.
# usage (in WSL, after copying rand_set*.meme and this script's helper wsl_run_rep_ctrl.py to ~/PPRE_null):  bash wsl_run_rand_queue.sh [parallel=10] [K=20]
P=${1:-10}; K=${2:-20}
W=~/PPRE_null; cd $W; mkdir -p out_ctrl tmp
JOBS=$W/jobs_rand.txt; : > $JOBS
for k in $(seq -w 1 $K); do echo "obs 0 1e-4 rand_set$k.meme rand$k" >> $JOBS; done
echo "$(date) rand queue start: $(wc -l < $JOBS) jobs, parallel=$P" >> $W/queue_rand.log
run_job () {
  mode=$1; rep=$2; th=$3; meme=$4; pfx=$5
  f=$HOME/PPRE_null/out_ctrl/${pfx}_${mode}_rep${rep}_p${th}.tsv.gz
  [ -f "$f" ] && exit 0
  python3 $HOME/PPRE_null/wsl_run_rep_ctrl.py $mode $rep $th $HOME/PPRE_null/out_ctrl $HOME/PPRE_null $meme $pfx >> $HOME/PPRE_null/queue_rand.err 2>&1
}
export -f run_job
cat $JOBS | xargs -P $P -L 1 bash -c 'run_job $0 $1 $2 $3 $4'
echo "$(date) rand queue finished" >> $W/queue_rand.log
