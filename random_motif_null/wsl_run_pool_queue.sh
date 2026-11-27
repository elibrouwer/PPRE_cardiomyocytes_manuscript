#!/bin/bash
# wsl_run_pool_queue.sh -- scan every pool motif once on the unmasked promoter-union FASTA with the same FIMO settings as the real 42-motif scan
# (--thresh 1e-4, order-0 genome background ~/PPRE_FIMO/genome_bg_order0.txt). Output per batch is reduced to motif_id, sequence_name, start, stop, p-value (gzip).
# usage (WSL): bash wsl_run_pool_queue.sh [parallel=18]      restartable (finished batches are skipped)
P=${1:-18}
W=~/ctrl42; cd $W; mkdir -p hits_pool logs_pool
run_one () {
  b=$1; out=$HOME/ctrl42/hits_pool/$b.tsv.gz
  [ -s "$out" ] && exit 0
  $HOME/meme/bin/fimo --text --thresh 1e-4 --bgfile $HOME/PPRE_FIMO/genome_bg_order0.txt $HOME/ctrl42/pool42/$b.meme $HOME/ctrl42/promoter_union.fa 2> $HOME/ctrl42/logs_pool/$b.log \
    | awk -F'\t' 'BEGIN{OFS="\t"} NR>1 && $1!~/^#/ && $1!="motif_id" {print $1,$3,$4,$5,$8}' | gzip -1 > $out.tmp && mv $out.tmp $out
  echo "$(date +%T) $b done" >> $HOME/ctrl42/queue_pool.log
}
export -f run_one
echo "$(date) pool queue start parallel=$P" >> $W/queue_pool.log
ls pool42/pool_batch*.meme | xargs -n1 basename | sed 's/\.meme$//' | xargs -P $P -I{} bash -c 'run_one {}'
echo "$(date) pool queue finished" >> $W/queue_pool.log
