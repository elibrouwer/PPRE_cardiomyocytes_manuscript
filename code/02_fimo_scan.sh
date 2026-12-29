#!/bin/bash
# FIMO scan of the 42 human-source PPAR/RXR motifs over the human genome (GRCh38, not repeat-masked).
# Run inside WSL / Linux with the MEME Suite (version 5.5.7) installed.
#
# Run from the repository folder:  bash code/02_fimo_scan.sh
# Input  : data/motifs/human42_batches/*.meme   (the 42 motifs in 11 batches of at most four motifs)
#          data_external/Homo_sapiens.GRCh38.dna.primary_assembly.fa   (Ensembl, downloaded separately, 194 sequences)
# Output : data_external/FIMO_results_human42_unmasked/<batch>/fimo.tsv  (one folder per batch)
#
# Settings: --thresh 1e-4 (FIMO default, every hit with p <= 1e-4 is kept), --max-stored-scores 20000000 (so that no
# hits are dropped by the default limit of 100000) and an order-0 background model calculated from the genome itself.
set -u
EXTERNAL=${PPRE_EXTERNAL_DIR:-data_external}
GENOME=$EXTERNAL/Homo_sapiens.GRCh38.dna.primary_assembly.fa
BATCH_DIR=data/motifs/human42_batches
OUT=${PPRE_FIMO_DIR:-$EXTERNAL/FIMO_results_human42_unmasked}
mkdir -p $OUT/logs

# order-0 background: nucleotide frequencies of the genome (A 0.295, C 0.205, G 0.205, T 0.295)
[ -f genome_bg_order0.txt ] || fasta-get-markov -m 0 $GENOME genome_bg_order0.txt

run_one () {
  n="$1"
  fimo --thresh 1e-4 --max-stored-scores 20000000 --bgfile genome_bg_order0.txt \
    --oc "$OUT/${n#RXR_PPAR_human42_files_}" "$BATCH_DIR/$n.meme" $GENOME > "$OUT/logs/$n.log" 2>&1
  echo "$n exit=$?" >> $OUT/logs/_done.txt
}
export -f run_one; export OUT BATCH_DIR GENOME

# one batch at a time (every batch needs about 8 GB of memory); with more memory: PPRE_FIMO_JOBS=4 bash code/02_fimo_scan.sh
cat $BATCH_DIR/batches.txt | xargs -P ${PPRE_FIMO_JOBS:-1} -I{} bash -c 'run_one {}'
echo ALL_DONE >> $OUT/logs/_done.txt
