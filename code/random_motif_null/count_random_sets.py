"""Sites per gene for the 500 random motif sets on the promoter windows of the score (UCSC windows), counted in the same way as the shuffled motifs
(code/promoter_window_scans/count_compact.py): hit centre = position of the middle of the hit; hits of all motifs of a set less than 10 bp apart are one site;
a site belongs to a gene when a hit centre lies in one of the promoter windows of the gene.
A random set is 42 pool motifs (rand42_sets_pairs.tsv). Every pool motif was scanned once (run_pool_scan_ucsc.sh); FIMO scores every motif on its own, so the hits of a
set are the hits of its 42 motifs together.
usage: python count_random_sets.py [scan folder] [output file]
  scan folder  folder with gene_windows.bed and hits_pool/pool_batchNNN.tsv.gz (columns motif_id, chromosome, centre)   default: data_external/promoter_window_scans
  output file  default: data/controls/random_motif42_gene_counts.csv.gz (ENSEMBL and n_rand001 ... n_rand500; genes of results/04_ppre_score/PPRE_gene_scores_sitecount.csv)"""
import sys
from glob import glob
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

here = Path(__file__).resolve().parent
root = here.parents[1]
scan = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "data_external" / "promoter_window_scans"
out_file = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "data" / "controls" / "random_motif42_gene_counts.csv.gz"

score = pd.read_csv(root / "results" / "04_ppre_score" / "PPRE_gene_scores_sitecount.csv", dtype={"ENTREZID": str})
windows = pd.read_csv(scan / "gene_windows.bed", sep="\t", header=None, names=["chr", "s0", "e", "entrez"], dtype={"entrez": str})
windows = windows[windows.entrez.isin(score.ENTREZID)]
gene_pos = pd.Series(np.arange(len(score)), index=score.ENTREZID)

# A position is stored as one number: chromosome number * 2^32 + position. Sorting these numbers sorts by chromosome and position, and a new chromosome is always a new site.
chromosomes = sorted(windows.chr.unique())
chr_number = {c: i for i, c in enumerate(chromosomes)}
position = lambda chrom, pos: np.asarray(chrom, dtype=np.int64) * 2**32 + np.asarray(pos, dtype=np.int64)
window_first = position(windows.chr.map(chr_number), windows.s0 + 1)     # a window runs from 1-based s0 + 1 to e
window_last = position(windows.chr.map(chr_number), windows.e)
window_gene = gene_pos.reindex(windows.entrez).to_numpy()

pool_hits = {}
for f in sorted(glob(str(scan / "hits_pool" / "pool_batch*.tsv.gz"))):
    h = pd.read_csv(f, sep="\t", header=None, names=["motif", "chr", "c"], dtype={"motif": str, "chr": str, "c": np.int64})
    h["number"] = h.chr.map(chr_number)
    h = h.dropna(subset=["number"])                       # hits outside the chromosomes of the windows (none expected)
    for motif, g in h.groupby("motif"):
        pool_hits[motif] = position(g.number, g.c)


def count_set(k_and_motifs):
    k, motifs = k_and_motifs
    keys = np.unique(np.concatenate([pool_hits[m] for m in motifs]))                  # unique and sorted (the + and - strand hit can have the same centre)
    site = np.cumsum(np.diff(keys, prepend=keys[0] - 1000) > 10)
    first = np.searchsorted(keys, window_first, "left")
    last = np.searchsorted(keys, window_last, "right")
    n = last - first
    gene = np.repeat(window_gene, n)                                                   # every hit centre inside a window: (gene, site)
    hit = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(first, n)
    pair = np.unique(gene.astype(np.int64) * (site[-1] + 1) + site[hit])
    return k, np.bincount(pair // (site[-1] + 1), minlength=len(score))


if __name__ == "__main__":
    pairs = pd.read_csv(here / "rand42_sets_pairs.tsv", sep="\t")
    sets = {int(k): g.pool_motif.tolist() for k, g in pairs.groupby("set")}
    missing = sorted({m for v in sets.values() for m in v if m not in pool_hits})
    if missing:
        sys.exit(f"{len(missing)} pool motifs have no hits in {scan / 'hits_pool'}, for example {missing[0]}")
    with Pool(6) as pool:
        result = dict(pool.imap_unordered(count_set, sets.items()))
    print("sets", len(result), "mean sites per gene", round(float(np.mean([result[k].mean() for k in result])), 1))

    table = score[["ENSEMBL"]].copy()
    for k in sorted(result):
        table[f"n_rand{k:03d}"] = result[k]
    table = table.drop_duplicates("ENSEMBL")                                           # one row per Ensembl gene, like the score table in steps 5 and 7
    out_file.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_file, index=False)
    print("written", out_file, table.shape)
