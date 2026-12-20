"""Site counts per gene for the 100 shuffled motif sets (hit centres from run_shuffles.sh), with the same rules as count_sites.py, and the table of all sets.
usage: python count_compact.py [scan folder] [output folder]
  scan folder    folder with hits100/sNNN.txt.gz (run_shuffles.sh), gene_windows.bed and site_counts_ucsc_windows.csv.gz (count_sites.py)   default: data_external/promoter_window_scans
  output folder  default: data/ of this repository
Writes <output folder>/tables/site_counts_real_and_shuffled_motifs.csv.gz: sites per gene for the real motifs (real), the 100 shuffled copies (s001 ... s100),
the 5 earlier column-permuted copies (perm01 ... perm05) and the reversed copy (rev).
The genes and their order are those of site_counts_ucsc_windows.csv.gz, so that all columns of the table belong to the same genes (the counts of the shuffled sets are
assigned to genes by position, so never combine them with a table that is in another order)."""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

root = Path(__file__).resolve().parents[2]
scan = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "data_external" / "promoter_window_scans"
data_out = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "data"

real = pd.read_csv(scan / "site_counts_ucsc_windows.csv.gz", dtype={"ENTREZID": str})        # made by count_sites.py: the real, permuted and reversed motifs
win = pd.read_csv(scan / "gene_windows.bed", sep="\t", header=None, names=["chr", "s0", "e", "entrez"], dtype={"entrez": str})
win = win[win.entrez.isin(real.ENTREZID)]
gene_pos = pd.Series(np.arange(len(real)), index=real.ENTREZID)
windows_by_chr = {c: g for c, g in win.groupby("chr")}


def count_one_set(k):
    h = pd.read_csv(scan / "hits100" / f"s{k:03d}.txt.gz", sep="\t", header=None, names=["chr", "c"], dtype={"chr": str, "c": np.int64})
    h = h.drop_duplicates().sort_values(["chr", "c"]).reset_index(drop=True)          # the hit of the + and the - strand can have the same centre
    h["site"] = ((h.chr != h.chr.shift()) | (h.c.diff() > 10)).cumsum()
    hits_by_chr = {chrom: g for chrom, g in h.groupby("chr")}
    pairs = []
    for chrom, chrom_windows in windows_by_chr.items():
        if chrom not in hits_by_chr:
            continue
        hh = hits_by_chr[chrom]
        c, site = hh.c.to_numpy(), hh.site.to_numpy()
        for s0, e, gene in zip(chrom_windows.s0.to_numpy(), chrom_windows.e.to_numpy(), chrom_windows.entrez.to_numpy()):
            a, b = np.searchsorted(c, s0 + 1, "left"), np.searchsorted(c, e, "right")
            if b > a:
                pairs.append(pd.DataFrame({"g": gene, "site": site[a:b]}))
    p = pd.concat(pairs).drop_duplicates()
    return k, np.bincount(gene_pos.reindex(p.g).to_numpy(), minlength=len(real))


if __name__ == "__main__":
    n_sets = 100
    missing = [k for k in range(1, n_sets + 1) if not (scan / "hits100" / f"s{k:03d}.txt.gz").exists()]
    if missing:
        sys.exit(f"{len(missing)} shuffled sets are missing in {scan / 'hits100'} (run run_shuffles.sh first), for example s{missing[0]:03d}")
    with Pool(6) as pool:
        result = dict(pool.imap_unordered(count_one_set, range(1, n_sets + 1)))

    shuffled = pd.DataFrame({f"s{k:03d}": result[k] for k in range(1, n_sets + 1)})
    table = pd.concat([real[["ENTREZID", "ENSEMBL", "SYMBOL", "promoter_length", "promoter_gc", "n_tss", "real"]], shuffled,
                       real[["perm01", "perm02", "perm03", "perm04", "perm05", "rev"]]], axis=1)
    print("shuffled sets", n_sets, "mean sites per gene", round(float(np.mean([result[k].mean() for k in result])), 1))
    (data_out / "tables").mkdir(parents=True, exist_ok=True)
    table.to_csv(data_out / "tables" / "site_counts_real_and_shuffled_motifs.csv.gz", index=False)
