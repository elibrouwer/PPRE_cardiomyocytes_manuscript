"""Counts PPRE sites per gene from the FIMO scans of the promoter windows (real motifs, 5 column-permuted copies, reversed copy; run_scans.sh).
Counting follows step 4: hit centre = (start - 1 + stop) // 2 in genome coordinates; hits of all motifs less than 10 bp apart are merged into one site
(gap between centres of at most 9 positions); a site belongs to a gene when a hit centre lies in one of the promoter windows of the gene (UCSC transcript windows).
The genes and their order are those of results/04_ppre_score/PPRE_gene_scores_sitecount.csv, so real and shuffled motifs are ranked within exactly the same groups.
usage: python count_sites.py [scan folder] [output folder]
  scan folder    folder with gene_windows.bed (export_windows.R) and out/<set>/fimo.tsv (run_scans.sh)   default: data_external/promoter_window_scans
  output folder  default: data/ of this repository
Writes <scan folder>/site_counts_ucsc_windows.csv.gz (all genes) and <output folder>/controls/site_counts_real_shuffled.csv.gz (Figure 4C)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd

root = Path(__file__).resolve().parents[2]
scan = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "data_external" / "promoter_window_scans"
data_out = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "data"
SETS = ["real", "perm01", "perm02", "perm03", "perm04", "perm05", "rev"]

pub = pd.read_csv(root / "results" / "04_ppre_score" / "PPRE_gene_scores_sitecount.csv", dtype={"ENTREZID": str})
win = pd.read_csv(scan / "gene_windows.bed", sep="\t", header=None, names=["chr", "s0", "e", "entrez"], dtype={"entrez": str})
win = win[win.entrez.isin(pub.ENTREZID)]
gene_pos = pd.Series(np.arange(len(pub)), index=pub.ENTREZID)


def hit_centres(name):
    hits = pd.read_csv(scan / "out" / name / "fimo.tsv", sep="\t", comment="#", usecols=["sequence_name", "start", "stop"], dtype={"sequence_name": str})
    parts = hits.sequence_name.str.rsplit("|", n=1, expand=True)               # <chromosome>|<start of the window>
    window_start = parts[1].astype(np.int64)
    genome_start, genome_stop = window_start + hits.start, window_start + hits.stop     # 1-based genome coordinates
    return pd.DataFrame({"chr": parts[0].to_numpy(), "c": ((genome_start - 1 + genome_stop) // 2).to_numpy()})


def site_counts(name):
    h = hit_centres(name).sort_values(["chr", "c"]).reset_index(drop=True)
    new_site = (h.chr != h.chr.shift()) | (h.c.diff() > 10)
    h["site"] = new_site.cumsum()
    hits_by_chr = {chrom: g for chrom, g in h.groupby("chr")}
    pairs = []
    for chrom, chrom_windows in win.groupby("chr"):
        if chrom not in hits_by_chr:
            continue
        hh = hits_by_chr[chrom]
        c, site = hh.c.to_numpy(), hh.site.to_numpy()
        for s0, e, gene in zip(chrom_windows.s0.to_numpy(), chrom_windows.e.to_numpy(), chrom_windows.entrez.to_numpy()):
            a, b = np.searchsorted(c, s0 + 1, "left"), np.searchsorted(c, e, "right")    # window = 1-based s0 + 1 .. e
            if b > a:
                pairs.append(pd.DataFrame({"g": gene, "site": site[a:b]}))
    p = pd.concat(pairs).drop_duplicates()
    return np.bincount(gene_pos.reindex(p.g).to_numpy(), minlength=len(pub)), len(h), h.site.nunique()


counts = {}
for name in SETS:
    counts[name], n_hits, n_sites = site_counts(name)
    print(name, "hits", n_hits, "sites", n_sites, "mean sites per gene", round(counts[name].mean(), 1), flush=True)

table = pub[["ENTREZID", "ENSEMBL", "SYMBOL", "promoter_length", "promoter_gc", "n_tss"]].copy()
for name in SETS:
    table[name] = counts[name]
difference = table.real - pub.n_sites
print(f"check against n_sites of the score table: identical for {100 * (difference == 0).mean():.2f}% of genes, "
      f"r = {np.corrcoef(table.real, pub.n_sites)[0, 1]:.5f}, mean difference {difference.mean():.3f}")
table["published_n_sites"] = pub.n_sites.to_numpy()
table.to_csv(scan / "site_counts_ucsc_windows.csv.gz", index=False)

(data_out / "controls").mkdir(parents=True, exist_ok=True)
table.drop_duplicates("ENSEMBL")[["ENSEMBL"] + SETS].to_csv(data_out / "controls" / "site_counts_real_shuffled.csv.gz", index=False)
