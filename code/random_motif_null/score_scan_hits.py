"""score_scan_hits.py -- turn FIMO hits on the promoter union into the PPRE site-count score, exactly as export_sitecount_scores_gate.py does for the real 42-motif scan.

Used for the like-for-like control motifs (42 random non-NR HOCOMOCO motifs per set, scanned on the same unmasked promoter union FASTA with the same FIMO settings).
Definition (identical to the real score): hits with p <= GATE are assigned to every gene whose TSS lies within -3000..+1000 (distance signed by gene strand, strand-agnostic),
hits within 10 bp are merged into one site (across motifs), n_sites = merged sites per gene, percentile within promoter-length decile x GC tertile (average rank).

usage:
  PPRE_CACHE_DIR=C:/ppre_cache python score_scan_hits.py check <fimo.tsv of the real 42 motifs on promoter_union.fa>   # must reproduce PPRE_gene_scores_sitecount_p0.0001.csv
  PPRE_CACHE_DIR=C:/ppre_cache python score_scan_hits.py score <hits_dir> <out_csv> [gate=1e-4]                           # one reduced hits file per set: <hits_dir>/randNNN.tsv.gz
  PPRE_CACHE_DIR=C:/ppre_cache python score_scan_hits.py sets <pairs.tsv> <pool_hits_dir> <out_csv> [workers=4] [K=all]       # sets built from pool motifs scanned once (hits_pool/*.tsv.gz)
Reduced hits file columns (tab separated, no header): motif_id, sequence_name, start, stop, p-value."""
import os, sys, glob
from pathlib import Path
import numpy as np, pandas as pd

CACHE = Path(os.environ["PPRE_CACHE_DIR"])
gh = pd.read_parquet(CACHE / "human" / "genes.parquet"); th = pd.read_parquet(CACHE / "human" / "tss.parquet")
cov = pd.DataFrame({"lpl": np.log10(gh.prom_len.clip(lower=1)).to_numpy(), "gc": gh.gc.fillna(gh.gc.median()).to_numpy()})
tt = th.assign(sgn=np.where(th.strand == "+", 1, -1))
gpos = pd.Series(np.arange(len(gh)), index=gh.gene_idx.to_numpy())
DLO, DHI = -3000, 1000
TSS_BY_CHR = {int(k): tt[tt.cidx == k].sort_values("tss") for k in tt.cidx.unique()}
dec = pd.qcut(cov.lpl, 10, labels=False, duplicates="drop"); gct = pd.qcut(cov.gc, 3, labels=False, duplicates="drop")


def parse_hits(df):
    """df with columns sequence_name, start, stop, p -> cidx, c (centre), p. sequence_name = '<cidx>|<window start0>'."""
    sp = df.sequence_name.str.split("|", expand=True)
    cidx = sp[0].astype(int).to_numpy(); w0 = sp[1].astype(np.int64).to_numpy()
    start0 = w0 + df.start.to_numpy(np.int64) - 1; end = w0 + df.stop.to_numpy(np.int64)
    return pd.DataFrame({"cidx": cidx, "c": (start0 + end) // 2, "p": df.p.to_numpy(float)})


def site_counts(h, gate=1e-4):
    h = h[h.p <= gate].sort_values(["cidx", "c"]).reset_index(drop=True)
    h["locus"] = (((h.cidx.diff().fillna(1) != 0) | (h.c.diff().fillna(99) > 10))).cumsum().to_numpy()     # sites within 10 bp merged, across motifs
    pairs = []
    for k, hk in h.groupby("cidx"):
        tk = TSS_BY_CHR.get(int(k))
        if tk is None: continue
        ts = tk.tss.to_numpy(np.int64); tg = tk.gene_idx.to_numpy(); sg = tk.sgn.to_numpy(); c = hk.c.to_numpy(np.int64)
        lo = np.searchsorted(ts, c - 10000, "left"); hi = np.searchsorted(ts, c + 10000, "right"); n = hi - lo
        hid = np.repeat(np.arange(len(hk)), n); offs = np.cumsum(n) - n; ti = np.arange(n.sum()) - np.repeat(offs, n) + np.repeat(lo, n)
        d = (c[hid] - ts[ti]) * sg[ti]; keep = (d >= DLO) & (d <= DHI)
        pairs.append(pd.DataFrame({"gene_idx": tg[ti][keep], "locus": hk.locus.to_numpy()[hid[keep]]}))
    p = pd.concat(pairs, ignore_index=True).drop_duplicates()
    gp = gpos.reindex(p.gene_idx).to_numpy()
    return np.bincount(gp, minlength=len(gh)).astype(float)


def percentile(n_sites):
    return pd.DataFrame({"n": n_sites, "d": dec, "g": gct}).groupby(["d", "g"]).n.rank(pct=True, method="average").to_numpy() * 100


def read_hits(path):
    if str(path).endswith(".gz") or "reduced" in str(path):
        df = pd.read_csv(path, sep="\t", header=None, names=["motif_id", "sequence_name", "start", "stop", "p"], dtype={"sequence_name": str})
    else:                                    # full FIMO tsv
        df = pd.read_csv(path, sep="\t", comment="#", usecols=["motif_id", "sequence_name", "start", "stop", "p-value"], dtype={"sequence_name": str}).rename(columns={"p-value": "p"})
        df = df.dropna(subset=["start"])
    return parse_hits(df)


_POOL = None
def _load_pool(pool_dir):
    global _POOL
    if _POOL is None:
        d = {}
        for f in sorted(glob.glob(str(Path(pool_dir) / "pool_batch*.tsv.gz"))):
            df = pd.read_csv(f, sep="	", header=None, names=["motif_id", "sequence_name", "start", "stop", "p"], dtype={"sequence_name": str})
            h = parse_hits(df); h["motif_id"] = df.motif_id.to_numpy()
            for m, g in h.groupby("motif_id"): d[m] = g[["cidx", "c", "p"]].reset_index(drop=True)
        _POOL = d
    return _POOL


def _one_set(args):
    k, motifs, pool_dir = args
    pool = _load_pool(pool_dir); miss = [m for m in motifs if m not in pool]
    h = pd.concat([pool[m] for m in motifs if m in pool], ignore_index=True)
    return k, site_counts(h), miss


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        n = site_counts(read_hits(sys.argv[2]))
        ref = pd.read_csv(Path(__file__).resolve().parents[2] / ".." / "results" / "PPRE_score_v4" / "PPRE_gene_scores_sitecount_p0.0001.csv") if False else None
        ref_path = sys.argv[3] if len(sys.argv) > 3 else "PPRE_gene_scores_sitecount_p0.0001.csv"
        ref = pd.read_csv(ref_path)
        print("genes", len(n), "| reference genes", len(ref), "| n_sites identical:", bool((ref.n_sites.to_numpy() == n).all()),
              "| max abs diff", int(np.abs(ref.n_sites.to_numpy() - n).max()), "| genes differing", int((ref.n_sites.to_numpy() != n).sum()),
              "| Spearman", float(pd.Series(n).corr(ref.n_sites, method="spearman")))
    elif mode == "sets":
        from concurrent.futures import ProcessPoolExecutor
        pairs, pool_dir, out_csv = sys.argv[2], sys.argv[3], sys.argv[4]; workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
        pr = pd.read_csv(pairs, sep="	"); sets = {int(k): g.pool_motif.tolist() for k, g in pr.groupby("set")}
        if len(sys.argv) > 6 and sys.argv[6] != "all": sets = {k: v for k, v in sets.items() if k <= int(sys.argv[6])}
        out = {"ENSEMBL": gh.ENSEMBL.to_numpy()}; done = 0
        with ProcessPoolExecutor(workers) as ex:
            for k, n, miss in ex.map(_one_set, [(k, v, pool_dir) for k, v in sets.items()]):
                out[f"n_rand{k:03d}"] = n.astype(int); done += 1
                print(f"[{done}/{len(sets)}] set {k:03d}: median sites {np.median(n):.0f}, zero-site genes {(n == 0).sum()}" + (f", MISSING motifs {miss}" if miss else ""), flush=True)
        pd.DataFrame(out).to_csv(out_csv, index=False); print("wrote", out_csv)
    elif mode == "score":
        hits_dir, out_csv = sys.argv[2], sys.argv[3]; gate = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-4
        files = sorted(glob.glob(str(Path(hits_dir) / "rand*.tsv.gz"))); out = {"ENSEMBL": gh.ENSEMBL.to_numpy()}
        for i, f in enumerate(files, 1):
            k = Path(f).name.split(".")[0].replace("rand", "")
            n = site_counts(read_hits(f), gate); out[f"n_rand{k}"] = n.astype(int); out[f"v_rand{k}"] = percentile(n)
            print(f"[{i}/{len(files)}] {Path(f).name}: median sites {np.median(n):.0f}, zero-site genes {(n == 0).sum()}", flush=True)
        pd.DataFrame(out).to_csv(out_csv, index=False); print("wrote", out_csv)
