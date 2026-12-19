"""Hit-level specificity against REAL non-nuclear-receptor motifs (same test as v4ctrl42.py, comparator = HOCOMOCO pool motifs instead of permuted/reversed copies).
For every motif: within-GC-band AUC (10 flank-GC bins, weighted) of -log10 p between hits that overlap a ChIP-seq peak and hits that do not, for six ChIP sets; the motif value is the median over the sets.
Question: is the median AUC of the 42 PPAR/RXR motifs (0.58 in ctrl42_motif_summary.tsv) higher than that of non-NR motifs scanned the same way?
Input : hits_pool/pool_batch*.tsv.gz (motif_id, sequence_name, start, stop, p-value; WSL scan of the pool on promoter_union.fa), copied to a local folder.
Run   : PPRE_CACHE_DIR=C:/ppre_cache HPEAKS=C:/ppre_cache/peaks_chipatlas python v4ctrl42_pool.py <hits_dir> [out_dir] [real_out_dir]  (once on the real 42-motif scan, once on the pool)"""
import os, sys, glob, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ["PPRE_CACHE_DIR"]); HPEAKS = Path(os.environ["HPEAKS"])
sys.path.insert(0, str(HERE.parents[1] / "PPARA_liver_ChIP_validation" / "scripts"))
from annot import load_gc_bins, LocalGC          # noqa
from common import STD_CHR, IntervalSet          # noqa
POOL = Path(sys.argv[1]); OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
SETS = ["PPARG_adipocyte", "PPARG_digestive_tract", "PPARG_liver", "RXRA_liver", "RXRA_breast", "RXRA_other_cells"]
t0 = time.time()
def say(m): print(f"[{time.time()-t0:5.0f}s] {m}", flush=True)
PK = {}
for s_ in SETS:
    p = pd.read_parquet(HPEAKS / f"{s_}.parquet"); PK[s_] = IntervalSet(p.cidx.to_numpy(), p.start0.to_numpy(), p.end.to_numpy())
lg = LocalGC(load_gc_bins("human"))

def strat_auc(y, sc, gcv, nb=10):
    q = pd.qcut(gcv, nb, labels=False, duplicates="drop"); num = den = 0.0
    for b in np.unique(q[~pd.isna(q)]):
        m = q == b; yy = y[m]
        if yy.min() == yy.max(): continue
        w = yy.sum() * (~yy).sum(); num += w * roc_auc_score(yy, sc[m]); den += w
    return num / den if den > 0 else np.nan

rng = np.random.default_rng(20261124); rows = []; counts = []
for f in sorted(glob.glob(str(POOL / "pool_batch*.tsv.gz"))):
    df = pd.read_csv(f, sep="\t", header=None, names=["motif_id", "sequence_name", "start", "stop", "p"], dtype={"sequence_name": str})
    sp = df.sequence_name.str.split("|", expand=True); w0 = sp[1].astype(np.int64).to_numpy()
    H = pd.DataFrame({"motif": df.motif_id.to_numpy(), "cidx": sp[0].astype(int).to_numpy(), "start0": w0 + df.start.to_numpy(np.int64) - 1, "end": w0 + df.stop.to_numpy(np.int64), "p": df.p.to_numpy(float)})
    cen = (H.start0.to_numpy() + H.end.to_numpy()) // 2
    H["flank_gc"] = lg.query(STD_CHR, H.cidx.to_numpy(), cen, half=250); H["s"] = (-np.log10(H.p.clip(lower=1e-12))).clip(4, 12)
    LAB = {s_: PK[s_].overlaps(H.cidx.to_numpy(), H.start0.to_numpy(), H.end.to_numpy()).astype(bool) for s_ in SETS}
    for mot, g in H.groupby("motif"):
        counts.append(dict(motif=mot, n_hits=len(g))); idx = g.index.to_numpy(); gcv = g.flank_gc.to_numpy(); sc = g.s.to_numpy()
        for s_ in SETS:
            y = LAB[s_][idx]
            if y.sum() < 10 or (~y).sum() < 10: rows.append(dict(motif=mot, chip=s_, n_pos=int(y.sum()), auc=np.nan)); continue
            pos = np.flatnonzero(y); neg = np.flatnonzero(~y)
            if len(neg) > 300000: neg = rng.choice(neg, 300000, replace=False)
            ii = np.r_[pos, neg]; yy = np.r_[np.ones(len(pos), bool), np.zeros(len(neg), bool)]
            rows.append(dict(motif=mot, chip=s_, n_pos=int(len(pos)), auc=strat_auc(yy, sc[ii], gcv[ii])))
    say(f"{Path(f).name}: {len(H):,} hits, {H.motif.nunique()} motifs")
A = pd.DataFrame(rows); A.to_csv(OUT / "pool_auc_by_chip.tsv", sep="\t", index=False)
pd.DataFrame(counts).to_csv(OUT / "pool_hit_counts.tsv", sep="\t", index=False)
M = A.groupby("motif").auc.median()
REAL = Path(sys.argv[3]) if len(sys.argv) > 3 else None      # folder with the pool_auc_by_chip.tsv of the 42 real motifs, produced by this script on the real scan (same peaks, same code)
real = pd.read_csv(REAL / "pool_auc_by_chip.tsv", sep="\t").groupby("motif").auc.median().dropna() if REAL is not None else pd.read_csv(HERE / "ctrl42_motif_summary.tsv", sep="\t", index_col=0)["real"].dropna()
a = stats.mannwhitneyu(real, M.dropna(), alternative="greater")
say(f"median AUC: 42 PPAR/RXR motifs {real.median():.3f} | {len(M.dropna())} pool motifs {M.median():.3f} (IQR {M.quantile(.25):.3f}-{M.quantile(.75):.3f}, max {M.max():.3f})")
say(f"share of pool motifs with median AUC >= the real median ({real.median():.3f}): {(M >= real.median()).mean():.3f} | Mann-Whitney real > pool: p = {a.pvalue:.3g}")
pd.DataFrame({"set": ["real_42", "pool"], "n": [len(real), len(M.dropna())], "median_auc": [real.median(), M.median()]}).to_csv(OUT / "pool_vs_real_summary.tsv", sep="\t", index=False)
