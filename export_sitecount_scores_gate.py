"""Site-count score with the hit gate as an argument (decision D2 of 2026-11-27: gate 1e-4). Standalone: it does not need the mouse cache, the site models or the ChIP peaks.
usage:  PPRE_CACHE_DIR=C:/ppre_cache python export_sitecount_scores_gate.py [gate=1e-4]
Writes PPRE_gene_scores_sitecount_p<gate>.csv. The original p<=1e-5 file (export_sitecount_scores.py) is not touched.
Definition (identical to export_sitecount_scores.py, only the gate is a parameter): every hit with p <= gate is assigned to every gene whose TSS lies within -3000..+1000
(distance signed by the gene strand, i.e. strand-agnostic, no nearest-TSS rule); hits within 10 bp are merged into one site; n_sites = sites per gene;
PPRE_score_percentile = average-rank percentile of n_sites within promoter-length decile x GC tertile.
Check: gate 1e-5 must reproduce PPRE_gene_scores_sitecount.csv exactly."""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq

GATE = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-4
DLO, DHI = -3000, 1000
CACHE = Path(os.environ["PPRE_CACHE_DIR"]); V4 = Path(__file__).resolve().parent

gh = pd.read_parquet(CACHE / "human" / "genes.parquet"); th = pd.read_parquet(CACHE / "human" / "tss.parquet")
cov = pd.DataFrame({"lpl": np.log10(gh.prom_len.clip(lower=1)).to_numpy(), "gc": gh.gc.fillna(gh.gc.median()).to_numpy()})
tt = th.assign(sgn=np.where(th.strand == "+", 1, -1))
gpos = pd.Series(np.arange(len(gh)), index=gh.gene_idx.to_numpy())

HI, PI = [], []; nh = 0
for k in sorted(tt.cidx.unique()):          # hits with p <= gate near a TSS, per chromosome (window -10000..+3000 as in v4robust.py; narrowed to the score window below)
    tab = pq.read_table(CACHE / "human42" / "hits.parquet", columns=["cidx", "start0", "end", "pvalue", "motif_id"], filters=[("cidx", "==", int(k)), ("pvalue", "<=", GATE)]).to_pandas()
    if not len(tab): continue
    tk = tt[tt.cidx == k].sort_values("tss"); ts = tk.tss.to_numpy(np.int64); tg = tk.gene_idx.to_numpy(); sg = tk.sgn.to_numpy()
    c = ((tab.start0 + tab.end) // 2).to_numpy(np.int64)
    lo = np.searchsorted(ts, c - 10000, "left"); hi = np.searchsorted(ts, c + 10000, "right"); n = hi - lo
    hid = np.repeat(np.arange(len(tab)), n); offs = np.cumsum(n) - n; ti = np.arange(n.sum()) - np.repeat(offs, n) + np.repeat(lo, n)
    d = (c[hid] - ts[ti]) * sg[ti]; keep = (d >= -10000) & (d <= 3000)
    pr = pd.DataFrame({"hit_id": hid[keep] + nh, "gene_idx": tg[ti][keep], "d": d[keep].astype(float)})
    hu = np.unique(pr.hit_id.to_numpy() - nh)
    HI.append(pd.DataFrame({"hit_id": hu + nh, "cidx": k, "c": c[hu], "p": tab.pvalue.to_numpy()[hu]})); PI.append(pr); nh += len(tab)
Hn = pd.concat(HI, ignore_index=True); Pn = pd.concat(PI, ignore_index=True)
print(f"hits near TSS (p <= {GATE:g}): {len(Hn):,}; hit-gene pairs {len(Pn):,}", flush=True)

hs = Hn[Hn.p <= GATE].sort_values(["cidx", "c"]).copy()
hs["locus"] = (((hs.cidx.diff().fillna(1) != 0) | (hs.c.diff().fillna(99) > 10))).cumsum().to_numpy()    # sites within 10 bp merged (across motifs)
p = Pn[(Pn.d >= DLO) & (Pn.d <= DHI) & Pn.hit_id.isin(hs.hit_id)].merge(hs[["hit_id", "locus"]], on="hit_id")
lg = p.groupby(["gene_idx", "locus"]).size().reset_index(); lg["gp"] = gpos.reindex(lg.gene_idx).to_numpy()
n_sites = np.bincount(lg.gp, minlength=len(gh)).astype(float)

dec = pd.qcut(cov.lpl, 10, labels=False, duplicates="drop"); gct = pd.qcut(cov.gc, 3, labels=False, duplicates="drop")
pct = pd.DataFrame({"n": n_sites, "d": dec, "g": gct}).groupby(["d", "g"]).n.rank(pct=True, method="average").to_numpy() * 100
out = pd.DataFrame({"ENSEMBL": gh.ENSEMBL, "SYMBOL": gh.SYMBOL, "n_sites": n_sites.astype(int), "promoter_length": gh.prom_len.to_numpy(), "promoter_gc": gh.gc.to_numpy(),
                    "length_decile": dec + 1, "gc_tertile": gct + 1, "PPRE_score_percentile": pct})
name = f"PPRE_gene_scores_sitecount_p{GATE:g}.csv"
out.to_csv(V4 / name, index=False)
print(out.describe().round(2).to_string()); print("gate", GATE, "| genes:", len(out), "| genes without sites:", int((n_sites == 0).sum()), "| wrote", name)
