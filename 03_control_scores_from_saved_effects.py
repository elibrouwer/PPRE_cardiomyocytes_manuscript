"""Control scores for the atlas gene-level tests, computed from the per-gene effects the MyDRE run saved.
Question: is the slope of the gene-level t on the PPRE score specific to the score, or do control scores give the same slopes?
Controls: (a) promoter length, (b) promoter GC, (c) the PPRE score shuffled within promoter length x GC groups (200 shuffles),
          (d) alternative PPRE score files. No atlas needed.
Usage: python 03_control_scores_from_saved_effects.py <repo_root> <out_dir>"""
import sys, numpy as np, pandas as pd
from patsy import dmatrix
repo, out = (sys.argv + [".", "."])[1:3]
ctrl_csv = sys.argv[3] if len(sys.argv) > 3 else None     # permuted_PWM_gene_counts.csv: hits of 10 sets of 30 column-permuted PWMs per gene
score_full = sys.argv[4] if len(sys.argv) > 4 else None   # PPRE_gene_scores_sitecount.csv (length decile and GC tertile per gene)
rng = np.random.default_rng(20261123)
eff = pd.read_csv(f"{repo}/Results_gene_level/tables/gene_level_effects_covariate_models.csv")
cov = pd.read_csv(f"{repo}/PPRE_promoter_covariates.csv").rename(columns={"ensembl": "gene"})
eff = eff.merge(cov, on="gene", how="left")
eff = eff[eff.contrast.str.contains("covariates") & ~eff.contrast.str.contains("no covariates")]
alts = {}
for name, f in {"original_sum": "PPRE_original_sum_ranked.bed", "v3": "PPRE_v3_ranked.bed", "p1e5": "PPRE_sitecount_ranked_notebook05_p1e5.bed"}.items():
    try:
        a = pd.read_csv(f"{repo}/v3_gene_lists/{f}", sep="\t"); a = a.rename(columns={"ensembl_genes": "gene"})
        sc = [c for c in a.columns if c == "score"][0]; alts[name] = a.set_index("gene")[sc]
    except Exception as e: print("alt score skipped", name, e)

def z(x): x = np.asarray(x, float); return (x - x.mean()) / x.std()
def slope(t, s, X):          # coefficient of s in t ~ s + X
    D = np.column_stack([np.ones(len(t)), z(s), X]); b = np.linalg.lstsq(D, t, rcond=None)[0]; return b[1]

ctrl = {}
if ctrl_csv and score_full:      # permuted-PWM control scores: hit count -> percentile within promoter-length decile x GC tertile (same as the real score)
    cc = pd.read_csv(ctrl_csv); sf = pd.read_csv(score_full)[["ENSEMBL", "length_decile", "gc_tertile"]]
    cc = cc.merge(sf, on="ENSEMBL", how="inner")
    for col in [c for c in cc.columns if c.startswith("n_ctrl")]:
        ctrl[col] = pd.Series(cc.groupby(["length_decile", "gc_tertile"])[col].rank(pct=True, method="average").values * 100, index=cc.ENSEMBL.values)
    print("permuted-PWM control scores:", len(ctrl), "sets,", len(cc), "genes")
rows = []
for c, d in eff.groupby("contrast"):
    d = d.dropna(subset=["t", "score", "mean_log2cpm", "promoter_length", "promoter_gc"]).copy()
    X = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": d.mean_log2cpm.values}))
    t = d.t.values
    r = {"contrast": c, "n_genes": len(d), "PPRE": slope(t, d.score, X),
         "log_promoter_length": slope(t, np.log(d.promoter_length), X), "promoter_GC": slope(t, d.promoter_gc, X)}
    # PPRE slope after also adjusting for length and GC (partial)
    X2 = np.column_stack([X, z(np.log(d.promoter_length)), z(d.promoter_gc)]); r["PPRE_adj_length_GC"] = slope(t, d.score, X2)
    # shuffled within length x GC groups
    g = pd.qcut(np.log(d.promoter_length), 6, labels=False, duplicates="drop").astype(str) + "_" + pd.qcut(d.promoter_gc, 6, labels=False, duplicates="drop").astype(str)
    idx = pd.Series(np.arange(len(d))).groupby(g.values).apply(list).tolist(); sh = []
    for _ in range(200):
        s = d.score.values.copy()
        for i in idx: s[i] = s[i][rng.permutation(len(i))]
        sh.append(slope(t, s, X))
    r["shuffled_mean"] = np.mean(sh); r["shuffled_sd"] = np.std(sh)
    r["PPRE_z_vs_shuffled"] = (r["PPRE"] - np.mean(sh)) / np.std(sh)
    if ctrl:
        cs = []
        for n, a in ctrl.items():
            dd = d[d.gene.isin(a.index)]; Xa = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": dd.mean_log2cpm.values}))
            cs.append(slope(dd.t.values, a.loc[dd.gene].values, Xa))
        r["permPWM_mean"] = np.mean(cs); r["permPWM_sd"] = np.std(cs, ddof=1); r["permPWM_min"] = np.min(cs); r["permPWM_max"] = np.max(cs)
        r["PPRE_z_vs_permPWM"] = (r["PPRE"] - np.mean(cs)) / np.std(cs, ddof=1)
    for n, a in alts.items():
        dd = d[d.gene.isin(a.index)]
        if len(dd) > 1000:
            Xa = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": dd.mean_log2cpm.values})); r[f"alt_{n}"] = slope(dd.t.values, a.loc[dd.gene].values, Xa)
    rows.append(r)
res = pd.DataFrame(rows).sort_values("contrast"); res.to_csv(f"{out}/control_score_slopes.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 48)
res["contrast"] = res.contrast.str.replace(" | covariates", "", regex=False).str.replace(" vs other CM states", "")
print(res.round(3).to_string(index=False))
st = res[res.contrast.str.startswith("state")]
print("\nCorrelation across the", len(st), "state contrasts of the PPRE slope with: ")
for k in ["log_promoter_length", "promoter_GC", "permPWM_mean", "alt_original_sum", "alt_v3", "alt_p1e5"]:
    if k in st: print(f"  {k}: Pearson r = {np.corrcoef(st.PPRE, st[k])[0,1]:.2f}, Spearman r = {st.PPRE.corr(st[k], method='spearman'):.2f}")
