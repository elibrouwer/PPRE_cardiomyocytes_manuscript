"""03_controls_atlas_mydre.py -- specificity controls for the gene-level tests of the PPRE score (run on MyDRE, after 02_atlas_gene_level_tests.py).

    python 03_controls_atlas_mydre.py --h5ad Results/vcm_clustered.h5ad --out Results_gene_level_controls
    python 03_controls_atlas_mydre.py --test                      # synthetic data, no atlas needed

Question   The slopes of the gene-level effects on the PPRE score (script 02) change sign between cell states and follow promoter GC. Are they specific
           to the PPRE sites, or do control scores give the same slopes?
Part A     (no atlas) Effects saved by script 02 (Results_gene_level/tables/gene_level_effects_covariate_models.csv) regressed on: the PPRE score, the PPRE score
           after adjustment for promoter length and GC, a score shuffled within promoter length x GC classes, promoter GC, promoter length, and 10 control scores
           built from column-permuted PWMs (hits per promoter, percentile within length decile x GC tertile, like the real score).
Part B     (atlas) Co-variation of every gene with PPARA, PPARD, PPARG, RXRA, RXRB and RXRG across donors (partial Spearman), regressed on the same scores.
           RXRB and PPARG are taken from the whole expressed gene set, because RXRB is not in the scored list.
Inputs     Results_gene_level/ (output of script 02), PPRE_promoter_covariates.csv, PPRE_gene_scores_sitecount.csv, permuted_PWM_gene_counts.csv,
           v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed (all in the repository root; script 02 and this script must be in the same folder).
Output     tables/control_slopes_effects.csv, tables/control_slopes_receptors.csv, numbers_controls.md, run_log.txt in --out.
"""
import argparse
import importlib.util
import sys
import tempfile
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.special import ndtri
import pandas as pd
from patsy import dmatrix

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("m02", HERE / "02_atlas_gene_level_tests.py")
m02 = importlib.util.module_from_spec(spec)
sys.modules["m02"] = m02
spec.loader.exec_module(m02)
RECS = ("PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG")


def z(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / x.std()


def slope(t, s, X):
    D = np.column_stack([np.ones(len(t)), z(s), X])
    return np.linalg.lstsq(D, t, rcond=None)[0][1]


def percentile_in_groups(df, col):
    return df.groupby(["length_decile", "gc_tertile"])[col].rank(pct=True, method="average").values * 100


CONTROL_FILE = "permuted_PWM_gene_counts.csv"      # or random_motif_gene_counts.csv (random non-PPAR motifs, see random_motif_null/); set with --control-csv


def control_scores(root):
    """Control scores (one per column n_*; index = Ensembl id) and the length/GC table; empty if the files are missing."""
    f1, f2 = root / CONTROL_FILE, root / "PPRE_gene_scores_sitecount.csv"
    if not (f1.exists() and f2.exists()):
        return {}, None
    cc = pd.read_csv(f1).merge(pd.read_csv(f2)[["ENSEMBL", "length_decile", "gc_tertile"]], on="ENSEMBL")
    return {c: pd.Series(percentile_in_groups(cc, c), index=cc.ENSEMBL.values) for c in cc.columns if c.startswith("n_")}, cc


def shuffle_within(score, groups, rng):
    s = score.copy()
    for idx in pd.Series(np.arange(len(score))).groupby(groups).apply(list):
        s[idx] = s[idx][rng.permutation(len(idx))]
    return s


def part_a(cfg, root, rng):
    eff = pd.read_csv(cfg.effects_csv)
    cov = pd.read_csv(root / "PPRE_promoter_covariates.csv").rename(columns={"ensembl": "gene"})
    eff = eff.merge(cov, on="gene", how="left")
    eff = eff[eff.contrast.str.endswith("| covariates") & ~eff.contrast.str.contains("no covariates")]
    ctrl, _ = control_scores(root)
    m02.say(cfg, f"part A: {eff.contrast.nunique()} contrasts, {len(ctrl)} permuted-PWM control scores")
    rows = []
    for c, d in eff.groupby("contrast"):
        d = d.dropna(subset=["t", "score", "mean_log2cpm", "promoter_length", "promoter_gc"]).copy()
        X = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": d.mean_log2cpm.values}))
        t = d.t.values
        lp, gc = np.log(d.promoter_length.values), d.promoter_gc.values
        r = {"contrast": c, "n_genes": len(d), "PPRE": slope(t, d.score, X), "log_promoter_length": slope(t, lp, X), "promoter_GC": slope(t, gc, X),
             "PPRE_adj_length_GC": slope(t, d.score, np.column_stack([X, z(lp), z(gc)]))}
        grp = (pd.qcut(lp, 6, labels=False, duplicates="drop").astype(str) + "_" + pd.qcut(gc, 6, labels=False, duplicates="drop").astype(str))
        sh = [slope(t, shuffle_within(d.score.values, grp, rng), X) for _ in range(200)]
        r.update(shuffled_mean=np.mean(sh), shuffled_sd=np.std(sh), PPRE_z_vs_shuffled=(r["PPRE"] - np.mean(sh)) / np.std(sh))
        tr = ndtri((pd.Series(t).rank().values - 0.5) / len(t))            # FIX 7: rank-normal transform of t (robust to heavy tails and extreme t of near-constant genes)
        r.update(PPRE_rankt=slope(tr, d.score, X), PPRE_rankt_adj_length_GC=slope(tr, d.score, np.column_stack([X, z(lp), z(gc)])))
        cs, csa, csr = [], [], []
        for a in ctrl.values():
            dd = d[d.gene.isin(a.index)]
            Xa = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": dd.mean_log2cpm.values}))
            cs.append(slope(dd.t.values, a.loc[dd.gene].values, Xa))
            csa.append(slope(dd.t.values, a.loc[dd.gene].values, np.column_stack([Xa, z(np.log(dd.promoter_length)), z(dd.promoter_gc)])))
            trd = ndtri((pd.Series(dd.t.values).rank().values - 0.5) / len(dd))
            csr.append(slope(trd, a.loc[dd.gene].values, np.column_stack([Xa, z(np.log(dd.promoter_length)), z(dd.promoter_gc)])))
        if cs:
            cs_a, csa_a = np.asarray(cs, float), np.asarray(csa, float)
            r.update(permPWM_mean=np.mean(cs), permPWM_sd=np.std(cs, ddof=1), permPWM_adj_length_GC_mean=np.mean(csa),
                     n_controls=len(cs),
                     # FIX 1: the rank p uses the deviation from the control mean. The controls are not centred on zero, so |slope| >= |PPRE| was wrong
                     rank_p_unadjusted=(1 + np.sum(np.abs(cs_a - cs_a.mean()) >= abs(r["PPRE"] - cs_a.mean()))) / (1 + len(cs)),
                     rank_p_adjusted=(1 + np.sum(np.abs(csa_a - csa_a.mean()) >= abs(r["PPRE_adj_length_GC"] - csa_a.mean()))) / (1 + len(csa)),
                     z_vs_controls_unadjusted=(r["PPRE"] - cs_a.mean()) / np.std(cs_a, ddof=1),
                     z_vs_controls_adjusted=(r["PPRE_adj_length_GC"] - csa_a.mean()) / np.std(csa_a, ddof=1),
                     z_vs_controls_rankt_adjusted=(r["PPRE_rankt_adj_length_GC"] - np.mean(csr)) / np.std(csr, ddof=1))
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(cfg.out / "tables" / "control_slopes_effects.csv", index=False)
    return res


def part_b(cfg, adata, root, rng):
    score = m02.load_score(cfg)
    X, obs, genes, symbols = m02.prepare(cfg, adata)
    found = m02.find_covariates(obs)
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs["disease"] = obs["disease"].astype(str)
    cov = m02.donor_covariates(obs, found, cfg)
    cov.index = cov.index.astype(str)
    cnt, meta = m02.aggregate(X, obs, ["donor_id", "disease"], cfg.min_cells)
    L = m02.log2cpm(cnt)
    det = ((cnt / cnt.sum(1, keepdims=True) * 1e6) >= 1).mean(0) >= cfg.min_detect
    m02.check_id_match(genes, score)
    keep = det & np.isin(genes, score.index.values)
    g_ids, sym = genes[keep], symbols[keep]
    Lk = L[:, keep]
    sc = score.loc[g_ids, "score"].values.astype(float)
    top = score.loc[g_ids, "top"].values
    if cfg.score_csv is not None:                         # FIX 4: top list among the expressed genes, as in 02 (was the first n_top of all scored genes)
        pos = pd.Series(np.arange(len(score)), index=score.index).reindex(g_ids)
        top = (pos.rank(method="first") <= cfg.n_top).values
    known = np.isin(sym, m02.KNOWN_TARGETS)
    expr = Lk.mean(0)
    covp = pd.read_csv(root / "PPRE_promoter_covariates.csv").set_index("ensembl")
    ok = np.isin(g_ids, covp.index.values)
    lp = np.log(covp.reindex(g_ids).promoter_length.values)
    gc = covp.reindex(g_ids).promoter_gc.values
    # PPRE score with length and GC removed (linear), standardised later by ScoreContext
    A = np.column_stack([np.ones(len(sc)), z(np.nan_to_num(lp, nan=np.nanmean(lp))), z(np.nan_to_num(gc, nan=np.nanmean(gc)))])
    sc_adj = sc - A @ np.linalg.lstsq(A, sc, rcond=None)[0]
    ctrl, _ = control_scores(root)
    ctrl_vec = {k: v.reindex(g_ids).fillna(v.mean()).values for k, v in ctrl.items()}
    C = np.hstack([np.log10(meta["n_cells"].values)[:, None], m02.design_from_covariates(cov[[c for c in cov.columns if c != "genotype"]], list(meta["donor_id"]))])
    ctx = m02.ScoreContext(sc, expr, top, known)
    ctx_adj = m02.ScoreContext(sc_adj, expr, top, known)
    ctx_ctrl = {k: m02.ScoreContext(v, expr, top, known) for k, v in ctrl_vec.items()}
    # FIX 6: controls adjusted for log promoter length and GC like sc_adj (before, only the PPRE score was adjusted)
    ctx_ctrl_adj = {k: m02.ScoreContext(v - A @ np.linalg.lstsq(A, v, rcond=None)[0], expr, top, known) for k, v in ctrl_vec.items()}
    rows = []
    for rec in RECS:
        j = np.where(symbols == rec)[0]
        j = [i for i in j if det[i]]
        if not j:
            m02.say(cfg, f"receptor {rec}: not detected in cardiomyocyte pseudobulk, skipped")
            continue
        zc, null_fn = m02.partial_spearman_null(Lk, L[:, j[0]], C)
        self_ix = np.where(sym == rec)[0]
        zc[self_ix] = 0.0
        def null_z(r_, f=null_fn, s=self_ix):
            v = f(r_)
            v[s] = 0.0
            return v
        main = m02.score_tests(ctx, zc, null_z, cfg.n_perm, rng)
        adj = m02.score_tests(ctx_adj, zc, null_z, cfg.n_perm, rng)
        cs = [c.stats(np.nan_to_num(zc))[0] for c in ctx_ctrl.values()]
        csa = [c.stats(np.nan_to_num(zc))[0] for c in ctx_ctrl_adj.values()]
        rows.append({"receptor": rec, "n_donors": len(meta), "in_scored_list": bool(len(self_ix)),
                     "slope_PPRE": main["slope_per_SD"], "p_PPRE": main["slope_perm_p"], "MDE_80": main["slope_MDE_80"],
                     "slope_PPRE_adj_length_GC": adj["slope_per_SD"], "p_adj": adj["slope_perm_p"],
                     "permPWM_mean": np.mean(cs) if cs else np.nan, "permPWM_sd": np.std(cs, ddof=1) if len(cs) > 1 else np.nan,
                     "permPWM_min": np.min(cs) if cs else np.nan, "permPWM_max": np.max(cs) if cs else np.nan,
                     "permPWM_adj_mean": np.mean(csa) if csa else np.nan, "permPWM_adj_sd": np.std(csa, ddof=1) if len(csa) > 1 else np.nan,
                     "z_adj_vs_controls": ((adj["slope_per_SD"] - np.mean(csa)) / np.std(csa, ddof=1)) if len(csa) > 1 else np.nan})
        m02.say(cfg, f"  receptor {rec}: PPRE {main['slope_per_SD']:.4f} (p {main['slope_perm_p']:.4f}), adjusted {adj['slope_per_SD']:.4f} (p {adj['slope_perm_p']:.4f}), "
                     f"permuted PWM {np.mean(cs) if cs else float('nan'):.4f}")
    res = pd.DataFrame(rows)
    res.to_csv(cfg.out / "tables" / "control_slopes_receptors.csv", index=False)
    return res


def write_numbers(cfg, a, b):
    L = ["# Control scores for the gene-level tests of the PPRE score (generated; do not edit by hand)", ""]
    if a is not None:
        st = a[a.contrast.str.startswith("state")]
        L += ["## Part A: slopes of the gene-level effects on the score and on control scores (per SD; expression adjusted)", "",
              "| contrast | PPRE | PPRE adj. length+GC | shuffled in length x GC classes (mean +- SD) | control scores (mean +- SD) | rank p vs controls, deviation from control mean (unadj. / adj.) | z vs controls (unadj. / adj.) | promoter GC | promoter length |", "|---|---|---|---|---|---|---|---|---|"]
        for _, r in a.iterrows():
            has = "permPWM_mean" in a and pd.notna(r.get("permPWM_mean"))
            pw = f"{r.permPWM_mean:.3f} +- {r.permPWM_sd:.3f}" if has else "n/a"
            rk = f"{r.rank_p_unadjusted:.3f} / {r.rank_p_adjusted:.3f}" if has else "n/a"
            zz = f"{r.z_vs_controls_unadjusted:.1f} / {r.z_vs_controls_adjusted:.1f}" if has else "n/a"
            L.append(f"| {r.contrast.replace(' | covariates', '')} | {r.PPRE:.3f} | {r.PPRE_adj_length_GC:.3f} | {r.shuffled_mean:.3f} +- {r.shuffled_sd:.3f} | {pw} | {rk} | {zz} | {r.promoter_GC:.3f} | {r.log_promoter_length:.3f} |")
        L += ["", f"Across the {len(st)} state contrasts, the PPRE slope correlates with the promoter-GC slope at r = {np.corrcoef(st.PPRE, st.promoter_GC)[0, 1]:.2f} and with the promoter-length slope at r = {np.corrcoef(st.PPRE, st.log_promoter_length)[0, 1]:.2f}."]
        if "permPWM_mean" in st and st.permPWM_mean.notna().all():
            L.append(f"The correlation with the mean slope of the permuted-PWM controls is r = {np.corrcoef(st.PPRE, st.permPWM_mean)[0, 1]:.2f}.")
        L.append("")
    if b is not None and len(b):
        L += ["## Part B: co-variation with the receptors across donors (slope of the partial-Spearman z on the score, per SD)", "",
              "| receptor | in scored list | PPRE (p) | PPRE adj. length+GC (p) | permuted-PWM controls (mean, min to max) | smallest detectable slope |", "|---|---|---|---|---|---|"]
        for _, r in b.iterrows():
            L.append(f"| {r.receptor} | {r.in_scored_list} | {r.slope_PPRE:.4f} ({r.p_PPRE:.4f}) | {r.slope_PPRE_adj_length_GC:.4f} ({r.p_adj:.4f}) | "
                     f"{r.permPWM_mean:.4f} ({r.permPWM_min:.4f} to {r.permPWM_max:.4f}) | {r.MDE_80:.4f} |")
        L.append("")
    (cfg.out / "numbers_controls.md").write_text("\n".join(L), encoding="utf8")


def make_test_files(tmp, cfg):
    """Synthetic atlas from script 02 plus matching control files (the effects table is produced by running script 02's own routine on a small scale)."""
    adata = m02.make_synthetic(tmp)
    sc = pd.read_csv(tmp / "score.bed", sep="\t")
    rng = np.random.default_rng(3)
    ids = sc.ensembl_genes.values
    pd.DataFrame({"ensembl": ids, "promoter_length": rng.integers(2000, 20000, len(ids)), "promoter_gc": rng.uniform(0.35, 0.7, len(ids))}).to_csv(tmp / "PPRE_promoter_covariates.csv", index=False)
    pd.DataFrame({"ENSEMBL": ids, "length_decile": rng.integers(1, 11, len(ids)), "gc_tertile": rng.integers(1, 4, len(ids))}).to_csv(tmp / "PPRE_gene_scores_sitecount.csv", index=False)
    pd.DataFrame({"ENSEMBL": ids, **{f"n_ctrl{i:02d}": rng.poisson(20, len(ids)) for i in range(1, 4)}}).to_csv(tmp / "permuted_PWM_gene_counts.csv", index=False)
    eff = pd.DataFrame({"gene": ids, "symbol": sc.symbol.values, "score": sc.score.values, "mean_log2cpm": rng.uniform(1, 8, len(ids)),
                        "t": rng.normal(0, 1, len(ids)) + 0.02 * sc.score.values / 10, "contrast": "state: vCM1.3 vs other CM states | covariates"})
    (tmp / "Results_gene_level" / "tables").mkdir(parents=True, exist_ok=True)
    eff.to_csv(tmp / "Results_gene_level" / "tables" / "gene_level_effects_covariate_models.csv", index=False)
    return adata


def main():
    global CONTROL_FILE
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default="Results/vcm_clustered.h5ad")
    ap.add_argument("--score-bed", default="v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed")
    ap.add_argument("--root", default=".", help="repository root with the input files")
    ap.add_argument("--effects", default="Results_gene_level/tables/gene_level_effects_covariate_models.csv")
    ap.add_argument("--out", default="Results_gene_level_controls")
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--control-csv", default=CONTROL_FILE, help="control gene counts: permuted_PWM_gene_counts.csv (default) or random_motif_gene_counts.csv")
    ap.add_argument("--score-csv", default=None, help="benchmarked score table PPRE_gene_scores_sitecount.csv (use the same as for script 02)")
    ap.add_argument("--no-atlas", action="store_true", help="only part A (no atlas needed)")
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    CONTROL_FILE = a.control_csv
    cfg = m02.Config()
    root = Path(a.root)
    if a.test:
        tmp = Path(tempfile.mkdtemp())
        root, cfg.score_bed, cfg.out, cfg.effects_csv = tmp, tmp / "score.bed", Path(a.out if a.out != "Results_gene_level_controls" else tmp / "out"), tmp / "Results_gene_level" / "tables" / "gene_level_effects_covariate_models.csv"
        cfg.n_perm, cfg.min_cells, cfg.n_top = 200, 20, 400
        adata = make_test_files(tmp, cfg)
    else:
        cfg.score_bed, cfg.out, cfg.effects_csv, cfg.n_perm = Path(a.score_bed), Path(a.out), Path(a.effects), a.n_perm
        if a.score_csv:
            cfg.score_csv = Path(a.score_csv)
        adata = None
    (cfg.out / "tables").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261123)
    resA = resB = None

    def guarded(name, fn, *args):
        t0 = time.time()
        try:
            out = fn(*args)
            m02.say(cfg, f"OK    {name} ({time.time() - t0:.0f}s)")
            return out
        except Exception:
            m02.say(cfg, f"FAIL  {name}: {traceback.format_exc().splitlines()[-1]}")
            print(traceback.format_exc())
            return None
    resA = guarded("part A: control scores on saved effects", part_a, cfg, root, rng)
    if not a.no_atlas:
        if adata is None:
            import scanpy as sc
            adata = sc.read_h5ad(a.h5ad)
        resB = guarded("part B: receptor co-variation with control scores", part_b, cfg, adata, root, rng)
    write_numbers(cfg, resA, resB)
    (cfg.out / "run_log.txt").write_text("\n".join(cfg.log), encoding="utf8")
    print("output in", cfg.out)


if __name__ == "__main__":
    main()
