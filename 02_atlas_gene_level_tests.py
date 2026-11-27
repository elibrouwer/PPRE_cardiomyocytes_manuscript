"""02_atlas_gene_level_tests.py -- gene-level tests of the PPRE score on the DCM/ACM snRNA-seq atlas (run on MyDRE).

    python 02_atlas_gene_level_tests.py --h5ad Results/vcm_clustered.h5ad --score-bed v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed --out Results_gene_level
    python 02_atlas_gene_level_tests.py --test          # synthetic data, no atlas needed

Question   The module score of the top 2,000 genes cannot show that the PPRE score predicts regulation: the random-gene-set control shows that cluster 5
           scores higher for almost any expression-matched gene set. Here the score is tested at the level of single genes.
Method     Donor-level pseudobulk of ventricular cardiomyocytes (raw counts summed per donor and group, CPM, log2(CPM + 1); profiles with >= 100 nuclei).
           For every expressed gene an effect (t value) is estimated per contrast; the effect is then regressed on the standardised PPRE score with a
           4-df spline of mean expression as covariate; p value by shuffling the score within expression deciles (10,000 permutations).
Primary    vCM1.3 against the other cardiomyocyte states (fixed before looking at the data). Everything else is secondary.
Controls   (a) known PPAR target genes, (b) a spike-in (+2, +5, +10% on the top-2,000 genes) to show the smallest effect the pipeline detects,
           (c) the same models with and without donor covariates (sex, age, region, cohort, genotype).
Output     tables/*.csv, figures/*.pdf, numbers_gene_level_atlas.md, run_log.txt in --out.
"""
import argparse
import re
import time
import traceback
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from patsy import dmatrix
from scipy import sparse
from scipy.stats import rankdata, t as t_dist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KNOWN_TARGETS = ("FABP3", "SLC25A20", "PLIN2", "HMGCS2", "ACADVL", "CPT1A", "CPT1B", "PDK4", "ANGPTL4", "HADHA", "HADHB")
RECEPTORS = ("PPARA", "PPARD", "RXRA", "RXRB", "RXRG")
COVARIATE_CANDIDATES = {                      # name -> candidate obs columns (case-insensitive, first hit is used)
    "sex": ["sex"],
    "age": ["age", "development_stage", "age_years"],
    "region": ["region", "tissue", "anatomical_region", "sampling_region", "tissue_region"],
    "cohort": ["cohort", "study", "batch", "dataset", "sequencing_site"],
    "genotype": ["Primary.Genetic.Diagnosis"],
}


@dataclass
class Config:
    h5ad: Path = Path("Results/vcm_clustered.h5ad")      # the clustered cardiomyocytes the runner reuses; raw counts in .raw
    score_bed: Path = Path("v3_gene_lists/PPRE_sitecount_ranked_notebook05.bed")
    score_csv: Path = None                                # alternative: the benchmarked score table PPRE_gene_scores_sitecount.csv (ENSEMBL, n_sites, PPRE_score_percentile)
    promoter_cov: Path = Path("PPRE_promoter_covariates.csv")   # ensembl, promoter_length, promoter_gc
    adjust: bool = True                                   # PRIMARY analysis adjusts the score for log promoter length and GC (besides expression)
    out: Path = Path("Results_gene_level")
    n_perm: int = 10000
    min_cells: int = 100                                  # nuclei per donor and group
    min_detect: float = 0.20                              # gene kept if CPM >= 1 in this share of the profiles
    n_top: int = 2000
    spike_effects: tuple = (0.02, 0.05, 0.10)
    spike_repeats: int = 50
    spike_perm: int = 1000
    calibration_runs: int = 30                            # shuffled-label runs to check that p < 0.05 occurs in about 5%
    calibration_perm: int = 300
    primary_state: str = "vCM1.3"
    seed: int = 20261117
    log: list = field(default_factory=list)


# ------------------------------------------------------------------ helpers
def say(cfg, msg):
    print(msg, flush=True)
    cfg.log.append(msg)


def step(cfg, name, fn, *args, **kw):
    t0 = time.time()
    try:
        out = fn(*args, **kw)
        say(cfg, f"OK    {name} ({time.time() - t0:.0f}s)")
        return out
    except Exception:
        say(cfg, f"FAIL  {name}: {traceback.format_exc().splitlines()[-1]}")
        print(traceback.format_exc())
        return None


def check_id_match(genes, score, min_frac=0.5):
    """FIX 5: stop if the atlas gene IDs do not match the score IDs (symbols or .version suffixes would give a tiny, silent overlap)."""
    frac = float(np.isin(score.index.values, genes).mean())
    if frac < min_frac:
        raise SystemExit(f"Only {frac:.0%} of the {len(score)} scored genes were found among the atlas gene IDs (e.g. atlas {list(genes[:3])}, score {list(score.index[:3])}). Check for gene symbols or Ensembl version suffixes.")
    return frac


def load_score(cfg):
    if cfg.score_csv is not None:                         # benchmarked score: percentile within length decile x GC tertile, ties broken by number of sites
        tab = pd.read_csv(cfg.score_csv).rename(columns={"ENSEMBL": "ensembl_genes", "SYMBOL": "symbol", "PPRE_score_percentile": "score"})
        tab = tab.sort_values(["score", "n_sites"], ascending=False).drop_duplicates("ensembl_genes").reset_index(drop=True)
        tab["top"] = np.arange(len(tab)) < cfg.n_top      # recomputed inside the expressed genes in run()
        return tab.set_index("ensembl_genes")
    bed = pd.read_csv(cfg.score_bed, sep="\t").drop_duplicates("ensembl_genes", keep="first").reset_index(drop=True)
    bed["top"] = np.arange(len(bed)) < cfg.n_top        # file order = rank, ties keep the file order
    return bed.set_index("ensembl_genes")


def find_covariates(obs, genotype_col="Primary.Genetic.Diagnosis"):
    """Return {name: column} for the donor covariates that exist in obs; say what was found."""
    lower = {c.lower(): c for c in obs.columns}
    found = {}
    for name, cands in COVARIATE_CANDIDATES.items():
        for c in cands:
            if c.lower() in lower:
                found[name] = lower[c.lower()]
                break
    return found


def donor_covariates(obs, found, cfg):
    """One row per donor: mode of each covariate; age parsed to years; constant or missing covariates are dropped (and logged)."""
    rows = {}
    for name, col in found.items():
        s = obs.groupby("donor_id", observed=True)[col].agg(lambda x: x.astype(str).mode().iat[0])
        if name == "age":
            num = s.str.extract(r"(\d+(?:\.\d+)?)")[0].astype(float)
            if num.notna().mean() > 0.9:
                s = num.fillna(num.median())
        if s.nunique() < 2:
            say(cfg, f"covariate {name} ({col}): constant, skipped")
            continue
        rows[name] = s
        say(cfg, f"covariate {name}: column '{col}', {s.nunique()} values")
    return pd.DataFrame(rows)


def design_from_covariates(cov, donors):
    """Centred numeric / dummy-coded matrix of covariates for the donors (no intercept)."""
    if cov is None or cov.shape[1] == 0:
        return np.zeros((len(donors), 0))
    c = cov.reindex(donors)
    parts = []
    for name in c.columns:
        if pd.api.types.is_numeric_dtype(c[name]):
            v = c[name].astype(float).values
            parts.append(((v - v.mean()) / (v.std() + 1e-9))[:, None])
        else:
            d = pd.get_dummies(c[name], drop_first=True).astype(float)
            parts.append((d.values - d.values.mean(0)))
    X = np.hstack(parts)
    keep = X.std(0) > 1e-9
    return X[:, keep]


# ------------------------------------------------------------------ pseudobulk
def aggregate(X, obs, keys, min_cells):
    """Sum raw counts per combination of keys. Returns (profiles x genes counts, meta with n_cells)."""
    codes = obs[keys].astype(str).agg("|".join, axis=1) if len(keys) > 1 else obs[keys[0]].astype(str)
    cats, inv = np.unique(codes.values, return_inverse=True)
    G = sparse.csr_matrix((np.ones(len(inv), dtype=np.float32), (inv, np.arange(len(inv)))), shape=(len(cats), len(inv)))
    counts = np.asarray((G @ X).todense() if sparse.issparse(X) else G @ X, dtype=np.float64)
    meta = pd.DataFrame({"key": cats, "n_cells": np.asarray(G.sum(1)).ravel()})
    for i, k in enumerate(keys):
        meta[k] = [c.split("|")[i] for c in cats]
    ok = (meta["n_cells"] >= min_cells).values
    return counts[ok], meta[ok].reset_index(drop=True)


def log2cpm(counts):
    return np.log2(counts / counts.sum(1, keepdims=True) * 1e6 + 1)


# ------------------------------------------------------------------ models (vectorised over genes)
def ols_t(Y, X, col):
    """OLS of every column of Y on X. Returns (effect, se, t) for coefficient `col`."""
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ Y)
    resid = Y - X @ beta
    s2 = (resid ** 2).sum(0) / max(n - np.linalg.matrix_rank(X), 1)
    se = np.sqrt(XtX_inv[col, col] * s2)
    return beta[col], se, beta[col] / (se + 1e-12)


def project_out(D, C):
    """Remove the linear effect of the covariates C from D (reduced model; used for the permutation, Freedman-Lane style)."""
    return D if C.shape[1] == 0 else D - C @ np.linalg.lstsq(C, D, rcond=None)[0]


def paired_contrast(L, meta, a, b, cov_fn, use_cov):
    """Donor-paired difference (group a - group b) in log2 CPM, adjusted for donor covariates.
    Returns (effect table, null function, n donors). The null function flips the sign of each donor's difference."""
    ia, ib, donors = [], [], []
    for d in sorted(set(meta.loc[meta.grp == a, "donor_id"]) & set(meta.loc[meta.grp == b, "donor_id"])):
        ia.append(np.where((meta["donor_id"] == d) & (meta["grp"] == a))[0][0])
        ib.append(np.where((meta["donor_id"] == d) & (meta["grp"] == b))[0][0])
        donors.append(d)
    if len(donors) < 5:
        return None
    D = L[ia] - L[ib]
    C = cov_fn(donors) if use_cov else np.zeros((len(donors), 0))
    if C.shape[1] >= len(donors) - 3:
        C = np.zeros((len(donors), 0))                       # too many covariates for this few donors
    X = np.hstack([np.ones((len(donors), 1)), C])
    eff, se, t = ols_t(D, X, 0)
    Dt = project_out(D, C)
    null = lambda rng: ols_t(Dt * rng.choice([-1.0, 1.0], len(donors))[:, None], X, 0)[2]
    return pd.DataFrame({"effect": eff, "se": se, "t": t}), null, len(donors)


def disease_contrast(L, meta, level, ref, cov_fn, use_cov):
    """Disease level vs reference on all-cardiomyocyte donor profiles; log nuclei and covariates as adjustment.
    The genotype covariate is left out because it is almost identical to disease. The null function permutes the disease labels."""
    sel = np.where(meta["disease"].isin([level, ref]).values)[0]
    if (meta["disease"].values[sel] == level).sum() < 3:
        return None
    g = (meta["disease"].values[sel] == level).astype(float)
    donors = list(meta["donor_id"].values[sel])
    C = cov_fn(donors, drop=("genotype",)) if use_cov else np.zeros((len(sel), 0))
    ldepth = np.log10(meta["n_cells"].values[sel])[:, None]
    ldepth = ldepth - ldepth.mean()
    Y = L[sel]
    if C.shape[1] + 3 >= len(sel) - 5:
        C = np.zeros((len(sel), 0))
    mk = lambda gg: np.hstack([np.ones((len(sel), 1)), gg[:, None], ldepth, C])
    eff, se, t = ols_t(Y, mk(g), 1)
    null = lambda rng: ols_t(Y, mk(rng.permutation(g)), 1)[2]
    return pd.DataFrame({"effect": eff, "se": se, "t": t}), null, len(sel)


def partial_spearman_null(L, r, C):
    """Partial Spearman correlation (Fisher z) of every gene with vector r controlling for C; returns (z, null function that permutes r)."""
    R = np.apply_along_axis(rankdata, 0, L)
    X = np.hstack([np.ones((len(r), 1)), C])
    res = lambda M: M - X @ np.linalg.lstsq(X, M, rcond=None)[0]
    A = res(R)
    A_norm = np.sqrt((A ** 2).sum(0))
    def corr(v):
        b = res(rankdata(v)[:, None])[:, 0]
        return np.arctanh(np.clip((A * b[:, None]).sum(0) / (A_norm * np.sqrt((b ** 2).sum()) + 1e-12), -0.999, 0.999))
    return corr(r), (lambda rng: corr(rng.permutation(r)))


# ------------------------------------------------------------------ the score tests
def deciles(x):
    r = rankdata(x, method="ordinal")
    return np.minimum(((r - 1) * 10 // len(x)).astype(int), 9)


def spline_basis(expr):
    return np.asarray(dmatrix("cr(x, df=4) - 1", {"x": expr}))


class ScoreContext:
    """Fixed objects shared by all contrasts: the standardised score with expression removed, and the gene sets."""
    def __init__(self, score, expr, top, known, extra=None):
        cols = [np.ones((len(score), 1)), spline_basis(expr)] + ([extra] if extra is not None else [])
        self.Q, _ = np.linalg.qr(np.hstack(cols))
        sc = (score - score.mean()) / score.std()
        self.r0 = sc - self.Q @ (self.Q.T @ sc)
        self.r0r0 = self.r0 @ self.r0
        self.top, self.known = top, known

    def stats(self, y):
        """slope of y on the score (per SD, expression adjusted); mean expression-adjusted y in the top list and in the known targets."""
        adj = y - self.Q @ (self.Q.T @ y)
        return np.array([self.r0 @ y / self.r0r0, adj[self.top].mean(), adj[self.known].mean() if self.known.sum() else np.nan])


def score_tests(ctx, t_obs, null_fn, n_perm, rng):
    """Slope and set statistics with a donor-level permutation null (this keeps the correlation between genes)."""
    obs = ctx.stats(np.nan_to_num(t_obs))
    null = np.array([ctx.stats(np.nan_to_num(null_fn(rng))) for _ in range(n_perm)])
    p = (1 + (np.abs(null) >= np.abs(obs)).sum(0)) / (1 + n_perm)
    sd = null.std(0)
    return {"slope_per_SD": obs[0], "slope_null_sd": sd[0], "slope_perm_p": p[0], "slope_MDE_80": 2.8 * sd[0],
            "top_mean_t_adj": obs[1], "top_perm_p": p[1], "known_mean_t_adj": obs[2], "known_perm_p": p[2]}


# ------------------------------------------------------------------ analysis
def prepare(cfg, adata):
    """Counts, obs, gene ids and symbols from the clustered cardiomyocyte object (raw counts in .raw)."""
    raw = adata.raw.to_adata() if adata.raw is not None else adata
    X = raw.X
    vals = X.data if sparse.issparse(X) else np.asarray(X).ravel()
    if np.mean(np.abs(vals[:1_000_000] - np.round(vals[:1_000_000])) > 1e-8) > 0:
        warnings.warn("raw.X does not look like integer counts")
    obs = adata.obs.copy()
    for c in ("donor_id", "disease", "cell_states", "leiden_final"):
        if c not in obs:
            raise KeyError(f"obs column {c} missing (found: {list(obs.columns)[:25]})")
    symbols = raw.var["feature_name"].astype(str).values if "feature_name" in raw.var else raw.var_names.values
    return X, obs, np.asarray(raw.var_names), symbols


def run(cfg, adata):
    (cfg.out / "tables").mkdir(parents=True, exist_ok=True)
    (cfg.out / "figures").mkdir(exist_ok=True)
    rng = np.random.default_rng(cfg.seed)
    score = load_score(cfg)
    X, obs, genes, symbols = prepare(cfg, adata)
    found = find_covariates(obs)
    say(cfg, f"covariate columns found: {found}")
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs["disease"] = obs["disease"].astype(str)
    cov = donor_covariates(obs, found, cfg)
    cov.index = cov.index.astype(str)

    def cov_fn(donors, drop=()):
        return design_from_covariates(cov[[c for c in cov.columns if c not in drop]], donors)

    obs["state"] = obs["cell_states"].astype(str)
    obs["cluster"] = obs["leiden_final"].astype(str)
    cnt_all, meta_all = aggregate(X, obs, ["donor_id", "disease"], cfg.min_cells)
    L_all = log2cpm(cnt_all)
    det = ((cnt_all / cnt_all.sum(1, keepdims=True) * 1e6) >= 1).mean(0) >= cfg.min_detect
    say(cfg, f"scored genes found among atlas gene IDs: {check_id_match(genes, score):.0%}")
    keep = det & np.isin(genes, score.index.values)
    say(cfg, f"expressed genes with a score: {keep.sum()} of {len(genes)}; donors (all cardiomyocytes): {len(meta_all)}")
    g_ids, sym = genes[keep], symbols[keep]
    sc_vec = score.loc[g_ids, "score"].values.astype(float)
    top = score.loc[g_ids, "top"].values
    Lk = L_all[:, keep]
    expr_mean = Lk.mean(0)
    known = np.isin(sym, KNOWN_TARGETS)
    say(cfg, f"known target genes present: {sorted(set(sym[known]))}")
    if cfg.score_csv is not None:                         # top list = the n_top highest scores among the expressed genes
        pos = pd.Series(np.arange(len(score)), index=score.index).reindex(g_ids)
        top = (pos.rank(method="first") <= cfg.n_top).values
    extra = None
    if cfg.adjust:
        pc = pd.read_csv(cfg.promoter_cov).drop_duplicates("ensembl").set_index("ensembl").reindex(g_ids)
        zz = lambda v: (v - np.nanmean(v)) / np.nanstd(v)
        extra = np.column_stack([np.nan_to_num(zz(np.log(pc["promoter_length"].values.astype(float)))), np.nan_to_num(zz(pc["promoter_gc"].values.astype(float)))])
        say(cfg, f"score adjusted for log promoter length and GC ({int(pc['promoter_length'].notna().sum())} of {len(g_ids)} genes have both)")
    ctx = ScoreContext(sc_vec, expr_mean, top, known, extra)
    ctx_unadj = ScoreContext(sc_vec, expr_mean, top, known)

    # ---- the contrasts: name -> (effect table, null function, n donors)
    contrasts = {}
    for use_cov in (True, False):
        tag = "covariates" if use_cov else "no covariates"
        for lvl in sorted(set(meta_all["disease"]) - {"normal"}):
            r = disease_contrast(Lk, meta_all, lvl, "normal", cov_fn, use_cov)
            if r is not None:
                contrasts[f"disease: {lvl} vs normal | {tag}"] = r
    s_primary = None
    for v in sorted(obs["state"].unique()):
        s2 = obs.assign(g=np.where(obs["state"] == v, v, "rest"))
        cnt2, meta2 = aggregate(X, s2, ["donor_id", "g"], cfg.min_cells)
        L2, meta2 = log2cpm(cnt2)[:, keep], meta2.rename(columns={"g": "grp"})
        if v == cfg.primary_state:
            s_primary = (L2, meta2)
        for use_cov in (True, False):
            r = paired_contrast(L2, meta2, v, "rest", cov_fn, use_cov)
            if r is None:
                say(cfg, f"skip state {v}: fewer than 5 donors with both groups")
                break
            contrasts[f"state: {v} vs other CM states | {'covariates' if use_cov else 'no covariates'}"] = r
    cnt3, meta3 = aggregate(X, obs, ["donor_id", "cluster"], cfg.min_cells)
    L3, meta3 = log2cpm(cnt3)[:, keep], meta3.rename(columns={"cluster": "grp"})
    for use_cov in (True, False):
        r = paired_contrast(L3, meta3, "5", "0", cov_fn, use_cov)
        if r is not None:
            contrasts[f"cluster: 5 vs 0 | {'covariates' if use_cov else 'no covariates'}"] = r

    # ---- (1)(2) slope, top list and known targets, each against a donor-level permutation null
    rows, effects = [], {}
    for name, (df, null_fn, n_d) in contrasts.items():
        res = score_tests(ctx, df["t"].values, null_fn, cfg.n_perm, rng)
        rows.append({"contrast": name, "n_donors": n_d, "n_genes": len(df), **res, "slope_unadjusted": ctx_unadj.stats(np.nan_to_num(df["t"].values))[0],
                     "primary": name == f"state: {cfg.primary_state} vs other CM states | covariates"})
        effects[name] = df.assign(gene=g_ids, symbol=sym, score=sc_vec, mean_log2cpm=expr_mean)
        say(cfg, f"  {name}: slope {res['slope_per_SD']:.3f} (p {res['slope_perm_p']:.4f}); top list p {res['top_perm_p']:.4f}")
    res_tab = pd.DataFrame(rows)
    ok = (res_tab["contrast"].str.endswith("| covariates") & ~res_tab["contrast"].str.contains("no covariates")).values
    pv = res_tab.loc[ok, "slope_perm_p"].values.astype(float); m = len(pv); o = np.argsort(pv)
    bh = np.empty(m); bh[o] = np.minimum.accumulate((pv[o] * m / (np.arange(m) + 1))[::-1])[::-1]
    hm = np.empty(m); hm[o] = np.maximum.accumulate((m - np.arange(m)) * pv[o])
    res_tab["p_BH_covariate_models"] = np.nan
    res_tab["p_Holm_covariate_models"] = np.nan
    res_tab.loc[ok, "p_BH_covariate_models"] = np.minimum(1, bh)
    res_tab.loc[ok, "p_Holm_covariate_models"] = np.minimum(1, hm)
    res_tab.to_csv(cfg.out / "tables" / "slope_tests_all_contrasts.csv", index=False)
    pd.concat([d.assign(contrast=n) for n, d in effects.items() if n.endswith("| covariates")]).to_csv(
        cfg.out / "tables" / "gene_level_effects_covariate_models.csv", index=False)

    # ---- calibration: with shuffled disease labels p < 0.05 must occur in about 5% of runs
    cal = []
    lv = sorted(set(meta_all["disease"]) - {"normal"})
    for _ in range(cfg.calibration_runs):
        shuf = meta_all.copy()
        shuf["disease"] = rng.permutation(shuf["disease"].values)
        r = disease_contrast(Lk, shuf, lv[0], "normal", cov_fn, False)
        if r is not None:
            cal.append(score_tests(ctx, r[0]["t"].values, r[1], cfg.calibration_perm, rng)["slope_perm_p"])
    say(cfg, f"calibration (shuffled disease labels): p < 0.05 in {np.mean(np.array(cal) < 0.05):.0%} of {len(cal)} runs (expected about 5%)")
    pd.DataFrame({"p": cal}).to_csv(cfg.out / "tables" / "calibration_shuffled_labels.csv", index=False)

    # ---- (3) receptor co-variation across donors
    C_full = np.hstack([np.log10(meta_all["n_cells"].values)[:, None], cov_fn(list(meta_all["donor_id"]), drop=("genotype",))])
    rec_rows = []
    for rec in RECEPTORS:
        j = np.where(sym == rec)[0]
        if len(j) == 0:
            say(cfg, f"receptor {rec} not among the expressed genes, skipped")
            continue
        z, null_fn = partial_spearman_null(Lk, Lk[:, j[0]], C_full)
        z[j[0]] = 0.0                                      # the receptor itself is left out
        def null_z(rg, f=null_fn, jj=j[0]):
            v = f(rg)
            v[jj] = 0.0
            return v
        res = score_tests(ctx, z, null_z, cfg.n_perm, rng)
        rec_rows.append({"receptor": rec, "n_donors": len(meta_all), **res})
        say(cfg, f"  receptor {rec}: slope {res['slope_per_SD']:.4f} (p {res['slope_perm_p']:.4f})")
    pd.DataFrame(rec_rows).to_csv(cfg.out / "tables" / "receptor_covariation.csv", index=False)

    # ---- (4) spike-in on the centred primary contrast (a null with the real noise): bootstrap over donors, sign-flip null
    spike_rows = []
    if s_primary is not None:
        L2, meta2 = s_primary
        donors = sorted(set(meta2.loc[meta2.grp == cfg.primary_state, "donor_id"]) & set(meta2.loc[meta2.grp == "rest", "donor_id"]))
        Da = np.array([L2[np.where((meta2.donor_id == d) & (meta2.grp == cfg.primary_state))[0][0]] -
                       L2[np.where((meta2.donor_id == d) & (meta2.grp == "rest"))[0][0]] for d in donors])
        Da = Da - Da.mean(0)                                 # centre every gene: removes any real effect, keeps noise and gene-gene correlation
        tt = lambda D: D.mean(0) / (D.std(0, ddof=1) / np.sqrt(len(D)) + 1e-12)
        for eff in (0.0,) + tuple(cfg.spike_effects):
            hits = 0
            for _ in range(cfg.spike_repeats):
                D = Da[rng.integers(0, len(donors), len(donors))].copy()
                D[:, top] += np.log2(1 + eff)                # multiplicative spike on the top list
                null_fn = lambda rg, D=D: tt(D * rg.choice([-1.0, 1.0], len(D))[:, None])
                hits += score_tests(ctx, tt(D), null_fn, cfg.spike_perm, rng)["slope_perm_p"] < 0.05
            spike_rows.append({"spike_effect": eff, "detection_rate": hits / cfg.spike_repeats, "repeats": cfg.spike_repeats})
            say(cfg, f"  spike-in {eff:.0%}: detected in {hits}/{cfg.spike_repeats}")
    pd.DataFrame(spike_rows).to_csv(cfg.out / "tables" / "spike_in_detection.csv", index=False)

    figures(cfg, res_tab, effects, pd.DataFrame(spike_rows), cfg.n_top)
    write_numbers(cfg, res_tab, pd.DataFrame(rec_rows), pd.DataFrame(spike_rows), found, cal)


def figures(cfg, res, effects, spike, n_top):
    cov = res[res["contrast"].str.endswith("| covariates")].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7, 0.35 * len(cov) + 1.5))
    ax.errorbar(cov["slope_per_SD"], range(len(cov)), xerr=1.96 * cov["slope_null_sd"], fmt="o", color="black")
    ax.axvline(0, color="grey", lw=0.8)
    ax.set_yticks(range(len(cov)))
    ax.set_yticklabels(cov["contrast"].str.replace(" | covariates", "", regex=False), fontsize=7)
    ax.set_xlabel("Slope of the gene-level t value on the PPRE score (per SD, 95% CI)")
    fig.tight_layout(); fig.savefig(cfg.out / "figures" / "G1_score_slope_forest.pdf"); plt.close(fig)

    name = f"state: {cfg.primary_state} vs other CM states | covariates"
    if name in effects:
        d = effects[name].copy()
        d["decile"] = pd.qcut(d["score"].rank(method="first"), 10, labels=False)
        m = d.groupby("decile")["t"].agg(["mean", "sem"])
        fig, ax = plt.subplots(figsize=(4.5, 3.5))
        ax.errorbar(m.index, m["mean"], yerr=1.96 * m["sem"], fmt="o", color="black")
        ax.axhline(0, color="grey", lw=0.8)
        ax.set_xlabel("PPRE score decile (0 = lowest)"); ax.set_ylabel(f"Mean t, {cfg.primary_state} vs other states")
        fig.tight_layout(); fig.savefig(cfg.out / "figures" / "G2_effect_by_score_decile.pdf"); plt.close(fig)
    if len(spike):
        fig, ax = plt.subplots(figsize=(4, 3.2))
        ax.plot(spike["spike_effect"] * 100, spike["detection_rate"], "o-", color="black")
        ax.set_xlabel("Spike-in effect on the top list (%)"); ax.set_ylabel("Detection rate (p < 0.05)"); ax.set_ylim(0, 1.02)
        fig.tight_layout(); fig.savefig(cfg.out / "figures" / "G3_spike_in_detection.pdf"); plt.close(fig)


def write_numbers(cfg, res, rec, spike, found, cal):
    L = ["# Gene-level tests of the PPRE score on the atlas (generated; do not edit by hand)", "",
         f"Primary contrast, fixed in advance: {cfg.primary_state} vs the other cardiomyocyte states (donor-paired, with covariates). Everything else is secondary.",
         f"Covariate columns used: {found}. Donor-level permutations: {cfg.n_perm} (sign flips for paired contrasts, label shuffles for disease and receptors). Top list: first {cfg.n_top} genes of the score file.",
         f"Calibration with shuffled disease labels: p < 0.05 in {np.mean(np.array(cal) < 0.05):.0%} of {len(cal)} runs (expected about 5%).", "",
         "## Slope of the gene-level t on the PPRE score (per SD of the score; adjusted for expression" + (" and for promoter length and GC" if cfg.adjust else "") + "; BH and Holm over the covariate models)", ""]
    for _, r in res.iterrows():
        mult = f", BH {r['p_BH_covariate_models']:.4f}, Holm {r['p_Holm_covariate_models']:.4f}" if pd.notna(r["p_BH_covariate_models"]) else ""
        L.append(f"- {r['contrast']}{' [PRIMARY]' if r['primary'] else ''}: slope {r['slope_per_SD']:.3f} (without the length/GC adjustment {r['slope_unadjusted']:.3f}), p = {r['slope_perm_p']:.4f}{mult}; "
                 f"smallest detectable slope (80% power) {r['slope_MDE_80']:.3f}; top list mean adjusted t {r['top_mean_t_adj']:.3f}, p = {r['top_perm_p']:.4f}; "
                 f"known targets mean adjusted t {r['known_mean_t_adj']:.2f}, p = {r['known_perm_p']:.4f}")
    L += ["", "## Co-variation with the receptors across donors (partial Spearman, Fisher z, slope on the score)", ""]
    for _, r in rec.iterrows():
        L.append(f"- {r['receptor']}: slope {r['slope_per_SD']:.4f}, p = {r['slope_perm_p']:.4f}; top list mean adjusted z {r['top_mean_t_adj']:.4f}, p = {r['top_perm_p']:.4f}")
    L += ["", "## Spike-in (detection rate of the slope test, p < 0.05; the 0% row is the false-positive rate)", ""]
    L += [f"- +{r['spike_effect']:.0%} on the top list: {r['detection_rate']:.0%} of {int(r['repeats'])} bootstrap repeats" for _, r in spike.iterrows()]
    (cfg.out / "numbers_gene_level_atlas.md").write_text("\n".join(L), encoding="utf8")
    (cfg.out / "run_log.txt").write_text("\n".join(cfg.log), encoding="utf8")


# ------------------------------------------------------------------ synthetic test
def make_synthetic(tmp):
    """30 donors, 2,000 genes, 4 states, planted effect in vCM1.3 that grows with the score; no disease effect."""
    import anndata as ad
    rng = np.random.default_rng(1)
    n_g, donors = 2000, [f"D{i}" for i in range(30)]
    ids = [f"ENSG{i:08d}" for i in range(n_g)]
    score = np.sort(rng.uniform(0, 100, n_g))[::-1]
    pd.DataFrame({"ensembl_genes": ids, "symbol": [f"G{i}" for i in range(n_g)], "score": score}).to_csv(tmp / "score.bed", sep="\t", index=False)
    base = rng.gamma(2.0, 0.5, n_g) + 0.05
    names = {0: "FABP3", 1: "PDK4", 2: "CPT1A", 3: "ACADVL", 4: "HMGCS2", 5: "PPARA"}
    syms = [names.get(i, f"G{i}") for i in range(n_g)]
    states = ["vCM1.0", "vCM1.1", "vCM1.2", "vCM1.3"]
    rows, mats = [], []
    for d_i, d in enumerate(donors):
        disease = "normal" if d_i < 10 else ("dilated cardiomyopathy" if d_i < 25 else "arrhythmogenic right ventricular cardiomyopathy")
        sex, age, region = rng.choice(["male", "female"]), f"{rng.integers(30, 80)}-year-old human stage", rng.choice(["LV", "RV"])
        for s in states:
            n = 40
            mu = base.copy()
            if s == "vCM1.3":
                mu = mu * (1 + 0.5 * (score / 100) ** 2)          # planted: higher score, bigger effect
            lam = np.outer(np.ones(n), mu * rng.gamma(20, 1 / 20))
            counts = rng.poisson(lam * 5).astype(np.float32)
            mats.append(sparse.csr_matrix(counts))
            rows += [{"donor_id": d, "disease": disease, "cell_states": s, "leiden_final": str(states.index(s)), "sex": sex,
                      "development_stage": age, "tissue": region, "Primary.Genetic.Diagnosis": "control" if disease == "normal" else "TTN"}] * n
    X = sparse.vstack(mats).tocsr()
    obs = pd.DataFrame(rows); obs.index = [f"c{i}" for i in range(len(obs))]
    adata = ad.AnnData(X=X.copy(), obs=obs, var=pd.DataFrame({"feature_name": syms}, index=ids))
    adata.raw = ad.AnnData(X=X.copy(), obs=obs, var=pd.DataFrame({"feature_name": syms}, index=ids))
    return adata


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default=None)
    ap.add_argument("--score-bed", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--n-perm", type=int, default=None)
    ap.add_argument("--score-csv", default=None, help="use the benchmarked score table (PPRE_gene_scores_sitecount.csv) instead of the bed file")
    ap.add_argument("--promoter-cov", default=None)
    ap.add_argument("--no-adjust", action="store_true", help="do not adjust the score for promoter length and GC (previous behaviour)")
    ap.add_argument("--test", action="store_true", help="run on synthetic data (no atlas needed)")
    a = ap.parse_args()
    cfg = Config()
    if a.test:
        import tempfile
        tmp = Path(tempfile.mkdtemp())
        cfg.score_bed, cfg.out = tmp / "score.bed", Path(a.out or tmp / "out")
        cfg.n_perm, cfg.min_cells, cfg.n_top, cfg.spike_repeats, cfg.spike_perm = a.n_perm or 300, 20, 400, 20, 150
        cfg.calibration_runs, cfg.calibration_perm = 30, 150
        adata = make_synthetic(tmp)
        _s = pd.read_csv(tmp / "score.bed", sep=chr(9)); _r = np.random.default_rng(5)
        pd.DataFrame({"ensembl": _s.ensembl_genes, "promoter_length": _r.integers(2000, 20000, len(_s)), "promoter_gc": _r.uniform(0.35, 0.7, len(_s))}).to_csv(tmp / "cov.csv", index=False)
        cfg.promoter_cov = tmp / "cov.csv"
    else:
        if a.score_bed: cfg.score_bed = Path(a.score_bed)
        if a.out: cfg.out = Path(a.out)
        if a.n_perm: cfg.n_perm = a.n_perm
        if a.score_csv: cfg.score_csv = Path(a.score_csv)
        if a.promoter_cov: cfg.promoter_cov = Path(a.promoter_cov)
        if a.h5ad: cfg.h5ad = Path(a.h5ad)
        import scanpy as sc
        adata = sc.read_h5ad(cfg.h5ad)
    if a.no_adjust:
        cfg.adjust = False
    cfg.out.mkdir(parents=True, exist_ok=True)
    step(cfg, "gene-level tests", run, cfg, adata)
    (cfg.out / "run_log.txt").write_text("\n".join(cfg.log), encoding="utf8")
    print("output in", cfg.out)


if __name__ == "__main__":
    main()
