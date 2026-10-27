"""run_ppre_hypothesis_tests.py -- two pre-specified donor-level tests of the final PPRE gene list in cardiomyocytes.

    python run_ppre_hypothesis_tests.py --bed PPRE_sitecount_ranked_R_dedup.bed --out Results_hypothesis_tests

Fixed before any result was looked at (the gene list is the top 2,000 genes of the final score, the same list as the snRNA-seq runner):

  Data      all ventricular cardiomyocyte nuclei of the clustered atlas (Results/vcm_clustered.h5ad), summed per donor (donors with >= 100 nuclei),
            CPM, log2(CPM + 1). Clusters are NOT used: the question is about the donor, not about a sub-state.
  Test 1    Disease. Are the 2,000 PPRE genes shifted between cardiomyopathy donors (all non-"normal" donors) and normal donors?
            Per gene: linear model  log2 CPM ~ cardiomyopathy + log10(nuclei per donor); t value of the cardiomyopathy term.
            Statistic: mean t of the 2,000 genes.
  Test 2    Receptors. Do the 2,000 PPRE genes co-vary with receptor expression across donors?
            Receptor index = mean of the z-scored log2 CPM of PPARA and RXRA (the cardiac PPAR/RXR pair). Per gene: Spearman correlation with the index
            after removing cardiomyopathy status and log10(nuclei per donor) from the ranks (partial Spearman). Statistic: mean partial rho.
            PPARA and RXRA themselves are left out of the gene sets.
  Null      10,000 random gene sets of the same size, drawn from all candidate genes (all genes of the gene list file that are present in the data, the PPRE
            genes included: a permutation of the PPRE label), matched on the mean-expression decile. Two-sided empirical p = (1 + #|stat_random - mean(stat_random)| >= |stat_PPRE - mean(stat_random)|) / (1 + n).
  Family    the two tests are the family; Bonferroni threshold 0.05 / 2 = 0.025. Everything else in the output is labelled descriptive and is not tested.

Descriptive (not tested): DCM only vs normal; each receptor separately (PPARA, PPARD, PPARG, RXRA, PPARGC1A); the share of PPRE genes with BH-adjusted p < 0.05 in Test 1.

The result is reported whatever it is. Output: figures/H1_H2_random_sets.pdf, tables/*.csv, numbers_hypothesis_tests.md, run_log.txt. The output folder is committed and pushed
to GitHub at the end (--no-push turns that off).
"""
import argparse
import datetime
import hashlib
import subprocess
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests

import vcm_pseudobulk_pipeline as P

HERE = Path(__file__).resolve().parent
DEFAULT_BED = HERE / "PPRE_sitecount_ranked_R_dedup.bed"
DEFAULT_CLUSTERED = HERE / "Results" / "vcm_clustered.h5ad"
RECEPTORS = {"PPARA": "primary", "RXRA": "primary", "PPARD": "descriptive", "PPARG": "descriptive", "PPARGC1A": "descriptive"}
INDEX_GENES = ("PPARA", "RXRA")
MIN_CELLS = 100
SEED = 20261027
ALPHA_FAMILY = 0.05 / 2


# ------------------------------------------------------------------ statistics
def ols_t(Y, X, j):
    """t value of column j of X for every column of Y (donors x genes)."""
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ X.T @ Y
    resid = Y - X @ beta
    df = X.shape[0] - X.shape[1]
    s2 = (resid ** 2).sum(axis=0) / df
    se = np.sqrt(s2 * XtX_inv[j, j])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = beta[j] / se
    t[~np.isfinite(t)] = 0.0
    return t, 2 * stats.t.sf(np.abs(t), df)


def partial_rho(Y, index, Z):
    """Spearman correlation of every column of Y with `index` after removing the columns of Z from the ranks."""
    R = np.apply_along_axis(stats.rankdata, 0, Y)
    r = stats.rankdata(index)
    H = Z @ np.linalg.inv(Z.T @ Z) @ Z.T
    Rr = R - H @ R
    rr = r - H @ r
    Rr = Rr - Rr.mean(axis=0); rr = rr - rr.mean()
    den = np.sqrt((Rr ** 2).sum(axis=0) * (rr ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = (Rr.T @ rr) / den
    rho[~np.isfinite(rho)] = 0.0
    return rho


def random_sets(obs_idx, pool_idx, decile, n, rng, chunk=2000):
    """n random sets with the same number of genes per expression decile as obs_idx, drawn without replacement from pool_idx. The pool contains the
    observed genes too, so the test is a permutation of the PPRE label within expression deciles (drawing only from the other genes would make the
    null too narrow: the PPRE set and its complement share a fixed total)."""
    obs_per_dec = pd.Series(decile[obs_idx]).value_counts().to_dict()
    rest_by_dec = {d: pool_idx[decile[pool_idx] == d] for d in obs_per_dec}
    out = []
    for start in range(0, n, chunk):
        m = min(chunk, n - start); cols = []
        for d, k in obs_per_dec.items():
            pool = rest_by_dec[d]
            if len(pool) < 2 * k: raise ValueError(f"candidate pool too small for matched random sets (expression decile {d}: {len(pool)} other genes for {k} list genes)")
            cols.append(pool[np.argpartition(rng.random((m, len(pool))), k - 1, axis=1)[:, :k]])
        out.append(np.hstack(cols))
    return np.vstack(out)


def set_test(vec, obs_idx, sets, extra=None):
    """Compare the mean of `vec` over the PPRE genes with the same mean over the random sets (two-sided, centred on the random mean)."""
    s_obs = float(vec[obs_idx].mean()); s_rand = vec[sets].mean(axis=1); c = s_rand.mean()
    p = (1 + int((np.abs(s_rand - c) >= abs(s_obs - c)).sum())) / (1 + len(s_rand))
    return {"statistic": s_obs, "random_mean": float(c), "random_sd": float(s_rand.std()), "random_2.5%": float(np.quantile(s_rand, 0.025)),
            "random_97.5%": float(np.quantile(s_rand, 0.975)), "p_empirical": p, "n_random_sets": len(s_rand)}, s_rand


# ------------------------------------------------------------------ run
def run(a):
    out = Path(a.out); (out / "tables").mkdir(parents=True, exist_ok=True); (out / "figures").mkdir(exist_ok=True)
    log = [f"started {datetime.datetime.now():%Y-%m-%d %H:%M}; scanpy {sc.__version__}", f"gene list {a.bed} (md5 {hashlib.md5(Path(a.bed).read_bytes()).hexdigest()})"]
    bed = pd.read_csv(a.bed, sep="\t", comment="#", header=0)
    top = bed.sort_values("score", ascending=False, kind="mergesort").head(2000)["ensembl_genes"].tolist()
    log.append(f"top {len(top)} genes ({len(set(top))} unique), md5 of the sorted list {hashlib.md5(','.join(sorted(top)).encode()).hexdigest()}")

    vcm = sc.read_h5ad(a.clustered); raw = P.extract_raw_counts(vcm)
    pb, meta = P.make_pseudobulk(raw, groupby=["donor_id"])
    dis = raw.obs[["donor_id", "disease"]].drop_duplicates().set_index("donor_id")["disease"].astype(str)
    meta["disease"] = meta["donor_id"].map(dis).values
    keep = (meta["n_cells"] >= a.min_cells).values
    pb, meta = pb.loc[keep], meta.loc[keep].reset_index(drop=True); pb = pb.reset_index(drop=True)
    cpm = P.compute_cpm(pb); logc = np.log2(cpm + 1)
    meta["cardiomyopathy"] = (~meta["disease"].str.contains("normal", case=False)).astype(float)
    log.append(f"donors kept (>= {a.min_cells} nuclei): {len(meta)}; per group: " + "; ".join(f"{k} {v}" for k, v in meta["disease"].value_counts().items()))

    genes = [g for g in bed["ensembl_genes"].unique() if g in logc.columns]
    Y = logc[genes].to_numpy(dtype=float); G = {g: i for i, g in enumerate(genes)}
    obs_all = np.array([G[g] for g in top if g in G]); log.append(f"PPRE genes present in the data: {len(obs_all)} of {len(top)}; candidate pool {len(genes)}")
    mean_expr = Y.mean(axis=0); decile = pd.qcut(pd.Series(mean_expr).rank(method="first"), 10, labels=False).to_numpy()

    receptor_ids = {s: P.gene_symbol_to_ensembl(raw, s) for s in RECEPTORS}
    log.append("receptor genes: " + ", ".join(f"{s}={receptor_ids[s]}" for s in RECEPTORS))
    in_pool_receptor = np.array([G[e] for e in receptor_ids.values() if e in G])

    Z = np.column_stack([np.ones(len(meta)), meta["cardiomyopathy"].to_numpy(), np.log10(meta["n_cells"].to_numpy(dtype=float))])
    rng = np.random.default_rng(SEED)
    res, dists = [], {}

    # ---- Test 1: disease
    t1, p1 = ols_t(Y, Z, 1)
    sets1 = random_sets(obs_all, np.arange(len(genes)), decile, a.draws, rng)
    r1, d1 = set_test(t1, obs_all, sets1); r1.update(test="Test 1: cardiomyopathy vs normal (mean t of the PPRE genes)", status="primary"); res.append(r1); dists["Test 1"] = (d1, r1)
    padj = multipletests(p1, method="fdr_bh")[1]
    sig = (padj < 0.05).astype(float)
    rs, _ = set_test(sig, obs_all, sets1); rs.update(test="share of PPRE genes with BH p < 0.05 (cardiomyopathy vs normal)", status="descriptive"); res.append(rs)
    # DCM only
    dcm = meta["disease"].str.contains("dilated", case=False).to_numpy(); nor = meta["disease"].str.contains("normal", case=False).to_numpy()
    if dcm.sum() >= 5 and nor.sum() >= 5:
        sub = dcm | nor; Zs = np.column_stack([np.ones(sub.sum()), dcm[sub].astype(float), np.log10(meta.loc[sub, "n_cells"].to_numpy(dtype=float))])
        td, _ = ols_t(Y[sub], Zs, 1); rd, _ = set_test(td, obs_all, sets1); rd.update(test=f"DCM only vs normal (mean t; {int(dcm.sum())} vs {int(nor.sum())} donors)", status="descriptive"); res.append(rd)

    # ---- Test 2: receptors
    zs = lambda v: (v - v.mean()) / v.std(ddof=1)
    idx_cols = [receptor_ids[s] for s in INDEX_GENES if receptor_ids[s] in logc.columns]
    if len(idx_cols) == len(INDEX_GENES):
        index = np.mean([zs(logc[c].to_numpy(dtype=float)) for c in idx_cols], axis=0)
        rho = partial_rho(Y, index, Z)
        obs2 = np.setdiff1d(obs_all, in_pool_receptor); pool2 = np.setdiff1d(np.arange(len(genes)), in_pool_receptor)
        sets2 = random_sets(obs2, pool2, decile, a.draws, rng)
        r2, d2 = set_test(rho, obs2, sets2); r2.update(test=f"Test 2: partial Spearman with the {'+'.join(INDEX_GENES)} index (mean rho of the PPRE genes)", status="primary"); res.append(r2); dists["Test 2"] = (d2, r2)
        for s, kind in RECEPTORS.items():
            e = receptor_ids[s]
            if s in INDEX_GENES or e not in logc.columns: continue
            rr = partial_rho(Y, zs(logc[e].to_numpy(dtype=float)), Z); rx, _ = set_test(rr, obs2, sets2); rx.update(test=f"partial Spearman with {s} alone (mean rho)", status="descriptive"); res.append(rx)
        for s in INDEX_GENES:
            rr = partial_rho(Y, zs(logc[receptor_ids[s]].to_numpy(dtype=float)), Z); rx, _ = set_test(rr, obs2, sets2); rx.update(test=f"partial Spearman with {s} alone (mean rho)", status="descriptive"); res.append(rx)
        gene_rho = rho
    else:
        log.append("FAIL Test 2: PPARA / RXRA not found in the data"); gene_rho = np.full(len(genes), np.nan)

    R = pd.DataFrame(res)[["status", "test", "statistic", "random_mean", "random_sd", "random_2.5%", "random_97.5%", "p_empirical", "n_random_sets"]]
    R["significant_at_0.025"] = np.where(R["status"] == "primary", R["p_empirical"] < ALPHA_FAMILY, np.nan)
    R.to_csv(out / "tables" / "hypothesis_tests_summary.csv", index=False)
    pd.DataFrame({"ensembl": genes, "in_ppre_top2000": np.isin(np.arange(len(genes)), obs_all), "mean_log2cpm": mean_expr, "expression_decile": decile,
                  "t_cardiomyopathy": t1, "p_cardiomyopathy": p1, "padj_cardiomyopathy": padj, "partial_rho_receptor_index": gene_rho}).to_csv(out / "tables" / "hypothesis_gene_level.csv", index=False)
    meta.to_csv(out / "tables" / "hypothesis_donors_used.csv", index=False)

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(out / "figures" / "H1_H2_random_sets.pdf") as pdf:
        fig, axes = plt.subplots(1, len(dists), figsize=(5 * len(dists), 3.8))
        for ax, (name, (dist, r)) in zip(np.atleast_1d(axes), dists.items()):
            ax.hist(dist, bins=50, color="#BBBBBB"); ax.axvline(r["statistic"], color="#D96C6C", lw=2)
            ax.set_xlabel("mean t (disease)" if name == "Test 1" else "mean partial rho (receptor index)"); ax.set_ylabel("random gene sets (n)")
            ax.set_title(f"{name}: PPRE (red) vs {len(dist)} matched random sets\np = {r['p_empirical']:.3g}", fontsize=9)
        plt.tight_layout(); pdf.savefig(fig); plt.close(fig)

    lines = ["# Pre-specified donor-level tests of the final PPRE gene list (generated; do not edit by hand)", "",
             f"Donors: {len(meta)} ({'; '.join(f'{k} {v}' for k, v in meta['disease'].value_counts().items())}). PPRE genes: {len(obs_all)}. Random sets per test: {a.draws}. "
             f"Bonferroni threshold for the two primary tests: {ALPHA_FAMILY}.", "", "```", R.round(4).to_string(index=False), "```"]
    (out / "numbers_hypothesis_tests.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "run_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log)); print(R.round(4).to_string(index=False))
    return out


def publish(out, a):
    def git(*args): return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    git("add", "--", str(out)); r = git("commit", "-m", "hypothesis tests: disease and receptor co-variation")
    if r.returncode: print("git commit:", (r.stderr or r.stdout).strip()[-300:]); return
    for k in range(1, a.push_attempts + 1):
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        git("pull", "--rebase", "--autostash")
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        time.sleep(30 * k)
    print("PUSH FAILED: the commit stays local; run `git pull --rebase --autostash` and `git push` later.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", default=str(DEFAULT_BED)); ap.add_argument("--clustered", default=str(DEFAULT_CLUSTERED)); ap.add_argument("--out", default=str(HERE / "Results_hypothesis_tests"))
    ap.add_argument("--draws", type=int, default=10000); ap.add_argument("--min-cells", type=int, default=MIN_CELLS)
    ap.add_argument("--push-attempts", type=int, default=5); ap.add_argument("--no-push", dest="push", action="store_false")
    a = ap.parse_args()
    try:
        o = run(a)
    except Exception:
        traceback.print_exc(); raise SystemExit(1)
    if a.push: publish(o, a)
