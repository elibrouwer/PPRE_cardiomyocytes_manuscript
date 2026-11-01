"""run_ppre_hypothesis_tests_2.py -- second pre-specified family of donor-level tests of the final PPRE gene list: variability and coherence.

    python run_ppre_hypothesis_tests_2.py --bed PPRE_sitecount_ranked_R_dedup.bed --out Results_hypothesis_tests_2

Same data, gene list, donors and random-set machinery as run_ppre_hypothesis_tests.py (Tests 1 and 2: disease and receptor co-variation, reported separately). Fixed before any result was looked at:

  Data      all ventricular cardiomyocyte nuclei summed per donor (donors with >= 100 nuclei), log2(CPM + 1). The effects of cardiomyopathy status and
            log10(nuclei per donor) are removed from every gene (residuals of a linear model), so disease and depth do not create variability or correlation.
  Test 3    Between-donor variability. Is the expression of the 2,000 PPRE genes more variable across donors than that of matched random genes?
            Per gene: the MAD of the residuals (robust to a single outlier donor), on the log scale. Because variability depends on the mean, the statistic is
            "excess variability": the residual of log(MAD) after a cubic fit on mean expression over all candidate genes. Statistic: mean excess variability.
  Test 4    Co-expression coherence. Do the 2,000 PPRE genes behave as a module across donors?
            Statistic: mean pairwise Pearson correlation of the residuals among the PPRE genes.
  Null      10,000 random gene sets of the same size, drawn from all candidate genes (permutation of the PPRE label), matched on the mean-expression decile.
            Two-sided empirical p = (1 + #|stat_random - mean(stat_random)| >= |stat_PPRE - mean(stat_random)|) / (1 + n).
  Family    Tests 3 and 4 are the family; Bonferroni threshold 0.05 / 2 = 0.025.

Descriptive (not tested): the share of variance of the first principal component of the PPRE genes; the same two statistics with the null matched on expression decile AND promoter GC
tertile (sensitivity to the GC bias of the score; only if --covariates is found); the same two statistics in normal donors only (skipped if there are fewer than 15).

The result is reported whatever it is. Output: figures/H3_H4_random_sets.pdf, tables/*.csv, numbers_hypothesis_tests_2.md, run_log.txt. The output folder is committed and pushed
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
from statsmodels.stats.multitest import multipletests  # noqa: F401  (kept for parity with the first script)

import vcm_pseudobulk_pipeline as P
from run_ppre_hypothesis_tests import MIN_CELLS, SEED, ols_t, random_sets, set_test  # helpers of the first script (same folder)

HERE = Path(__file__).resolve().parent
DEFAULT_BED = HERE / "PPRE_sitecount_ranked_R_dedup.bed"
DEFAULT_CLUSTERED = HERE / "Results" / "vcm_clustered.h5ad"
DEFAULT_COVARIATES = HERE / "PPRE_promoter_covariates.csv"
ALPHA_FAMILY = 0.05 / 2


# ------------------------------------------------------------------ statistics
def residuals(Y, X):
    """Residuals of every column of Y (donors x genes) after regression on X."""
    return Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]


def excess_variability(E, mean_expr):
    """Per gene: log MAD of the residuals, minus its cubic fit on mean expression over all genes."""
    mad = np.median(np.abs(E - np.median(E, axis=0)), axis=0) * 1.4826
    lm = np.log(np.maximum(mad, 1e-6)); x = (mean_expr - mean_expr.mean()) / mean_expr.std()
    A = np.column_stack([x ** k for k in range(4)])
    return lm - A @ np.linalg.lstsq(A, lm, rcond=None)[0]


def standardise(E):
    S = E - E.mean(axis=0); sd = S.std(axis=0, ddof=1); sd[sd == 0] = 1.0
    return S / sd


def coherence(Zs, sets, chunk=500):
    """Mean pairwise Pearson correlation among the genes of every set (rows of `sets`), and the share of variance of the first principal component.
    Zs: standardised residuals (donors x genes, unit variance). With s = sum of the set's columns: mean r = (|s|^2 / (n - 1) - k) / (k (k - 1))."""
    n, k = Zs.shape[0], sets.shape[1]; mean_r = np.empty(len(sets)); pc1 = np.empty(len(sets))
    for i in range(len(sets)):
        B = Zs[:, sets[i]]; s = B.sum(axis=1); Gm = B @ B.T
        mean_r[i] = (s @ s / (n - 1) - k) / (k * (k - 1))
        pc1[i] = np.linalg.eigvalsh(Gm)[-1] / np.trace(Gm)   # donors x donors Gram matrix has the same non-zero eigenvalues as the gene covariance
    return mean_r, pc1


def coherence_one(Zs, idx):
    r, p = coherence(Zs, np.asarray(idx)[None, :]); return float(r[0]), float(p[0])


def empirical(obs, rand):
    c = rand.mean(); p = (1 + int((np.abs(rand - c) >= abs(obs - c)).sum())) / (1 + len(rand))
    return {"statistic": float(obs), "random_mean": float(c), "random_sd": float(rand.std()), "random_2.5%": float(np.quantile(rand, 0.025)),
            "random_97.5%": float(np.quantile(rand, 0.975)), "p_empirical": p, "n_random_sets": len(rand)}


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
    logc = np.log2(P.compute_cpm(pb) + 1)
    meta["cardiomyopathy"] = (~meta["disease"].str.contains("normal", case=False)).astype(float)
    log.append(f"donors kept (>= {a.min_cells} nuclei): {len(meta)}; per group: " + "; ".join(f"{k} {v}" for k, v in meta["disease"].value_counts().items()))

    genes = [g for g in bed["ensembl_genes"].unique() if g in logc.columns]
    Y = logc[genes].to_numpy(dtype=float); G = {g: i for i, g in enumerate(genes)}
    obs = np.array([G[g] for g in top if g in G]); log.append(f"PPRE genes present in the data: {len(obs)} of {len(top)}; candidate pool {len(genes)}")
    mean_expr = Y.mean(axis=0); decile = pd.qcut(pd.Series(mean_expr).rank(method="first"), 10, labels=False).to_numpy()

    Z = np.column_stack([np.ones(len(meta)), meta["cardiomyopathy"].to_numpy(), np.log10(meta["n_cells"].to_numpy(dtype=float))])
    E = residuals(Y, Z); Zs = standardise(E)
    exv = excess_variability(E, mean_expr)
    pool = np.arange(len(genes)); rng = np.random.default_rng(SEED + 1)
    sets = random_sets(obs, pool, decile, a.draws, rng)
    res, dists = [], {}

    # ---- Test 3: between-donor variability
    r3, d3 = set_test(exv, obs, sets); r3.update(test="Test 3: excess between-donor variability (mean of the mean-adjusted log MAD of the PPRE genes)", status="primary"); res.append(r3); dists["Test 3"] = (d3, r3)

    # ---- Test 4: coherence
    log.append(f"Test 4: {len(sets)} random sets, this takes a few minutes")
    obs_r, obs_pc = coherence_one(Zs, obs)
    rand_r, rand_pc = coherence(Zs, sets)
    r4 = empirical(obs_r, rand_r); r4.update(test="Test 4: coherence (mean pairwise correlation among the PPRE genes)", status="primary"); res.append(r4); dists["Test 4"] = (rand_r, r4)
    rp = empirical(obs_pc, rand_pc); rp.update(test="share of variance of the first principal component of the PPRE genes", status="descriptive"); res.append(rp)

    # ---- descriptive: normal donors only
    nor = meta["disease"].str.contains("normal", case=False).to_numpy()
    if nor.sum() >= 15:
        En = residuals(Y[nor], Z[nor][:, [0, 2]]); Zn = standardise(En); exn = excess_variability(En, mean_expr)
        rn, _ = set_test(exn, obs, sets); rn.update(test=f"excess variability, normal donors only ({int(nor.sum())} donors)", status="descriptive"); res.append(rn)
        rr_, _ = coherence(Zn, sets[:min(len(sets), 2000)]); oc, _ = coherence_one(Zn, obs)
        rc = empirical(oc, rr_); rc.update(test=f"coherence, normal donors only ({int(nor.sum())} donors; {len(rr_)} sets)", status="descriptive"); res.append(rc)
    else:
        log.append(f"normal-donor-only analysis skipped ({int(nor.sum())} normal donors)")

    # ---- descriptive: null matched on expression decile and promoter GC tertile
    cov_path = Path(a.covariates)
    if cov_path.exists():
        cov = pd.read_csv(cov_path).drop_duplicates("ensembl").set_index("ensembl")
        gc = cov["promoter_gc"].reindex(genes)
        if gc.notna().mean() > 0.95:
            gct = pd.qcut(gc.fillna(gc.median()).rank(method="first"), 3, labels=False).to_numpy()
            for label, key in (("expression decile x GC tertile", decile * 3 + gct), ("expression quintile x GC tertile", (decile // 2) * 3 + gct)):
                try:
                    sets_gc = random_sets(obs, pool, key, a.draws, np.random.default_rng(SEED + 2))
                except ValueError as e:
                    log.append(f"GC-matched null ({label}) not possible: {e}"); continue
                g3, _ = set_test(exv, obs, sets_gc); g3.update(test=f"Test 3 again, null matched on {label}", status="descriptive"); res.append(g3)
                gr, _ = coherence(Zs, sets_gc[:min(len(sets_gc), 2000)]); g4 = empirical(obs_r, gr)
                g4.update(test=f"Test 4 again, null matched on {label} ({len(gr)} sets)", status="descriptive"); res.append(g4)
                log.append(f"GC-matched sensitivity done with {label}"); break
        else:
            log.append("GC-matched sensitivity skipped: promoter GC missing for too many candidate genes")
    else:
        log.append(f"GC-matched sensitivity skipped: {cov_path} not found")

    R = pd.DataFrame(res)[["status", "test", "statistic", "random_mean", "random_sd", "random_2.5%", "random_97.5%", "p_empirical", "n_random_sets"]]
    R["significant_at_0.025"] = np.where(R["status"] == "primary", R["p_empirical"] < ALPHA_FAMILY, np.nan)
    R.to_csv(out / "tables" / "hypothesis_tests_2_summary.csv", index=False)
    pd.DataFrame({"ensembl": genes, "in_ppre_top2000": np.isin(np.arange(len(genes)), obs), "mean_log2cpm": mean_expr, "expression_decile": decile,
                  "excess_variability": exv}).to_csv(out / "tables" / "hypothesis_2_gene_level.csv", index=False)
    meta.to_csv(out / "tables" / "hypothesis_2_donors_used.csv", index=False)

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(out / "figures" / "H3_H4_random_sets.pdf") as pdf:
        fig, axes = plt.subplots(1, len(dists), figsize=(5 * len(dists), 3.8))
        for ax, (name, (dist, r)) in zip(np.atleast_1d(axes), dists.items()):
            ax.hist(dist, bins=50, color="#BBBBBB"); ax.axvline(r["statistic"], color="#D96C6C", lw=2)
            ax.set_xlabel("mean excess variability" if name == "Test 3" else "mean pairwise correlation"); ax.set_ylabel("random gene sets (n)")
            ax.set_title(f"{name}: PPRE (red) vs {len(dist)} matched random sets\np = {r['p_empirical']:.3g}", fontsize=9)
        plt.tight_layout(); pdf.savefig(fig); plt.close(fig)

    lines = ["# Pre-specified donor-level tests 3 and 4 of the final PPRE gene list: variability and coherence (generated; do not edit by hand)", "",
             f"Donors: {len(meta)} ({'; '.join(f'{k} {v}' for k, v in meta['disease'].value_counts().items())}). PPRE genes: {len(obs)}. Random sets per test: {a.draws}. "
             f"Bonferroni threshold for the two primary tests: {ALPHA_FAMILY}.", "", "```", R.round(4).to_string(index=False), "```"]
    (out / "numbers_hypothesis_tests_2.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "run_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log)); print(R.round(4).to_string(index=False))
    return out


def publish(out, a):
    def git(*args): return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    git("add", "--", str(out)); r = git("commit", "-m", "hypothesis tests 3 and 4: variability and coherence")
    if r.returncode: print("git commit:", (r.stderr or r.stdout).strip()[-300:]); return
    for k in range(1, a.push_attempts + 1):
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        git("pull", "--rebase", "--autostash")
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        time.sleep(30 * k)
    print("PUSH FAILED: the commit stays local; run `git pull --rebase --autostash` and `git push` later.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", default=str(DEFAULT_BED)); ap.add_argument("--clustered", default=str(DEFAULT_CLUSTERED)); ap.add_argument("--out", default=str(HERE / "Results_hypothesis_tests_2"))
    ap.add_argument("--covariates", default=str(DEFAULT_COVARIATES)); ap.add_argument("--draws", type=int, default=10000); ap.add_argument("--min-cells", type=int, default=MIN_CELLS)
    ap.add_argument("--push-attempts", type=int, default=5); ap.add_argument("--no-push", dest="push", action="store_false")
    a = ap.parse_args()
    try:
        o = run(a)
    except Exception:
        traceback.print_exc(); raise SystemExit(1)
    if a.push: publish(o, a)
