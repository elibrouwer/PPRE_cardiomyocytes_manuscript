"""run_recluster_cardiomyocytes.py -- re-normalise the ventricular cardiomyocytes, cluster them again and ask: is this clustering better than the atlas-PCA clustering?

Why. The clusters used so far (leiden_final) were made on the PCA that came with the atlas: reused, not recomputed. The re-clustering check gave ARI 0.34-0.67 between
n_neighbors settings, the matched "cluster 4" had an effect between -0.6 and +3.8 %, and the cluster effects were relative to an arbitrary reference cluster (cluster 0). This
script builds new embeddings from the raw counts and compares them with the old clustering on the SAME criteria. "Better" is judged only on things that do not use the PPRE result:
stability, donor mixing and depth confounding. The PPRE comparison is reported afterwards and never used to choose a variant.

Variants (all from the raw counts of the clustered nuclei, vcm_clustered.h5ad)
  atlas_pca             the existing clustering (leiden_final) and the existing X_pca; the baseline. Re-clustered here with the same code as the others so the numbers are comparable.
  renorm                normalize_total 1e4 -> log1p -> 3,000 highly variable genes (seurat_v3, donor as batch) -> scale -> PCA 30
  renorm_harmony        renorm + Harmony on donor_id (removes donor-specific structure from the embedding)
  renorm_harmony_noppre renorm_harmony, but the 2,000 PPRE genes cannot be selected as variable genes, so the clusters are not built from the genes that are then tested

Criteria
  Stability   ARI of the nn=40 clustering against nn = 10, 20, 30, 50 (as in the old robustness check) and against three 80 % subsamples of the nuclei.
  Donor mix   per cluster: share of the largest donor, effective number of donors, Cramer's V of cluster x donor and cluster x disease.
  Depth       eta^2 of log10(total counts per nucleus) explained by the cluster.
PPRE comparison (reported, not used for choosing)
  Per donor and cluster, summed counts -> log2(CPM+1); effect of a cluster = mean over donors of (cluster - the same donor's other clusters), no reference cluster. Statistic: mean over
  the PPRE genes. Null: random gene sets matched on expression decile, drawn from all candidate genes (a permutation of the PPRE label). Also the selection-aware p of the most extreme cluster.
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
from anndata import AnnData
from scipy import sparse, stats
from sklearn.metrics import adjusted_rand_score

import vcm_pseudobulk_pipeline as P
from run_ppre_hypothesis_tests import random_sets, set_test

HERE = Path(__file__).resolve().parent
SEED = 20261102
NN_REF, RES = 40, 0.3          # the settings of the old clustering (final_n_neighbors, final_resolution)
NN_ALT = (10, 20, 30, 50)       # as in the old robustness check
MIN_CELLS = 100
LEIDEN_FLAVOR = "igraph"        # as in vcm_pseudobulk_pipeline.finalize_clusters
VARIANTS = ("atlas_pca", "renorm", "renorm_harmony", "renorm_harmony_noppre")


# ------------------------------------------------------------------ embeddings
def embed(raw, variant, ppre_ids, a, log):
    """Return the (nuclei x components) matrix that the variant clusters on."""
    if variant == "atlas_pca":
        return np.asarray(raw.obsm["X_pca"])[:, :20]
    ad = raw.copy()
    ad.obs = ad.obs[["donor_id"]].copy()
    if variant.endswith("noppre"):
        keep = ~ad.var_names.isin(ppre_ids)
        log.append(f"  {variant}: {int((~keep).sum())} PPRE genes removed before variable-gene selection")
        ad = ad[:, keep].copy()
    try:
        sc.pp.highly_variable_genes(ad, n_top_genes=a.n_hvg, flavor="seurat_v3", batch_key="donor_id")
    except Exception as e:
        log.append(f"  {variant}: seurat_v3 with batch_key failed ({type(e).__name__}); using it without batch_key")
        sc.pp.highly_variable_genes(ad, n_top_genes=a.n_hvg, flavor="seurat_v3")
    ad = ad[:, ad.var["highly_variable"]].copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.pp.scale(ad, max_value=10)
    sc.pp.pca(ad, n_comps=a.n_pcs, random_state=SEED)
    rep = ad.obsm["X_pca"]
    if "harmony" in variant:
        import harmonypy
        ho = harmonypy.run_harmony(rep, ad.obs, "donor_id", random_state=SEED, verbose=False)
        z = np.asarray(ho.Z_corr)
        rep = z.T if z.shape[0] == rep.shape[1] else z
    return np.asarray(rep, dtype=np.float32)


def cluster(rep, nn, res=RES, seed=SEED):
    ad = AnnData(np.zeros((rep.shape[0], 1), dtype=np.float32))
    ad.obsm["rep"] = rep
    sc.pp.neighbors(ad, n_neighbors=nn, use_rep="rep", random_state=seed)
    sc.tl.leiden(ad, resolution=res, random_state=seed, flavor=LEIDEN_FLAVOR, n_iterations=2, directed=False, key_added="c")
    return ad.obs["c"].astype(int).to_numpy()


# ------------------------------------------------------------------ criteria
def cramers_v(a, b):
    t = pd.crosstab(a, b).to_numpy()
    if min(t.shape) < 2: return float("nan")
    chi2 = stats.chi2_contingency(t, correction=False)[0]
    return float(np.sqrt(chi2 / (t.sum() * (min(t.shape) - 1))))


def stability(rep, ref, a, log, name):
    rows = []
    for nn in NN_ALT:
        lab = cluster(rep, nn)
        rows.append(dict(kind=f"nn={nn}", ari=adjusted_rand_score(ref, lab), n_clusters=len(np.unique(lab))))
        log.append(f"  {name}: nn={nn} -> {rows[-1]['n_clusters']} clusters, ARI {rows[-1]['ari']:.3f}")
    rng = np.random.default_rng(SEED)
    for k in range(a.subsamples):
        sub = np.sort(rng.choice(len(ref), int(0.8 * len(ref)), replace=False))
        lab = cluster(rep[sub], NN_REF, seed=SEED + 1 + k)
        rows.append(dict(kind=f"subsample{k + 1}", ari=adjusted_rand_score(ref[sub], lab), n_clusters=len(np.unique(lab))))
        log.append(f"  {name}: 80% subsample {k + 1} -> {rows[-1]['n_clusters']} clusters, ARI {rows[-1]['ari']:.3f}")
    return pd.DataFrame(rows)


def mixing_and_depth(lab, obs, depth):
    don, dis = obs["donor_id"].astype(str).to_numpy(), obs["disease"].astype(str).to_numpy()
    rows = []
    for k in np.unique(lab):
        m = lab == k; p = pd.Series(don[m]).value_counts(normalize=True)
        rows.append(dict(cluster=k, n_nuclei=int(m.sum()), top_donor_share=float(p.iloc[0]), effective_donors=float(np.exp(-(p * np.log(p)).sum())),
                         n_donors=int((pd.Series(don[m]).value_counts() >= 20).sum()), median_log10_counts=float(np.median(depth[m]))))
    tot = ((depth - depth.mean()) ** 2).sum()
    between = sum(((depth[lab == k].mean() - depth.mean()) ** 2) * (lab == k).sum() for k in np.unique(lab))
    summ = dict(n_clusters=len(np.unique(lab)), smallest_cluster=min(r["n_nuclei"] for r in rows), max_top_donor_share=max(r["top_donor_share"] for r in rows),
                min_effective_donors=min(r["effective_donors"] for r in rows), cramers_v_donor=cramers_v(lab, don), cramers_v_disease=cramers_v(lab, dis),
                eta2_depth=float(between / tot))
    return pd.DataFrame(rows), summ


# ------------------------------------------------------------------ PPRE comparison (one cluster against the rest of the same donor)
def ppre_by_cluster(Xg, donors, lab, obs_idx, sets, decile, name, min_cells=MIN_CELLS):
    d_codes, d_names = pd.factorize(donors); ks = np.unique(lab); K = len(ks)
    k_codes = np.searchsorted(ks, lab); g = d_codes * K + k_codes
    M = sparse.csr_matrix((np.ones(len(g)), (g, np.arange(len(g)))), shape=(len(d_names) * K, len(g)))
    S = np.asarray((M @ Xg).todense()).reshape(len(d_names), K, -1); n = np.asarray(M.sum(axis=1)).reshape(len(d_names), K)
    tot = S.sum(axis=1); ntot = n.sum(axis=1)

    def l2(x): return np.log2(x / x.sum(axis=-1, keepdims=True) * 1e6 + 1)
    out, srands = [], []
    for ci, k in enumerate(ks):
        ok = (n[:, ci] >= min_cells) & (ntot - n[:, ci] >= min_cells)
        if ok.sum() < 5:
            out.append(dict(variant=name, cluster=k, n_donors=int(ok.sum()), note="fewer than 5 donors with enough nuclei in and outside the cluster")); srands.append(None); continue
        vec = (l2(S[ok, ci, :]) - l2(tot[ok] - S[ok, ci, :])).mean(axis=0)
        r, sr = set_test(vec, obs_idx, sets)
        r.update(variant=name, cluster=k, n_donors=int(ok.sum()), z=(r["statistic"] - r["random_mean"]) / r["random_sd"]); out.append(r); srands.append(sr)
    ok_i = [i for i, s in enumerate(srands) if s is not None]
    if ok_i:
        zr = np.vstack([(srands[i] - srands[i].mean()) / srands[i].std() for i in ok_i]); mx = np.abs(zr).max(axis=0)
        zo = max(abs(out[i]["z"]) for i in ok_i); p_max = (1 + int((mx >= zo).sum())) / (1 + len(mx))
        for i in ok_i: out[i]["p_max_over_clusters"] = p_max
    return pd.DataFrame(out)


def md_table(df, index=True):
    """Markdown table without the optional `tabulate` dependency."""
    d = df.reset_index() if index else df
    rows = [[("" if (isinstance(v, float) and np.isnan(v)) else str(v)) for v in r] for r in d.itertuples(index=False)]
    return "\n".join(["| " + " | ".join(map(str, d.columns)) + " |", "|" + "---|" * len(d.columns)] + ["| " + " | ".join(r) + " |" for r in rows])


# ------------------------------------------------------------------ run
def run(a):
    out = Path(a.out); (out / "tables").mkdir(parents=True, exist_ok=True); (out / "figures").mkdir(exist_ok=True)
    class Log(list):
        def append(self, s): print(s, flush=True); super().append(s)    # progress is visible while the run goes on
    log = Log([f"started {datetime.datetime.now():%Y-%m-%d %H:%M}; scanpy {sc.__version__}; seed {SEED}; nn {NN_REF}, resolution {RES}, HVG {a.n_hvg}, PCs {a.n_pcs}",
           f"gene list {a.bed} (md5 {hashlib.md5(Path(a.bed).read_bytes()).hexdigest()})"])
    bed = pd.read_csv(a.bed, sep="\t", comment="#", header=0)
    top = bed.sort_values("score", ascending=False, kind="mergesort").head(2000)["ensembl_genes"].tolist()

    vcm = sc.read_h5ad(a.clustered); raw = P.extract_raw_counts(vcm); del vcm
    if a.max_cells and raw.n_obs > a.max_cells:
        raw = raw[np.sort(np.random.default_rng(SEED).choice(raw.n_obs, a.max_cells, replace=False))].copy()
        log.append(f"TEST RUN: subsampled to {raw.n_obs} nuclei")
    raw.X = sparse.csr_matrix(raw.X)
    log.append(f"{raw.n_obs} nuclei, {raw.n_vars} genes, {raw.obs['donor_id'].nunique()} donors")
    depth = np.log10(np.asarray(raw.X.sum(axis=1)).ravel() + 1)

    genes = [g for g in bed["ensembl_genes"].unique() if g in set(raw.var_names)]
    gi = raw.var_names.get_indexer(genes); Xg = raw.X[:, gi].tocsr(); G = {g: i for i, g in enumerate(genes)}
    obs_idx = np.array([G[g] for g in top if g in G]); log.append(f"PPRE genes present: {len(obs_idx)} of {len(top)}; candidate genes {len(genes)}")
    allpb = np.asarray(Xg.sum(axis=0)).ravel(); mean_expr = np.log2(allpb / allpb.sum() * 1e6 + 1)
    decile = pd.qcut(pd.Series(mean_expr).rank(method="first"), 10, labels=False).to_numpy()
    sets = random_sets(obs_idx, np.arange(len(genes)), decile, a.draws, np.random.default_rng(SEED + 1))

    labels, stab, summ, ppre, clus = {}, [], [], [], []
    for v in [x for x in a.variants.split(",") if x]:
        t0 = time.time(); log.append(f"== {v}")
        if v == "atlas_pca" and "leiden_final" not in raw.obs:
            log.append("  no leiden_final in the file: skipped"); continue
        rep = embed(raw, v, set(top), a, log)
        ref = cluster(rep, NN_REF); labels[v] = ref
        log.append(f"  reference clustering: {len(np.unique(ref))} clusters, sizes {np.bincount(ref).tolist()}")
        if v == "atlas_pca":
            old = raw.obs["leiden_final"].astype(str).to_numpy()
            log.append(f"  agreement of the re-clustering with the stored leiden_final: ARI {adjusted_rand_score(old, ref):.3f}")
            labels["leiden_final_stored"] = pd.factorize(old, sort=True)[0]
        s = stability(rep, ref, a, log, v); s.insert(0, "variant", v); stab.append(s)
        cm, sm = mixing_and_depth(ref, raw.obs, depth); cm.insert(0, "variant", v); clus.append(cm)
        sm.update(variant=v, ari_nn_mean=s[s.kind.str.startswith("nn")].ari.mean(), ari_nn_min=s[s.kind.str.startswith("nn")].ari.min(),
                  ari_subsample_mean=s[s.kind.str.startswith("sub")].ari.mean()); summ.append(sm)
        ppre.append(ppre_by_cluster(Xg, raw.obs["donor_id"].astype(str).to_numpy(), ref, obs_idx, sets, decile, v))
        log.append(f"  done in {(time.time() - t0) / 60:.1f} min")
    if "leiden_final_stored" in labels:
        ppre.append(ppre_by_cluster(Xg, raw.obs["donor_id"].astype(str).to_numpy(), labels["leiden_final_stored"], obs_idx, sets, decile, "stored_leiden_final"))

    summ = pd.DataFrame(summ).set_index("variant"); stab = pd.concat(stab); clus = pd.concat(clus); ppre = pd.concat(ppre)
    summ.to_csv(out / "tables" / "recluster_summary.csv"); stab.to_csv(out / "tables" / "recluster_stability.csv", index=False)
    clus.to_csv(out / "tables" / "recluster_clusters.csv", index=False); ppre.to_csv(out / "tables" / "recluster_ppre_by_cluster.csv", index=False)
    pd.DataFrame({"nucleus": raw.obs_names, "donor_id": raw.obs["donor_id"].astype(str).to_numpy(), **{k: v for k, v in labels.items()}}).to_csv(out / "tables" / "recluster_labels.csv.gz", index=False)

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for i, (v, d) in enumerate(stab.groupby("variant", sort=False)):
        ax[0].scatter(np.full(len(d), i) + np.linspace(-0.12, 0.12, len(d)), d["ari"], c=["C0" if k.startswith("nn") else "C1" for k in d["kind"]], s=22)
    ax[0].set_xticks(range(summ.shape[0])); ax[0].set_xticklabels(summ.index, rotation=25, ha="right"); ax[0].set_ylabel("ARI vs nn=40 clustering"); ax[0].set_ylim(0, 1); ax[0].set_title("stability (blue: n_neighbors, orange: 80% subsample)", fontsize=9)
    ax[1].bar(range(summ.shape[0]), summ["cramers_v_donor"]); ax[1].set_xticks(range(summ.shape[0])); ax[1].set_xticklabels(summ.index, rotation=25, ha="right"); ax[1].set_title("Cramer's V, cluster x donor (lower: less donor-driven)", fontsize=9)
    ax[2].bar(range(summ.shape[0]), summ["eta2_depth"]); ax[2].set_xticks(range(summ.shape[0])); ax[2].set_xticklabels(summ.index, rotation=25, ha="right"); ax[2].set_title("share of depth variance explained by cluster", fontsize=9)
    fig.tight_layout(); fig.savefig(out / "figures" / "recluster_comparison.pdf"); plt.close(fig)

    lines = ["# Re-normalised cardiomyocyte clustering (generated; do not edit by hand)", "",
             "## Criteria that do not use the PPRE result", "", md_table(summ.round(3)), "",
             "Stability: ARI against the nn=40 clustering of the same variant (1 = identical). The old atlas-PCA clustering is the first row.", "",
             "## PPRE genes per cluster (cluster minus the rest of the same donor, log2 CPM; reported, not used to choose)", "",
             md_table(ppre[[c for c in ["variant", "cluster", "n_donors", "statistic", "random_mean", "random_sd", "z", "p_empirical", "p_max_over_clusters"] if c in ppre]].round(4), index=False), ""]
    (out / "numbers_recluster.md").write_text("\n".join(lines), encoding="utf-8")
    log.append(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M}")
    (out / "run_log.txt").write_text("\n".join(log), encoding="utf-8"); print("\n".join(lines))
    return out


def publish(out, a):
    def git(*args): return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    git("add", "--", str(out)); r = git("commit", "-m", "re-normalised cardiomyocyte clustering")
    if r.returncode: print("git commit:", (r.stderr or r.stdout).strip()[-300:]); return
    for k in range(1, a.push_attempts + 1):
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        git("pull", "--rebase", "--autostash")
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        time.sleep(30 * k)
    print("PUSH FAILED: the commit stays local; run `git pull --rebase --autostash` and `git push` later.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", default=str(HERE / "PPRE_sitecount_ranked_R_dedup.bed")); ap.add_argument("--clustered", default=str(HERE / "Results" / "vcm_clustered.h5ad"))
    ap.add_argument("--out", default=str(HERE / "Results_recluster")); ap.add_argument("--variants", default=",".join(VARIANTS))
    ap.add_argument("--n-hvg", type=int, default=3000); ap.add_argument("--n-pcs", type=int, default=30); ap.add_argument("--subsamples", type=int, default=3)
    ap.add_argument("--draws", type=int, default=5000); ap.add_argument("--max-cells", type=int, default=0, help="test runs only: subsample the nuclei")
    ap.add_argument("--leiden-flavor", default="igraph", choices=["igraph", "leidenalg"], help="igraph fails on some Windows numpy builds; leidenalg is for local tests")
    ap.add_argument("--push-attempts", type=int, default=5); ap.add_argument("--no-push", dest="push", action="store_false")
    a = ap.parse_args(); LEIDEN_FLAVOR = a.leiden_flavor
    try:
        o = run(a)
    except Exception:
        traceback.print_exc(); raise SystemExit(1)
    if a.push: publish(o, a)
