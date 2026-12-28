"""Step 3: does the score of the top candidate genes differ between the cardiomyocyte clusters?

1. Pseudobulk: add up the counts of all nuclei of one donor in one cluster (at least 100 nuclei).
2. Mixed model: score ~ cluster + disease, with a random intercept for every donor.
   Paired test: the same comparison within donors (Wilcoxon), only with the donors that have both clusters.
3. Choose the target cluster with a rule that is fixed in advance:
   the cluster with the largest positive effect among the clusters with BH-adjusted p < 0.05.
4. Per-gene test for the target cluster against the reference cluster (paired over donors).
5. Control: 200 random gene sets that match the top list in expression. Same statistic
   (largest cluster effect) for the top list and for each random set.
6. Robustness: cluster again with other numbers of neighbours.
Figures: F_donor_depth.pdf, F_clusters.pdf (UMAP of the clusters and the effect per cluster against random sets), F_random_gene_sets.pdf.
Numbers for the text are written to numbers_step3.md.
"""
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import adjusted_rand_score

import helpers
import settings

N_RANDOM_SETS = int(os.environ.get("SNRNA_N_RANDOM_SETS", 200))   # lower only for a test run
NEIGHBOURS_TO_TRY = [10, 15, 20, 30, 50]

OUT = settings.OUT / "step3_cluster_tests"      # every step has its own folder in results/08_snrnaseq
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(settings.SEED)
all_genes, top_genes = helpers.read_gene_lists()
numbers = {}

vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()
counts = raw.X
gene_ids = np.asarray(raw.var_names)
position = {g: i for i, g in enumerate(gene_ids)}
top_positions = [position[g] for g in top_genes if g in position]
disease_of_donor = vcm.obs.drop_duplicates("donor_id").set_index("donor_id")["disease"].astype(str)


def cluster_effects(meta, cluster_column):
    """Mixed model on a table with the columns score, donor_id, disease and the cluster column.

    Returns a table with one row per cluster (not the reference): effect in % and p value, and the reference cluster.
    """
    meta = meta.copy()
    meta["cluster"] = meta[cluster_column].astype(str)
    reference = sorted(meta["cluster"].unique(), key=int)[0]
    formula = f"score ~ C(cluster, Treatment(reference='{reference}')) + C(disease, Treatment(reference='normal'))"
    fit = smf.mixedlm(formula, data=meta, groups=meta["donor_id"]).fit(reml=True)
    rows = []
    for name in fit.params.index:
        if name.startswith("C(cluster"):
            cluster = re.search(r"\[T\.(.+)\]", name).group(1)
            rows.append({"cluster": cluster, "effect_percent": (2 ** fit.params[name] - 1) * 100,
                         "p": fit.pvalues[name]})
    table = pd.DataFrame(rows)
    table["p_adjusted"] = helpers.benjamini_hochberg(table["p"])
    return table, reference, fit


def donor_cluster_table(cluster_labels, score_positions):
    """Pseudobulk per donor and cluster, with the mean log2 CPM of the genes in score_positions as score."""
    obs = vcm.obs[["donor_id"]].copy()
    obs["cluster"] = np.asarray(cluster_labels).astype(str)
    summed, meta = helpers.pseudobulk(counts, obs, ["donor_id", "cluster"])
    meta["score"] = helpers.log2cpm(summed)[:, score_positions].mean(axis=1)
    meta["disease"] = meta["donor_id"].map(disease_of_donor)
    return meta, summed


def paired_tests(meta, reference):
    """Compare every cluster with the reference cluster within the same donors (Wilcoxon signed-rank test).

    Every donor counts once, so the p value depends on the number of donors that have both clusters.
    The effect is the mean difference in log2 CPM as %, with a 95% confidence interval (t distribution over donors).
    """
    scores = meta.pivot(index="donor_id", columns="cluster", values="score")
    rows = []
    for cluster in sorted(scores.columns, key=int):
        if cluster == reference:
            continue
        both = scores[[reference, cluster]].dropna()
        if len(both) < 5:      # too few donors for a test
            continue
        difference = both[cluster] - both[reference]
        interval = stats.ttest_1samp(difference, 0).confidence_interval(0.95)
        rows.append({"cluster": cluster, "donors": len(both), "donors_higher": int((difference > 0).sum()),
                     "effect_percent": (2 ** difference.mean() - 1) * 100,
                     "ci_low": (2 ** interval.low - 1) * 100, "ci_high": (2 ** interval.high - 1) * 100,
                     "p": stats.wilcoxon(difference)[1]})
    table = pd.DataFrame(rows)
    table["p_adjusted"] = helpers.benjamini_hochberg(table["p"])
    return table


def largest_effect(effects):
    best = effects.sort_values("effect_percent", ascending=False).iloc[0]
    return best["effect_percent"]


# ---------------------------------------------------------------- 1. does the score depend on depth per donor?
obs_donor = vcm.obs[["donor_id"]]
summed_donor, meta_donor = helpers.pseudobulk(counts, obs_donor, ["donor_id"], min_nuclei=1)
meta_donor["score"] = helpers.log2cpm(summed_donor)[:, top_positions].mean(axis=1)
rho, p = stats.spearmanr(meta_donor["n_nuclei"], meta_donor["score"])
numbers["donor level"] = {"donors": len(meta_donor), "Spearman rho of score with nuclei per donor": f"{rho:.3f} (p = {p:.2g})"}
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(meta_donor["n_nuclei"], meta_donor["score"], s=12)
ax.set_xscale("log")
ax.set_xlabel("nuclei per donor")
ax.set_ylabel("mean log2(CPM + 1) of the top list")
ax.set_title(f"rho = {rho:.2f}, p = {p:.2g}")
ax.tick_params(labelsize=11); ax.xaxis.label.set_size(12); ax.yaxis.label.set_size(12); ax.title.set_size(13)
fig.tight_layout()
fig.savefig(OUT / "F_donor_depth.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 2. mixed model per cluster
meta, summed = donor_cluster_table(vcm.obs["leiden_final"], top_positions)
effects, reference, fit = cluster_effects(meta, "cluster")
effects.to_csv(OUT / "cluster_effects.csv", index=False)
(OUT / "mixed_model_summary.txt").write_text(fit.summary().as_text())
retained = meta.groupby("cluster")["donor_id"].nunique()
numbers["clusters"] = {"reference cluster": reference, "donors per cluster": retained.to_dict()}
numbers["mixed model"] = {f"cluster {r.cluster}": f"{r.effect_percent:.1f}% (adjusted p = {r.p_adjusted:.2g})" for r in effects.itertuples()}
disease_terms = {n: f"{fit.params[n]:.3f} (p = {fit.pvalues[n]:.2f})" for n in fit.params.index if n.startswith("C(disease")}
numbers["disease terms (log2)"] = disease_terms

# the same comparison within donors; the scores are saved so that the test can be repeated without the atlas
meta[["donor_id", "cluster", "disease", "n_nuclei", "score"]].to_csv(OUT / "donor_cluster_scores.csv", index=False)
paired = paired_tests(meta, reference)
paired.to_csv(OUT / "paired_cluster_tests.csv", index=False)
numbers["paired test over donors"] = {
    f"cluster {r.cluster}": f"{r.effect_percent:.1f}% (95% CI {r.ci_low:.1f} to {r.ci_high:.1f}), higher in {r.donors_higher} of {r.donors} donors, adjusted p = {r.p_adjusted:.2g}"
    for r in paired.itertuples()}

# ---------------------------------------------------------------- 3. target cluster (rule fixed in advance)
candidates = effects[(effects["p_adjusted"] < 0.05) & (effects["effect_percent"] > 0)]
if len(candidates) == 0:
    target = None
    numbers["target cluster"] = {"result": "no cluster has a positive effect with adjusted p < 0.05"}
else:
    target = candidates.sort_values("effect_percent", ascending=False).iloc[0]["cluster"]
    numbers["target cluster"] = {"cluster": target, "effect %": round(effects.set_index("cluster").loc[target, "effect_percent"], 1)}

# ---------------------------------------------------------------- 4. per-gene test, target against reference
if target is not None:
    summed_all, meta_all = helpers.pseudobulk(counts, vcm.obs.assign(cluster=vcm.obs["leiden_final"].astype(str)), ["donor_id", "cluster"])
    cpm = summed_all / summed_all.sum(axis=1, keepdims=True) * 1e6
    # keep genes with at least 10 counts in at least 5 pseudobulks
    keep = [i for i in top_positions if (summed_all[:, i] >= 10).sum() >= 5]
    t_rows = meta_all.index[meta_all["cluster"] == target]
    r_rows = meta_all.index[meta_all["cluster"] == reference]
    t_donor = meta_all.loc[t_rows, "donor_id"].values
    r_donor = meta_all.loc[r_rows, "donor_id"].values
    both = sorted(set(t_donor) & set(r_donor))
    t_cpm = cpm[[t_rows[list(t_donor).index(d)] for d in both]]
    r_cpm = cpm[[r_rows[list(r_donor).index(d)] for d in both]]
    results = []
    for i in keep:
        if np.allclose(t_cpm[:, i], r_cpm[:, i]):
            continue
        p = stats.wilcoxon(t_cpm[:, i], r_cpm[:, i])[1]
        log2fc = np.log2((t_cpm[:, i].mean() + 1) / (r_cpm[:, i].mean() + 1))
        results.append({"gene": gene_ids[i], "log2FC": log2fc, "p": p})
    de = pd.DataFrame(results)
    de["p_adjusted"] = helpers.benjamini_hochberg(de["p"])
    de.sort_values("p_adjusted").to_csv(OUT / f"per_gene_cluster{target}_vs_{reference}.csv", index=False)
    significant = de[de["p_adjusted"] < 0.05]
    numbers["per-gene test"] = {"donors with both clusters": len(both), "genes tested": len(de),
                                "significant": len(significant), "of these higher in target": int((significant["log2FC"] > 0).sum())}

# ---------------------------------------------------------------- 5. random gene sets
observed = largest_effect(effects)
numbers["random gene sets"] = {"top list, largest cluster effect %": round(observed, 1)}
mean_expression = helpers.log2cpm(summed)[:, :].mean(axis=0)
pool = [position[g] for g in all_genes if g in position and position[g] not in set(top_positions)]
decile = pd.qcut(pd.Series(mean_expression).rank(method="first"), 10, labels=False).values
top_per_decile = pd.Series(decile[top_positions]).value_counts()
pool_array = np.array(pool)
random_max, random_target = [], []
for i in range(N_RANDOM_SETS):
    chosen = []
    for d, n in top_per_decile.items():
        in_decile = pool_array[decile[pool_array] == d]
        chosen += list(rng.choice(in_decile, size=min(n, len(in_decile)), replace=False))
    meta_random = meta[["donor_id", "cluster", "disease"]].copy()
    meta_random["score"] = helpers.log2cpm(summed)[:, chosen].mean(axis=1)
    e, _, _ = cluster_effects(meta_random, "cluster")
    random_max.append(largest_effect(e))
    if target is not None:
        random_target.append(e.set_index("cluster").loc[target, "effect_percent"])
random_max = np.array(random_max)
numbers["random gene sets"].update({
    "random sets": len(random_max), "median largest effect %": round(np.median(random_max), 1),
    "95th percentile %": round(np.percentile(random_max, 95), 1),
    "empirical p (largest effect)": round((1 + (random_max >= observed).sum()) / (1 + len(random_max)), 4)})
if target is not None:
    observed_target = effects.set_index("cluster").loc[target, "effect_percent"]
    random_target = np.array(random_target)
    numbers["random gene sets"]["median effect in the target cluster %"] = round(np.median(random_target), 1)
    numbers["random gene sets"]["empirical p (target cluster)"] = round((1 + (random_target >= observed_target).sum()) / (1 + len(random_target)), 4)
pd.DataFrame({"largest_effect_percent": random_max}).to_csv(OUT / "random_gene_sets.csv", index=False)
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(random_max, bins=30, color="lightgrey")
ax.axvline(observed, color="red")
ax.set_xlabel("largest cluster effect (%)")
ax.set_ylabel("number of random gene sets")
ax.tick_params(labelsize=11); ax.xaxis.label.set_size(12); ax.yaxis.label.set_size(12)
fig.tight_layout()
fig.savefig(OUT / "F_random_gene_sets.pdf")
plt.close(fig)

# cluster overview: UMAP of the clusters, and the effect of every cluster against the random gene sets
fig, (ax_umap, ax_bar) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1.2, 1]})
# cluster numbers on the UMAP: large, bold, white outline, so they can be read on dark clusters
sc.pl.umap(vcm, color="leiden_final", ax=ax_umap, show=False, legend_loc="on data", legend_fontsize=14, legend_fontweight="bold",
           legend_fontoutline=3, title="Cardiomyocyte clusters", frameon=False)
ax_umap.title.set_fontsize(14)
shown = pd.concat([pd.DataFrame({"cluster": [reference], "effect_percent": [0.0]}), effects[["cluster", "effect_percent"]]]).sort_values("cluster", key=lambda c: c.astype(int))
ax_bar.axhspan(np.percentile(random_max, 2.5), np.percentile(random_max, 97.5), color="lightgrey", label="random gene sets: 2.5th-97.5th percentile")
ax_bar.axhline(np.median(random_max), color="grey", linestyle="--", label="random gene sets: median")
ax_bar.bar(shown["cluster"], shown["effect_percent"], color=["tab:red" if c == str(target) else "steelblue" for c in shown["cluster"]])
ax_bar.set_xlabel(f"cluster (reference = {reference})", fontsize=12)
ax_bar.set_ylabel("score difference to reference (%)", fontsize=12)
ax_bar.set_title("Top-2,000 list, effect per cluster", fontsize=14)
ax_bar.tick_params(labelsize=11)
ax_bar.set_ylim(min(0, shown["effect_percent"].min() * 1.2), max(np.percentile(random_max, 97.5), shown["effect_percent"].max()) * 1.35)   # room for the legend above the band
ax_bar.legend(fontsize=10, loc="upper left", frameon=False)
fig.tight_layout()
fig.savefig(OUT / "F_clusters.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 6. cluster again with other numbers of neighbours
robust_rows = []
for n_neighbours in NEIGHBOURS_TO_TRY:
    sc.pp.neighbors(vcm, n_neighbors=n_neighbours, n_pcs=20, random_state=settings.SEED)
    sc.tl.leiden(vcm, resolution=0.3, key_added="leiden_alt", flavor="igraph", n_iterations=2, directed=False, random_state=settings.SEED)
    ari = adjusted_rand_score(vcm.obs["leiden_final"], vcm.obs["leiden_alt"])
    overlap = pd.crosstab(vcm.obs["leiden_final"].astype(str), vcm.obs["leiden_alt"].astype(str), normalize="index")
    meta_alt, _ = donor_cluster_table(vcm.obs["leiden_alt"], top_positions)
    effects_alt, reference_alt, _ = cluster_effects(meta_alt, "cluster")
    for cluster in overlap.index:
        match = overlap.loc[cluster].idxmax()
        row = effects_alt[effects_alt["cluster"] == match]
        effect = 0.0 if match == reference_alt else (row["effect_percent"].iloc[0] if len(row) else np.nan)
        p = np.nan if match == reference_alt or len(row) == 0 else row["p"].iloc[0]
        robust_rows.append({"n_neighbors": n_neighbours, "ARI": ari, "cluster": cluster, "matched_cluster": match,
                            "overlap": overlap.loc[cluster, match], "effect_percent": effect, "p": p})
robust = pd.DataFrame(robust_rows)
robust.to_csv(OUT / "reclustering.csv", index=False)
if target is not None:
    r = robust[robust["cluster"] == target]
    numbers["re-clustering"] = {"runs": len(r), "runs with positive effect and p < 0.05": int(((r["effect_percent"] > 0) & (r["p"] < 0.05)).sum()),
                                "effect range %": f"{r['effect_percent'].min():.1f} to {r['effect_percent'].max():.1f}"}

helpers.write_numbers(OUT / "numbers_step3.md", "Cluster tests", numbers)
print("done, see", OUT)
