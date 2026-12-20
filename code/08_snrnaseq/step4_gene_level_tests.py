"""Step 4: does the PPRE score of a gene predict how that gene changes between cardiomyocyte groups?

For every contrast (disease against normal, each cell state against the other states, cluster 5
against cluster 0) I do this:
  1. Per gene, calculate a t value for the difference between the two groups (donor-level pseudobulk).
  2. Regress these t values on the PPRE score of the genes. The slope tells whether genes with a
     higher score go up (or down) more. I correct for how strongly the gene is expressed and for
     promoter length and GC content, because they are related to the score.
  3. p value: shuffle the donors (flip the sign of paired differences, or shuffle the disease labels)
     and calculate the slope again. This is repeated N_PERMUTATIONS times.
  4. Compare the slope with the slopes of 500 control scores. Control scores are made in the same way as
     the PPRE score, but from 42 random motifs of other transcription factors.
Numbers for the text are written to numbers_step4.md.
"""
import numpy as np
import pandas as pd
import scanpy as sc
from patsy import dmatrix

import helpers
import settings

N_PERMUTATIONS = 1000
MIN_DONORS = 5
MIN_DETECTED = 0.20     # a gene must have at least 1 CPM in 20% of the pseudobulks

OUT = settings.OUT / "step4_gene_level_tests"      # every step has its own folder in results/08_snrnaseq
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(settings.SEED)

# ---------------------------------------------------------------- data
vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()
counts = raw.X
gene_ids = np.asarray(raw.var_names)
obs = vcm.obs[["donor_id", "disease", "cell_states", "leiden_final"]].astype(str)

table = pd.read_csv(settings.SCORE_TABLE).drop_duplicates("ENSEMBL").set_index("ENSEMBL")
control_counts = pd.read_csv(settings.CONTROL_COUNTS).set_index("ENSEMBL")

# expressed genes that have a PPRE score and control scores
summed, meta_all = helpers.pseudobulk(counts, obs, ["donor_id", "disease"])
cpm = summed / summed.sum(axis=1, keepdims=True) * 1e6
expressed = (cpm >= 1).mean(axis=0) >= MIN_DETECTED
keep = expressed & np.isin(gene_ids, table.index) & np.isin(gene_ids, control_counts.index)
genes = gene_ids[keep]
print(len(genes), "expressed genes with a score")


def zscore(x):
    return (x - x.mean()) / x.std()


# ---------------------------------------------------------------- the scores
ppre_score = table.loc[genes, "PPRE_score_percentile"].values.astype(float)
log_length = zscore(np.log(table.loc[genes, "promoter_length"].values.astype(float)))
gc = zscore(table.loc[genes, "promoter_gc"].values.astype(float))
mean_expression = helpers.log2cpm(summed)[:, keep].mean(axis=0)

# control scores: percentile of the number of sites within groups of the same promoter length and GC
groups = table.reindex(control_counts.index)[["length_bin", "gc_tertile"]]   # a few control genes are not in the score table
control_scores = {}
for column in [c for c in control_counts.columns if c.startswith("n_")]:
    s = control_counts[column].groupby([groups["length_bin"], groups["gc_tertile"]]).rank(pct=True) * 100
    control_scores[column] = s.reindex(genes).values
control_matrix = np.array([zscore(np.nan_to_num(v, nan=np.nanmean(v))) for v in control_scores.values()])
print(len(control_scores), "control scores")


def make_slope_function(covariates):
    """Returns a function that gives the slope of t on a score after removing the covariates.

    Each score row is standardised and its covariate part removed first; the slope of the t values on this
    remainder is the same as the slope in a regression that includes the covariates.
    """
    q, _ = np.linalg.qr(covariates)

    def remainder(scores):
        return scores - (scores @ q) @ q.T        # scores has one score per row

    def slope(t, scores):
        r = remainder(np.atleast_2d(scores))
        return (r @ t) / (r * r).sum(axis=1)
    return slope


spline = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": mean_expression}))
ones = np.ones((len(genes), 1))
slope_adjusted = make_slope_function(np.hstack([ones, spline, log_length[:, None], gc[:, None]]))
slope_expression_only = make_slope_function(np.hstack([ones, spline]))
z_ppre = zscore(ppre_score)

# ---------------------------------------------------------------- the contrasts
# each contrast gives: t value per gene, number of donors, and a function that makes a t vector for shuffled donors


def paired_contrast(L, meta, group_a, group_b):
    """Difference between two groups within the same donor (paired t test per gene)."""
    donors = sorted(set(meta.loc[meta["group"] == group_a, "donor_id"]) & set(meta.loc[meta["group"] == group_b, "donor_id"]))
    if len(donors) < MIN_DONORS:
        return None
    first = lambda d, g: np.where((meta["donor_id"] == d) & (meta["group"] == g))[0][0]
    diff = np.array([L[first(d, group_a)] - L[first(d, group_b)] for d in donors])

    def t_value(d):
        return d.mean(axis=0) / (d.std(axis=0, ddof=1) / np.sqrt(len(d)) + 1e-12)
    # shuffling = giving every donor a random sign
    return t_value(diff), len(donors), lambda: t_value(diff * rng.choice([-1.0, 1.0], len(donors))[:, None])


def disease_contrast(L, meta, level):
    """Disease level against normal; log number of nuclei is a covariate."""
    use = meta["disease"].isin([level, "normal"]).values
    if (meta["disease"][use] == level).sum() < 3:
        return None
    is_disease = (meta["disease"][use] == level).values.astype(float)
    depth = np.log10(meta["n_nuclei"][use].values)
    Y = L[use]

    def t_value(indicator):
        X = np.column_stack([np.ones(len(indicator)), indicator, depth - depth.mean()])
        xtx_inv = np.linalg.inv(X.T @ X)
        beta = xtx_inv @ X.T @ Y
        sigma2 = ((Y - X @ beta) ** 2).sum(axis=0) / (len(indicator) - 3)
        return beta[1] / np.sqrt(xtx_inv[1, 1] * sigma2 + 1e-12)
    return t_value(is_disease), int(use.sum()), lambda: t_value(rng.permutation(is_disease))


contrasts = {}

for level in sorted(set(meta_all["disease"]) - {"normal"}):
    result = disease_contrast(helpers.log2cpm(summed)[:, keep], meta_all, level)
    if result is not None:
        contrasts[f"disease: {level} vs normal"] = result

for state in sorted(obs["cell_states"].unique()):
    labels = obs.assign(group=np.where(obs["cell_states"] == state, "state", "rest"))
    s, m = helpers.pseudobulk(counts, labels, ["donor_id", "group"])
    result = paired_contrast(helpers.log2cpm(s)[:, keep], m, "state", "rest")
    if result is not None:
        contrasts[f"state: {state} vs other states"] = result

labels = obs.assign(group=obs["leiden_final"])
s, m = helpers.pseudobulk(counts, labels, ["donor_id", "group"])
result = paired_contrast(helpers.log2cpm(s)[:, keep], m, "5", "0")
if result is not None:
    contrasts["cluster: 5 vs 0"] = result

# ---------------------------------------------------------------- slopes, permutation p values, controls
rows = []
for name, (t, n_donors, shuffle) in contrasts.items():
    t = np.nan_to_num(t)
    observed = slope_adjusted(t, z_ppre)[0]
    null = np.array([slope_adjusted(np.nan_to_num(shuffle()), z_ppre)[0] for _ in range(N_PERMUTATIONS)])
    control_slopes = slope_adjusted(t, control_matrix)
    rows.append({
        "contrast": name, "n_donors": n_donors, "n_genes": len(genes),
        "slope_PPRE": observed,
        "slope_PPRE_expression_only": slope_expression_only(t, z_ppre)[0],
        "permutation_p": (1 + (np.abs(null) >= abs(observed)).sum()) / (1 + N_PERMUTATIONS),
        "slope_promoter_GC": slope_expression_only(t, gc)[0],
        "slope_promoter_length": slope_expression_only(t, log_length)[0],
        "controls_mean": control_slopes.mean(), "controls_sd": control_slopes.std(ddof=1),
        "z_vs_controls": (observed - control_slopes.mean()) / control_slopes.std(ddof=1),
        # p value from the control scores: how often is a control further from the control mean than the PPRE score?
        "rank_p_vs_controls": (1 + (np.abs(control_slopes - control_slopes.mean()) >= abs(observed - control_slopes.mean())).sum()) / (1 + len(control_slopes)),
    })
    print(f"{name}: slope {observed:.3f}, z against controls {rows[-1]['z_vs_controls']:.1f}")

result = pd.DataFrame(rows)
result["permutation_p_BH"] = helpers.benjamini_hochberg(result["permutation_p"])
result.to_csv(OUT / "gene_level_slopes.csv", index=False)

# ---------------------------------------------------------------- numbers for the text
within = result[result["z_vs_controls"].abs() <= 2]
numbers = {
    "set-up": {"genes": len(genes), "contrasts": len(result), "control scores": len(control_matrix), "permutations": N_PERMUTATIONS},
    "contrasts within the control spread (|z| <= 2)": {"count": f"{len(within)} of {len(result)}"},
    "contrasts": {r.contrast: f"slope {r.slope_PPRE:.3f}, controls {r.controls_mean:.3f} +- {r.controls_sd:.3f}, z = {r.z_vs_controls:.1f}, rank p = {r.rank_p_vs_controls:.3f}"
                  for r in result.itertuples()},
}
helpers.write_numbers(OUT / "numbers_step4.md", "Gene-level tests", numbers)
print("done, see", OUT)
