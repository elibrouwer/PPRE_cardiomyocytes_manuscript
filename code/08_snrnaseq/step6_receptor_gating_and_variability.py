"""Step 6: (A) does the PPRE score matter more when the PPAR/RXR receptor is present?
          (B) which high-PPRE genes are constitutive and which switch between cardiomyocyte states?

A. Receptor gating. Every cardiomyocyte nucleus is put in a group by its receptors:
     PPARA+/RXR+, PPARD+/RXR+, PPARG+/RXR+  (receptor detected, and at least one RXR detected)
     PPAR-/RXR-                              (none of the three PPARs and none of the RXRs detected)
   Negative nuclei are drawn to have the same total counts (depth) as the positive nuclei of the same donor,
   because a detected receptor gene also means a deeper nucleus. Per donor and group the counts are summed.
   Per donor I regress log2 CPM on the PPRE score (adjusted for expression level, promoter length and GC)
   in the positive pseudobulk and in the negative pseudobulk. The difference of the two slopes is the gating
   effect; it is tested over donors (t test and sign-flip permutation). Detection (count > 0) is sparse in snRNA-seq,
   so "negative" means "not detected", not "not expressed". Two checks address this: (1) a dose-response row (receptor with
   at least 2 counts), which should show a larger effect than 1+ count if the gating is real; (2) placebo gates, the same
   split made on genes with a similar detection rate that are not PPAR/RXR; the observed slope difference is ranked
   against these (p_placebo), which removes anything caused by the detection split itself (depth, composition).

B. Constitutive or switch. For the top genes by PPRE score: variance of log-normalised expression within donor
   (donor means removed) in excess of the trend of variance on mean (lowess), and the share of that variance
   that lies between cardiomyocyte states (eta squared, within donor). Constitutive = lowest third on both,
   dynamic switch = highest third on both. The 50 best dynamic genes are the shortlist for the MERSCOPE panel.

Numbers for the text go to numbers_step6.md, tables to step6_*.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
from patsy import dmatrix
from scipy import sparse, stats
from statsmodels.nonparametric.smoothers_lowess import lowess

import helpers
import settings

N_PERMUTATIONS = 2000
N_PLACEBO = int(__import__("os").environ.get("SNRNA_N_PLACEBO", 50))   # placebo gate genes per receptor
TOP_FRACTION = 0.10
DETECT_MIN = int(__import__("os").environ.get("SNRNA_DETECT_MIN", 0))   # detected = more than this many counts (0 on real data; higher only for the fake data)
MIN_NUCLEI_GATING = int(__import__("os").environ.get("SNRNA_MIN_NUCLEI_GATING", 30))   # per donor and group
OUT = settings.OUT / "step6_receptor_gating_and_variability"      # every step has its own folder in results/08_snrnaseq
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(settings.SEED)

# ---------------------------------------------------------------- data
vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()
counts = sparse.csr_matrix(raw.X)
gene_ids = np.asarray(raw.var_names)
symbols = raw.var["feature_name"].astype(str).values if "feature_name" in raw.var else gene_ids
obs = vcm.obs[["donor_id", "cell_states"]].astype(str).reset_index(drop=True)
donor = obs["donor_id"].values
state = obs["cell_states"].values
depth = np.asarray(counts.sum(axis=1)).ravel()

table = pd.read_csv(settings.SCORE_TABLE).drop_duplicates("ENSEMBL").set_index("ENSEMBL")

# genes: expressed (>= 1 CPM in 20% of donor pseudobulks) and in the score table
summed, _ = helpers.pseudobulk(counts, obs, ["donor_id"])
cpm = summed / summed.sum(axis=1, keepdims=True) * 1e6
keep = ((cpm >= 1).mean(axis=0) >= 0.20) & np.isin(gene_ids, table.index)
genes = gene_ids[keep]
gene_pos = np.where(keep)[0]
print(len(genes), "expressed genes with a PPRE score;", counts.shape[0], "nuclei")


def zscore(x):
    return (x - x.mean()) / x.std()


score = table.loc[genes, "PPRE_score_percentile"].values.astype(float)
log_len = zscore(np.log(table.loc[genes, "promoter_length"].values.astype(float)))
gc = zscore(table.loc[genes, "promoter_gc"].values.astype(float))
mean_expr = helpers.log2cpm(summed)[:, keep].mean(axis=0)
spline = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": mean_expr}))
q, _ = np.linalg.qr(np.hstack([np.ones((len(genes), 1)), spline, log_len[:, None], gc[:, None]]))
r_score = score - q @ (q.T @ score)            # score with expression, length and GC removed


def adj_slope(y):
    """Slope of y on the PPRE score (per 10 percentile points) after removing the covariates."""
    return float((r_score @ y) / (r_score @ r_score) * 10)


# ---------------------------------------------------------------- A. receptor gating
def find(symbol):
    hit = np.where(symbols == symbol)[0]
    return hit[0] if len(hit) else None


ppars = {s: find(s) for s in ["PPARA", "PPARD", "PPARG"]}
rxrs = [find(s) for s in ["RXRA", "RXRB", "RXRG"]]
if any(v is None for v in ppars.values()) or any(v is None for v in rxrs):
    raise SystemExit("PPARA/PPARD/PPARG/RXRA/RXRB/RXRG not all found in the atlas (feature_name)")
detected = lambda i: np.asarray(counts[:, i].todense()).ravel() > DETECT_MIN
rxr_pos = np.any([detected(i) for i in rxrs], axis=0)
ppar_det = {s: detected(i) for s, i in ppars.items()}
neg = ~np.any(list(ppar_det.values()), axis=0) & ~rxr_pos
print("nuclei: PPAR-/RXR-", int(neg.sum()), {s: int((d & rxr_pos).sum()) for s, d in ppar_det.items()})

bins = pd.qcut(depth, 10, labels=False, duplicates="drop")


def depth_matched(is_pos):
    """Indices of positive nuclei and of negative nuclei with the same donor and depth decile, equal numbers."""
    frame = pd.DataFrame({"i": np.arange(len(depth)), "d": donor, "b": bins, "pos": is_pos, "neg": neg})
    pos_keep, neg_keep = [], []
    for _, g in frame.groupby(["d", "b"]):
        p, n = g.loc[g.pos, "i"].values, g.loc[g.neg, "i"].values
        k = min(len(p), len(n))
        if k:
            pos_keep += list(rng.choice(p, k, replace=False))
            neg_keep += list(rng.choice(n, k, replace=False))
    return np.array(pos_keep), np.array(neg_keep)


def donor_slopes(idx):
    """Per donor: slope of log2 CPM of the pseudobulk of these nuclei on the adjusted PPRE score."""
    sub = counts[idx]
    meta = pd.DataFrame({"donor_id": donor[idx]})
    s, m = helpers.pseudobulk(sub, meta, ["donor_id"], min_nuclei=MIN_NUCLEI_GATING)
    L = helpers.log2cpm(s)[:, keep]
    return dict(zip(m["donor_id"], [adj_slope(row) for row in L]))


def gate_rows(label, mask):
    """Per-donor slope of the positive group, the depth-matched negative group and their difference."""
    p_idx, n_idx = depth_matched(mask)
    if len(p_idx) == 0:
        return []
    sp, sn = donor_slopes(p_idx), donor_slopes(n_idx)
    return [{"group": label, "donor_id": d, "slope_pos": sp[d], "slope_neg": sn[d], "slope_diff": sp[d] - sn[d]}
            for d in sorted(set(sp) & set(sn))]


rows = []
for name, i in ppars.items():
    rows += gate_rows(f"{name}+/RXR+", ppar_det[name] & rxr_pos)
    # dose response: nuclei with at least 2 counts of the receptor (a graded check on the sparse yes/no detection)
    high = np.asarray(counts[:, i].todense()).ravel() >= DETECT_MIN + 2
    rows += gate_rows(f"{name}>=2 counts/RXR+", high & rxr_pos)

# placebo gates: genes with a similar detection rate that are not PPAR/RXR. If the receptor split itself (depth, cell
# composition) produces a slope difference, the placebo genes produce it as well; the receptor is only special if it stands out.
det_rate = np.asarray((counts > DETECT_MIN).mean(axis=0)).ravel()
receptor_idx = set(ppars.values()) | set(rxrs)
placebo_rows = []
for name, i in ppars.items():
    pool = [g for g in np.where(np.abs(det_rate - det_rate[i]) <= 0.2 * det_rate[i])[0] if g not in receptor_idx]
    for g in rng.choice(pool, min(N_PLACEBO, len(pool)), replace=False) if len(pool) else []:
        r = gate_rows(f"placebo for {name}", detected(g) & rxr_pos)
        if len(r) >= 3:
            placebo_rows.append({"receptor": name, "gene": symbols[g], "mean_diff": float(np.mean([x["slope_diff"] for x in r]))})
placebo = pd.DataFrame(placebo_rows, columns=["receptor", "gene", "mean_diff"])
placebo.to_csv(OUT / "step6_gating_placebo.csv", index=False)
per_donor = pd.DataFrame(rows, columns=["group", "donor_id", "slope_pos", "slope_neg", "slope_diff"])
if per_donor.empty:
    print("WARNING: no donor has enough positive and negative nuclei; part A gives no result (lower SNRNA_MIN_NUCLEI_GATING?)")
per_donor.to_csv(OUT / "step6_gating_per_donor.csv", index=False)

summary = []
for g, f in per_donor.groupby("group"):
    x = f["slope_diff"].values
    if len(x) < 3:
        continue
    t = x.mean() / (x.std(ddof=1) / np.sqrt(len(x)))
    flips = rng.choice([-1.0, 1.0], (N_PERMUTATIONS, len(x)))
    perm_t = ((flips * x).mean(axis=1)) / ((flips * x).std(axis=1, ddof=1) / np.sqrt(len(x)) + 1e-12)
    summary.append({"group": g, "n_donors": len(x), "mean_slope_pos": f["slope_pos"].mean(), "mean_slope_neg": f["slope_neg"].mean(),
                    "mean_diff": x.mean(), "t": t, "p_t": 2 * stats.t.sf(abs(t), len(x) - 1),
                    "p_perm": (1 + (abs(perm_t) >= abs(t)).sum()) / (1 + N_PERMUTATIONS)})
summary = pd.DataFrame(summary)
if len(summary):
    def placebo_p(group):
        pl = placebo.loc[placebo["receptor"] == group.split("+")[0].split(">")[0], "mean_diff"].values
        obs_diff = summary.loc[summary["group"] == group, "mean_diff"].iloc[0]
        return (1 + (np.abs(pl) >= abs(obs_diff)).sum()) / (1 + len(pl)) if len(pl) else np.nan
    summary["n_placebo"] = [int((placebo["receptor"] == g.split("+")[0].split(">")[0]).sum()) for g in summary["group"]]
    summary["p_placebo"] = [placebo_p(g) for g in summary["group"]]
    summary["p_BH"] = helpers.benjamini_hochberg(summary["p_t"].values)
summary.to_csv(OUT / "step6_gating_summary.csv", index=False)
print(summary.round(4).to_string())

# ---------------------------------------------------------------- B. constitutive vs dynamic switch
X = counts[:, gene_pos].tocsr().astype(np.float64)
X = sparse.diags(1e4 / np.maximum(depth, 1)) @ X
X.data = np.log1p(X.data)                              # log-normalised, nuclei x genes
n = X.shape[0]


def group_sums(labels):
    codes, inv = np.unique(labels, return_inverse=True)
    M = sparse.csr_matrix((np.ones(n), (inv, np.arange(n))), shape=(len(codes), n))
    return M, np.asarray(M.sum(axis=1)).ravel()


Md, nd = group_sums(donor)
Mds, nds = group_sums(np.char.add(np.char.add(donor.astype(str), "|"), state.astype(str)))
sum_x = np.asarray(X.sum(axis=0)).ravel()
sum_x2 = np.asarray(X.multiply(X).sum(axis=0)).ravel()
sum_d = Md @ X                                          # donors x genes
sum_ds = Mds @ X
ss_within_donor = sum_x2 - np.asarray(((sum_d.toarray() ** 2) / nd[:, None]).sum(axis=0)).ravel()
# donor of every donor x state group, for the between-state part
ds_labels = np.unique(np.char.add(np.char.add(donor.astype(str), "|"), state.astype(str)))
ds_donor = np.array([s.split("|")[0] for s in ds_labels])
d_codes = np.unique(donor)
d_index = {d: i for i, d in enumerate(d_codes)}
mean_d = sum_d.toarray() / nd[:, None]
mean_ds = sum_ds.toarray() / nds[:, None]
ss_between_state = (nds[:, None] * (mean_ds - mean_d[[d_index[d] for d in ds_donor]]) ** 2).sum(axis=0)
eta2 = ss_between_state / np.maximum(ss_within_donor, 1e-12)
variance = ss_within_donor / (n - len(d_codes))
mean_x = sum_x / n
trend = lowess(variance, mean_x, frac=0.3, return_sorted=False)
excess = variance - trend

var_table = pd.DataFrame({"ENSEMBL": genes, "SYMBOL": symbols[gene_pos], "PPRE_score": score, "mean_logexpr": mean_x,
                          "variance_within_donor": variance, "excess_variance": excess, "between_state_eta2": eta2})
var_table.to_csv(OUT / "step6_variability_all_genes.csv", index=False)

# does the score predict variability at all (adjusted for expression, length, GC)?
slope_excess = adj_slope(zscore(excess)) / 10
slope_eta = adj_slope(zscore(eta2)) / 10

top = var_table[var_table["PPRE_score"] >= np.quantile(score, 1 - TOP_FRACTION)].copy()
lo_e, hi_e = np.quantile(top["excess_variance"], [1 / 3, 2 / 3])
lo_b, hi_b = np.quantile(top["between_state_eta2"], [1 / 3, 2 / 3])
top["class"] = "intermediate"
top.loc[(top["excess_variance"] <= lo_e) & (top["between_state_eta2"] <= lo_b), "class"] = "constitutive"
top.loc[(top["excess_variance"] >= hi_e) & (top["between_state_eta2"] >= hi_b), "class"] = "dynamic_switch"
top.sort_values("between_state_eta2", ascending=False).to_csv(OUT / "step6_highPPRE_constitutive_vs_dynamic.csv", index=False)
shortlist = top[top["class"] == "dynamic_switch"].sort_values("between_state_eta2", ascending=False).head(50)
shortlist.to_csv(OUT / "step6_MERSCOPE_dynamic_shortlist_top50.csv", index=False)

# ---------------------------------------------------------------- numbers for the text
numbers = {"Receptor gating (A)": {"nuclei PPAR-/RXR-": int(neg.sum()),
                                   **{f"nuclei {s}+/RXR+": int((d & rxr_pos).sum()) for s, d in ppar_det.items()}}}
for _, r in summary.iterrows():
    numbers["Receptor gating (A)"][r["group"]] = (f"slope difference {r['mean_diff']:.3f} log2CPM per 10 percentile points "
                                                  f"(positive {r['mean_slope_pos']:.3f}, negative {r['mean_slope_neg']:.3f}), "
                                                  f"{int(r['n_donors'])} donors, t {r['t']:.2f}, p {r['p_t']:.3g}, permutation p {r['p_perm']:.3g}, BH {r['p_BH']:.3g}, "
                                                  f"placebo-gate p {r['p_placebo']:.3g} ({int(r['n_placebo'])} placebo genes)")
numbers["Variability (B)"] = {"genes in the high-PPRE set": len(top), "class counts": top["class"].value_counts().to_dict(),
                              "adjusted slope of excess variance on the score (per SD of the variance)": f"{slope_excess:.4f} per percentile point",
                              "adjusted slope of between-state share on the score": f"{slope_eta:.4f} per percentile point",
                              "shortlist": ", ".join(shortlist["SYMBOL"].tolist())}
helpers.write_numbers(OUT / "numbers_step6.md", "Step 6: receptor gating and constitutive vs dynamic genes", numbers)
print("done")
