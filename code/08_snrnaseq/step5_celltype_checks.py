"""Step 5: is the high score in adipocytes real, or caused by depth and the small number of nuclei?

In the atlas the score of the top candidate genes is highest in adipocytes (only about 2,600 nuclei).
Three checks:
  1. Random gene sets: score 100 random gene sets with the same expression as the top list in
     every cell type. Does the top list stand out from them in adipocytes more than in other cell types?
  2. Depth: fit score ~ log(n_counts) over all nuclei and look at the median remainder per cell type.
     Also the slope of the score on depth inside every cell type.
  3. Donors: take the mean score per donor and cell type, only donors with at least 20 nuclei of that
     cell type. Does the order of the cell types stay the same? Adipocyte against cardiomyocyte in the same donor.
     As a check for ambient RNA, the table also has the expression of MYH7 and TNNT2 (cardiomyocyte genes) per cell type.

The score here is the plain mean of log-normalised expression of the genes (no control genes), so that
the top list and the random sets are scored in exactly the same way.
To keep it fast I use at most 20,000 random nuclei per cell type; rare cell types (adipocytes) are used completely.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats

import helpers
import settings

N_RANDOM_SETS = 100
MAX_NUCLEI_PER_TYPE = 20000
MIN_NUCLEI_PER_DONOR = 20
CHUNK = 50000
ADIPOCYTE = "adipocyte"

OUT = settings.OUT / "step5_celltype_checks"      # every step has its own folder in results/08_snrnaseq
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(settings.SEED)
_, top_genes = helpers.read_gene_lists()

atlas = sc.read_h5ad(settings.ATLAS, backed="r")
obs = atlas.obs[["cell_type", "donor_id", "n_counts"]].copy()
obs["cell_type"] = obs["cell_type"].astype(str)
gene_ids = np.asarray(atlas.var_names)
position = {g: i for i, g in enumerate(gene_ids)}
top_positions = [position[g] for g in top_genes if g in position]
X = atlas.X
n_cells, n_genes = X.shape


def get_rows(start, stop):
    block = X[start:stop]
    return block.tocsr() if sparse.issparse(block) else np.asarray(block)


# ---------------------------------------------------------------- choose the nuclei to use
use = np.zeros(n_cells, dtype=bool)
for cell_type, index in obs.groupby("cell_type").indices.items():
    chosen = index if len(index) <= MAX_NUCLEI_PER_TYPE else rng.choice(index, MAX_NUCLEI_PER_TYPE, replace=False)
    use[chosen] = True
print(use.sum(), "nuclei used")

# ---------------------------------------------------------------- random gene sets with the same expression as the top list
totals = np.zeros(n_genes)
for start in range(0, n_cells, CHUNK):
    totals += np.asarray(get_rows(start, start + CHUNK).sum(axis=0)).ravel()
decile = pd.qcut(pd.Series(totals / n_cells).rank(method="first"), 10, labels=False).values
top_per_decile = pd.Series(decile[top_positions]).value_counts()
others = np.setdiff1d(np.arange(n_genes), top_positions)
sets = []
for _ in range(N_RANDOM_SETS):
    chosen = []
    for d, n in top_per_decile.items():
        in_decile = others[decile[others] == d]
        chosen += list(rng.choice(in_decile, size=min(n, len(in_decile)), replace=False))
    sets.append(chosen)

myh7_tnnt2 = helpers.symbols_to_ids(atlas.var, ["MYH7", "TNNT2"])
cm_markers = [position[g] for g in myh7_tnnt2]

# ---------------------------------------------------------------- one pass over the atlas
selected = np.where(use)[0]
top_score = np.zeros(len(selected))
random_scores = np.zeros((len(selected), N_RANDOM_SETS), dtype=np.float32)
marker_score = np.zeros(len(selected))
filled = 0
for start in range(0, n_cells, CHUNK):
    in_chunk = selected[(selected >= start) & (selected < start + CHUNK)] - start
    if len(in_chunk) == 0:
        continue
    rows = get_rows(start, start + CHUNK)[in_chunk]
    n = len(in_chunk)
    top_score[filled:filled + n] = np.asarray(rows[:, top_positions].mean(axis=1)).ravel()
    for j, chosen in enumerate(sets):
        random_scores[filled:filled + n, j] = np.asarray(rows[:, chosen].mean(axis=1)).ravel()
    if cm_markers:
        marker_score[filled:filled + n] = np.asarray(rows[:, cm_markers].mean(axis=1)).ravel()
    filled += n
atlas.file.close()

data = obs.iloc[selected].copy()
data["top_score"] = top_score
data["marker_score"] = marker_score
data["log_depth"] = np.log1p(data["n_counts"].values)

# ---------------------------------------------------------------- check 1: random gene sets per cell type
rows = []
for cell_type, index in data.groupby("cell_type").indices.items():
    list_median = np.median(top_score[index])
    random_medians = np.median(random_scores[index], axis=0)
    rows.append({"cell_type": cell_type, "n_nuclei_used": len(index), "list_median": list_median,
                 "random_mean": random_medians.mean(), "random_sd": random_medians.std(ddof=1),
                 "excess_over_random": list_median - random_medians.mean(),
                 "z": (list_median - random_medians.mean()) / random_medians.std(ddof=1)})
check1 = pd.DataFrame(rows).sort_values("excess_over_random", ascending=False)

# ---------------------------------------------------------------- check 2: depth
slope, intercept = np.polyfit(data["log_depth"], data["top_score"], 1)
data["remainder"] = data["top_score"] - (slope * data["log_depth"] + intercept)
depth_rows = []
for cell_type, group in data.groupby("cell_type"):
    within = stats.spearmanr(group["log_depth"], group["top_score"])[0] if len(group) > 10 else np.nan
    depth_rows.append({"cell_type": cell_type, "median_depth": group["n_counts"].median(),
                       "median_score": group["top_score"].median(), "median_remainder_after_depth": group["remainder"].median(),
                       "spearman_score_vs_depth_within_type": within})
check2 = pd.DataFrame(depth_rows).sort_values("median_remainder_after_depth", ascending=False)

# ---------------------------------------------------------------- check 3: donor level
per_donor = data.groupby(["donor_id", "cell_type"]).agg(n=("top_score", "size"), score=("top_score", "mean"), marker=("marker_score", "mean")).reset_index()
per_donor = per_donor[per_donor["n"] >= MIN_NUCLEI_PER_DONOR]
check3 = per_donor.groupby("cell_type").agg(donors=("donor_id", "nunique"), median_donor_score=("score", "median"),
                                           median_CM_marker_expression=("marker", "median")).sort_values("median_donor_score", ascending=False)
paired = {}
if ADIPOCYTE in per_donor["cell_type"].values and settings.CM_LABEL in per_donor["cell_type"].values:
    wide = per_donor.pivot(index="donor_id", columns="cell_type", values="score").dropna(subset=[ADIPOCYTE, settings.CM_LABEL])
    if len(wide) >= 5:
        paired = {"donors with both": len(wide), "adipocyte higher in": f"{int((wide[ADIPOCYTE] > wide[settings.CM_LABEL]).sum())} donors",
                  "Wilcoxon p": f"{stats.wilcoxon(wide[ADIPOCYTE], wide[settings.CM_LABEL])[1]:.3g}"}

check1.to_csv(OUT / "celltype_check1_random_sets.csv", index=False)
check2.to_csv(OUT / "celltype_check2_depth.csv", index=False)
check3.to_csv(OUT / "celltype_check3_donor_level.csv")

fig, ax = plt.subplots(figsize=(6, 4))
order = check1.sort_values("excess_over_random")
ax.barh(order["cell_type"], order["excess_over_random"], xerr=order["random_sd"], color="steelblue")
ax.axvline(0, color="grey")
ax.set_xlabel("median score of top list minus median of 100 random sets")
fig.tight_layout()
fig.savefig(OUT / "F_celltype_check1.pdf")
plt.close(fig)

fmt = lambda df, cols: {r.cell_type: ", ".join(f"{c} = {getattr(r, c):.3g}" for c in cols) for r in df.itertuples()}
helpers.write_numbers(OUT / "numbers_step5.md", "Cell-type checks", {
    "1. top list against random gene sets": fmt(check1, ["n_nuclei_used", "excess_over_random", "z"]),
    "2. depth": fmt(check2, ["median_depth", "median_remainder_after_depth", "spearman_score_vs_depth_within_type"]),
    "3. donor level (donors with >= 20 nuclei)": fmt(check3.reset_index(), ["donors", "median_donor_score", "median_CM_marker_expression"]),
    "3. adipocyte against cardiomyocyte, same donor": paired or {"result": "not enough donors with both cell types"},
})
print("done, see", OUT)
