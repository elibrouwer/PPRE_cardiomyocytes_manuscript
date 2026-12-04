"""Step 2: expression of the candidate genes in the whole atlas (Fig. 3A, 3C, 3D, 3E, 3F).

Makes:
  F_celltype_share.pdf   share of nuclei per cell type and donor (Fig. 3A)
  F_module_control_genes.pdf   score of ACADVL, HADHA, HADHB, CPT1B per cell type (Fig. 3C)
  F_module_top_list.pdf   score of the top 2,000 candidate genes per cell type (Fig. 3D)
  F_depth.pdf   score in the cardiomyocytes before and after removing the effect of depth (Fig. 3E, 3F)
and numbers_step2.md with the numbers for the text.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

import helpers
import settings

settings.OUT.mkdir(parents=True, exist_ok=True)
all_genes, top_genes = helpers.read_gene_lists()
numbers = {}


def boxplot(values, groups, title, filename):
    """One box per cell type, sorted from high to low median."""
    data = pd.DataFrame({"value": values, "group": groups})
    order = data.groupby("group")["value"].median().sort_values(ascending=False).index
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.boxplot([data.loc[data["group"] == g, "value"] for g in order], showfliers=False)
    ax.set_xticklabels(order, rotation=45, ha="right")
    ax.set_ylabel("module score")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(settings.OUT / filename)
    plt.close(fig)


# ---------------------------------------------------------------- whole atlas
# backed mode: the matrix stays on disk and is read in chunks
atlas = sc.read_h5ad(settings.ATLAS, backed="r")
obs = atlas.obs
gene_ids = np.asarray(atlas.var_names)
position = {g: i for i, g in enumerate(gene_ids)}

# Fig. 3A: how many of the nuclei in each donor are cardiomyocytes
share = pd.crosstab(obs["donor_id"], obs["cell_type"], normalize="index") * 100
share.to_csv(settings.OUT / "celltype_share_per_donor.csv")
cm_share = share[settings.CM_LABEL]
numbers["cardiomyocyte share per donor (%)"] = {
    "mean": round(cm_share.mean(), 1), "SD": round(cm_share.std(), 1),
    "min": round(cm_share.min(), 1), "max": round(cm_share.max(), 1), "donors": len(cm_share)}
# one panel per disease. Every panel has the same y-axis length (as many rows as the biggest
# panel), so every bar has the same thickness, also in the panels with only a few donors.
disease_of_donor = obs.drop_duplicates("donor_id").set_index("donor_id")["disease"].astype(str)
diseases = sorted(disease_of_donor.unique())
max_donors = int((disease_of_donor.value_counts()).max())
colours = plt.get_cmap("tab20")(np.arange(share.shape[1]))
fig, axes = plt.subplots(1, len(diseases), figsize=(4 * len(diseases), 0.17 * max_donors + 2), sharex=True)
for ax, disease in zip(np.atleast_1d(axes), diseases):
    donors_here = share[disease_of_donor.reindex(share.index) == disease].sort_values(settings.CM_LABEL)
    left = np.zeros(len(donors_here))
    for colour, cell_type in zip(colours, share.columns):
        ax.barh(range(len(donors_here)), donors_here[cell_type] / 100, left=left, height=0.8, color=colour, label=cell_type)
        left += donors_here[cell_type].values / 100
    ax.set_ylim(max_donors - 0.5, -0.5)      # same length for all panels; bars start at the top
    ax.set_yticks(range(len(donors_here)))
    ax.set_yticklabels(donors_here.index, fontsize=6)
    ax.set_title(disease, fontsize=9)
    ax.set_xlabel("fraction of nuclei")
handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=7)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(settings.OUT / "F_celltype_share.pdf")
plt.close(fig)

# Fig. 3C and 3D: module scores per cell type
control_ids = helpers.symbols_to_ids(atlas.var, settings.CONTROL_GENES)
control_score = helpers.module_score(atlas.X, [position[g] for g in control_ids])
boxplot(control_score, obs["cell_type"].values, "Control genes (ACADVL, HADHA, HADHB, CPT1B)", "F_module_control_genes.pdf")

top_in_atlas = [position[g] for g in top_genes if g in position]
missing = [g for g in top_genes if g not in position]
print(f"{len(top_in_atlas)} of {len(top_genes)} top genes are in the atlas; missing: {missing}")
numbers["top list genes missing from the atlas"] = {"count": len(missing), "ids": ", ".join(missing)}
top_score = helpers.module_score(atlas.X, top_in_atlas)
boxplot(top_score, obs["cell_type"].values, f"Top {len(top_genes):,} candidate genes ({len(top_in_atlas):,} present in the atlas)", "F_module_top_list.pdf")

medians = pd.DataFrame({"control_genes": control_score, "top_list": top_score}).groupby(obs["cell_type"].values).median()
medians.to_csv(settings.OUT / "module_score_median_per_celltype.csv")
atlas.file.close()

# ---------------------------------------------------------------- cardiomyocytes only
vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()           # raw counts of the cardiomyocytes
counts = raw.X
raw_ids = np.asarray(raw.var_names)
raw_position = {g: i for i, g in enumerate(raw_ids)}

# how many of the candidate genes are detected in the cardiomyocytes?
in_data = [raw_position[g] for g in all_genes if g in raw_position]
detected = np.asarray((counts[:, in_data] > 0).sum(axis=0)).ravel() > 0
numbers["candidate genes detected in cardiomyocytes"] = {
    "genes in list": len(all_genes), "detected": int(detected.sum()),
    "percent": round(100 * detected.sum() / len(all_genes), 1)}

# the module score of the top list depends on how many transcripts a nucleus has
top_positions = [raw_position[g] for g in top_genes if g in raw_position]
score = helpers.module_score(counts, top_positions)
log_depth = np.log1p(vcm.obs["n_counts"].values)
slope, intercept = np.polyfit(log_depth, score, 1)
residual = score - (slope * log_depth + intercept)
r_squared = 1 - residual.var() / score.var()
vcm.obs["score_raw"] = score
vcm.obs["score_corrected"] = residual
numbers["depth"] = {"R2 of score on log(n_counts)": round(r_squared, 3)}

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
sc.pl.umap(vcm, color="score_raw", ax=axes[0], show=False, title="Module score")
sc.pl.umap(vcm, color="score_corrected", ax=axes[1], show=False, title=f"After removing depth (R2 = {r_squared:.2f})")
fig.savefig(settings.OUT / "F_depth.pdf", dpi=150)
plt.close(fig)

# do genes that should not depend on depth also go up with it?
for symbol in ["TNNI3", "ACTB"]:
    gene_id = helpers.symbols_to_ids(raw.var, [symbol])
    if gene_id:
        gene_counts = np.asarray(counts[:, raw_position[gene_id[0]]].todense()).ravel() if hasattr(counts, "todense") else counts[:, raw_position[gene_id[0]]]
        rho, p = stats.spearmanr(vcm.obs["n_counts"].values, gene_counts)
        numbers["depth"][f"Spearman rho of {symbol} with n_counts"] = f"{rho:.2f} (p = {p:.1e})"

helpers.write_numbers(settings.OUT / "numbers_step2.md", "Atlas figures", numbers)
print("done, see", settings.OUT)
