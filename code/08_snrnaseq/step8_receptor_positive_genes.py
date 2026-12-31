"""Step 8: are the state-variable and constitutive high-PPRE genes expressed differently in
heterodimer-positive and -negative cardiomyocytes, and is there a continuum? Run after step 6.

Genes: the high-PPRE genes of step 6 with mean log expression >= 0.2, classed again in thirds
(54 state-variable and 32 constitutive).

A. Positive against negative. Positive = a PPAR and an RXR transcript detected, negative = no PPAR
   and no RXR transcript. Both groups have equally many nuclei per donor and depth bin. Counts are summed per
   donor and group; per gene the paired difference in log2 CPM is tested over donors (Wilcoxon, BH).
B. Continuum. Dose of a nucleus = the smaller of its number of PPAR and RXR transcripts: 0 (negative), 1,
   2 or more, again with equal depth. Per donor and gene the slope of log2 CPM on the dose.

The same tests run on all other expressed genes, to see what differences appear without any PPRE reason.
"negative" means "not detected", not "not expressed". Output in results/08_snrnaseq/step8_receptor_positive_genes.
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
OUT = settings.OUT / "step8_receptor_positive_genes"      # every step has its own folder in results/08_snrnaseq
OUT.mkdir(parents=True, exist_ok=True)

MIN_NUCLEI = int(__import__("os").environ.get("SNRNA_MIN_NUCLEI_GATING", 30))     # per donor and group
MIN_MEAN = float(__import__("os").environ.get("SNRNA_MIN_MEAN", 0.2))
DETECT_MIN = int(__import__("os").environ.get("SNRNA_DETECT_MIN", 0))   # detected = more than this many counts (0 on real data; higher only for the fake data)
MIN_DONORS = 6
rng = np.random.default_rng(settings.SEED)

# ---------------------------------------------------------------- the genes of step 6
high = pd.read_csv(settings.OUT / "step6_receptor_gating_and_variability" / "step6_highPPRE_constitutive_vs_dynamic.csv")
high = high[high["mean_logexpr"] >= MIN_MEAN].copy()
lo_e, hi_e = high["excess_variance"].quantile([1 / 3, 2 / 3])
lo_b, hi_b = high["between_state_eta2"].quantile([1 / 3, 2 / 3])
TINY = 1e-12      # a gene that lies exactly on a border belongs to that third (otherwise rounding can leave it out)
high["class"] = "intermediate"
high.loc[(high["excess_variance"] <= lo_e + TINY) & (high["between_state_eta2"] <= lo_b + TINY), "class"] = "constitutive"
high.loc[(high["excess_variance"] >= hi_e - TINY) & (high["between_state_eta2"] >= hi_b - TINY), "class"] = "state_variable"
chosen = high[high["class"] != "intermediate"].set_index("ENSEMBL")
print("genes:", chosen["class"].value_counts().to_dict())

# ---------------------------------------------------------------- data
vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()
counts = sparse.csr_matrix(raw.X)
gene_ids = np.asarray(raw.var_names)
symbols = raw.var["feature_name"].astype(str).values if "feature_name" in raw.var else gene_ids
donor = vcm.obs["donor_id"].astype(str).values
depth = np.asarray(counts.sum(axis=1)).ravel()
depth_bin = pd.qcut(depth, 20, labels=False, duplicates="drop")


def total(names):
    """Number of transcripts of these genes in every nucleus."""
    hit = np.isin(symbols, names)
    if hit.sum() != len(names):
        raise SystemExit(f"not all of {names} are in the atlas (feature_name)")
    return np.asarray(counts[:, np.where(hit)[0]].sum(axis=1)).ravel()


ppar = np.maximum(total(["PPARA", "PPARD", "PPARG"]) - DETECT_MIN, 0)
rxr = np.maximum(total(["RXRA", "RXRB", "RXRG"]) - DETECT_MIN, 0)
negative = (ppar == 0) & (rxr == 0)
dose = np.minimum(np.minimum(ppar, rxr), 2)

# expressed genes (>= 1 CPM in 20% of donors), without the receptors themselves
summed, _ = helpers.pseudobulk(counts, pd.DataFrame({"donor_id": donor}), ["donor_id"])
cpm = summed / summed.sum(axis=1, keepdims=True) * 1e6
keep = ((cpm >= 1).mean(axis=0) >= 0.20) | np.isin(gene_ids, chosen.index)
keep &= ~np.isin(symbols, ["PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG"])
genes, names = gene_ids[keep], symbols[keep]
gene_class = chosen["class"].reindex(genes).fillna("other genes").values


def matched_pseudobulks(groups):
    """groups: list of boolean masks over nuclei. Draws equally many nuclei of every group per donor and depth bin.

    Returns log2 CPM with shape (donors, groups, genes) for the donors with enough nuclei.
    """
    label = np.full(len(depth), -1)
    for i, mask in enumerate(groups):
        label[mask] = i
    frame = pd.DataFrame({"i": np.arange(len(depth)), "d": donor, "b": depth_bin, "g": label})
    drawn = []
    for _, part in frame[frame.g >= 0].groupby(["d", "b"]):
        members = [part.loc[part.g == i, "i"].values for i in range(len(groups))]
        k = min(len(m) for m in members)
        if k:
            drawn += [rng.choice(m, k, replace=False) for m in members]
    idx = np.concatenate(drawn) if drawn else np.array([], dtype=int)
    if len(idx) == 0:
        raise SystemExit("no donor has nuclei in every group at the same depth")
    s, meta = helpers.pseudobulk(counts[idx], pd.DataFrame({"donor_id": donor[idx], "group": label[idx]}),
                                 ["donor_id", "group"], min_nuclei=MIN_NUCLEI)
    value = helpers.log2cpm(s)[:, keep]
    row = {(d, int(g)): j for j, (d, g) in enumerate(zip(meta.donor_id, meta.group))}
    donors = [d for d in sorted(set(meta.donor_id)) if all((d, i) in row for i in range(len(groups)))]
    if len(donors) < MIN_DONORS:
        raise SystemExit(f"only {len(donors)} donors with {MIN_NUCLEI} nuclei in every group")
    return np.array([[value[row[(d, i)]] for i in range(len(groups))] for d in donors])


def test(effect):
    """effect: donors x genes. Wilcoxon signed-rank per gene, BH within every gene class."""
    p = np.array([stats.wilcoxon(x)[1] if np.any(x != 0) else 1.0 for x in effect.T])
    table = pd.DataFrame({"ENSEMBL": genes, "SYMBOL": names, "class": gene_class, "mean_effect": effect.mean(axis=0), "p": p})
    table["p_BH"] = table.groupby("class")["p"].transform(helpers.benjamini_hochberg)
    return table


def summarise(table):
    out = {}
    for name, part in table.groupby("class"):
        sig = part[part.p_BH < 0.05]
        out[name] = (f"{len(part)} genes, median effect {part.mean_effect.median():.3f}, "
                     f"{len(sig)} with BH < 0.05 ({(sig.mean_effect > 0).sum()} higher with the receptor)")
    return out


# ---------------------------------------------------------------- A. positive against negative
numbers = {}
two = matched_pseudobulks([negative, (ppar > 0) & (rxr > 0)])
difference = two[:, 1] - two[:, 0]                       # donors x genes
result_a = test(difference)
result_a.to_csv(OUT / "step8_positive_vs_negative.csv", index=False)
numbers[f"Positive against negative ({len(two)} donors, log2 CPM difference)"] = summarise(result_a)

# ---------------------------------------------------------------- B. continuum
three = matched_pseudobulks([negative, dose == 1, dose == 2])
x = np.array([-1.0, 0.0, 1.0])
slope = np.tensordot(three, x, axes=([1], [0])) / (x ** 2).sum()      # donors x genes, per dose step
result_b = test(slope)
result_b.to_csv(OUT / "step8_continuum.csv", index=False)
numbers[f"Continuum ({len(three)} donors, log2 CPM per dose step)"] = summarise(result_b)
helpers.write_numbers(OUT / "numbers_step8.md", "Step 8: receptor-positive nuclei and the high-PPRE genes", numbers)

# ---------------------------------------------------------------- figure
CLASSES = ["state_variable", "constitutive", "other genes"]
LABELS = ["state-variable", "constitutive", "other genes"]
COLOURS = ["tab:red", "steelblue", "grey"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2))
for i, (name, colour) in enumerate(zip(CLASSES, COLOURS)):
    values = result_a.loc[result_a["class"] == name, "mean_effect"].values
    ax1.boxplot(values, positions=[i], widths=0.6, showfliers=False, medianprops={"color": "black"})
    if name != "other genes":
        ax1.scatter(i + rng.uniform(-0.2, 0.2, len(values)), values, s=8, color=colour, linewidths=0)
    # continuum: per donor the mean change of the class relative to the negative nuclei
    change = (three - three[:, :1])[:, :, gene_class == name].mean(axis=2)
    ax2.errorbar(np.arange(3) + 0.04 * (i - 1), change.mean(axis=0), yerr=1.96 * change.std(axis=0, ddof=1) / np.sqrt(len(change)),
                 color=colour, marker="o", markersize=4, capsize=2, label=LABELS[i])
ax1.axhline(0, color="grey", linestyle="--", linewidth=0.6)
ax1.set_xticks(range(3), LABELS, fontsize=7)
ax1.set_ylabel("positive minus negative (log2 CPM)", fontsize=8)
ax1.set_title("Per gene", fontsize=9)
ax2.set_xticks(range(3), ["0", "1", "2 or more"], fontsize=7)
ax2.set_xlabel("receptor transcripts (PPAR and RXR)", fontsize=8)
ax2.set_ylabel("change from negative nuclei (log2 CPM)", fontsize=8)
ax2.set_title("Continuum (mean and 95% CI over donors)", fontsize=9)
ax2.legend(fontsize=7, frameon=False)
for ax in (ax1, ax2):
    ax.tick_params(axis="y", labelsize=7)
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "F_receptor_genes.pdf")
fig.savefig(OUT / "F_receptor_genes.png", dpi=300)
print((OUT / "numbers_step8.md").read_text(encoding="utf-8"))
