"""Extra check: are the sex and disease labels of the donors in the heart atlas correct?

1. Sex: XIST is expressed in female nuclei and the Y genes only in male nuclei. For every donor (and every
   sample, if the atlas has a sample column) I compare the expected sex with the sex label. The expected sex is
   made with all Y genes together, and again with only EIF1AY, the Y gene that is typical for cardiomyocytes.
   A wrong sex can mean that two samples were swapped, and then the disease label can be wrong too.
2. Disease: disease can not be read from the expression. I check that every donor has one label, and compare
   the 16 donors that are in the sample table of the authors (github.com/heiniglab/DCM_heart_cell_atlas).
   donor_labels.csv has all donors, to compare with Table S1 of Reichart et al.
3. Swap test: what happens to the disease result of step 4 (Figure 4D) if a few disease labels were wrong?
   I swap the labels of 1, 2 or 4 random pairs of donors, 500 times, and calculate the slope again.

Run it with check_donor_labels.ipynb, or with: python check_donor_labels.py
It needs vcm_clustered.h5ad from step 1. Output: results/08_snrnaseq/check_donor_labels/
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from patsy import dmatrix
from scipy import sparse

import helpers
import settings

Y_GENES = ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y"]
SAMPLE_COLUMNS = ["Sample", "sample", "sample_id"]      # the first one that is in the atlas is used
MIN_NUCLEI_SAMPLE = 20
N_SWAPS = [1, 2, 4]
N_REPEATS = 500
MIN_DETECTED = 0.20     # same as in step 4

# donors in the sample table of the authors
AUTHORS_CONTROL = ["D1", "D2", "D4", "D5", "D6", "D7", "H2", "H3", "H4", "H5", "H6", "H7"]
AUTHORS_DISEASE = ["H04", "H05", "H18", "H73"]

OUT = settings.OUT / "check_donor_labels"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(settings.SEED)
numbers = {}

vcm = sc.read_h5ad(settings.CLUSTERED)
raw = vcm.raw.to_adata()
counts = sparse.csr_matrix(raw.X)
gene_ids = np.asarray(raw.var_names)
gene_table = raw.var if "feature_name" in raw.var else vcm.var
obs = vcm.obs
print("columns in the atlas:", list(obs.columns))

# ---------------------------------------------------------------- 1. sex
def nuclei_with(symbols):
    """For every nucleus: is at least one of these genes detected?"""
    ids = helpers.symbols_to_ids(gene_table, symbols)
    columns = np.where(np.isin(gene_ids, ids))[0]
    return np.asarray(counts[:, columns].sum(axis=1)).ravel() > 0, len(columns)


def expected_sex(row, y_column):
    if not has_xist:                       # only the Y genes: about 1% of the nuclei in GTEx women, more than 50% in men
        return "male" if row[y_column] >= 10 else "female"
    if row[y_column] > 4 * row["percent_XIST"]:
        return "male"
    if row["percent_XIST"] > 4 * row[y_column]:
        return "female"
    return "unclear"                       # both or neither: mixed sample, or too few nuclei


xist, n_xist = nuclei_with(["XIST"])
y_genes, n_y = nuclei_with(Y_GENES)
eif1ay, n_eif1ay = nuclei_with(["EIF1AY"])
has_xist = n_xist > 0
if n_y == 0:
    raise SystemExit("none of the Y genes is in the atlas, the sex check is not possible")
print("XIST in the atlas:", has_xist, "| EIF1AY in the atlas:", n_eif1ay > 0, "| Y genes in the atlas:", n_y, "of", len(Y_GENES))

nuclei = pd.DataFrame({"donor_id": obs["donor_id"].astype(str).values, "sex_label": obs["sex"].astype(str).values,
                       "disease": obs["disease"].astype(str).values, "XIST": xist, "EIF1AY": eif1ay, "Y": y_genes})
if "Primary.Genetic.Diagnosis" in obs:
    nuclei["genetic_diagnosis"] = obs["Primary.Genetic.Diagnosis"].astype(str).values
sample_column = next((c for c in SAMPLE_COLUMNS if c in obs), None)
if sample_column is not None:
    nuclei["sample"] = obs[sample_column].astype(str).values


def sex_table(keys):
    table = nuclei.groupby(keys).agg(n_nuclei=("Y", "size"), percent_XIST=("XIST", "mean"),
                                     percent_EIF1AY=("EIF1AY", "mean"), percent_Y=("Y", "mean"), sex_label=("sex_label", "first")).reset_index()
    table[["percent_XIST", "percent_EIF1AY", "percent_Y"]] *= 100
    table["expected_sex"] = table.apply(expected_sex, axis=1, y_column="percent_Y")
    table["expected_sex_EIF1AY"] = table.apply(expected_sex, axis=1, y_column="percent_EIF1AY")
    table["sex_ok"] = table["expected_sex"] == table["sex_label"]
    return table


donors = sex_table(["donor_id"])
label_columns = ["disease"] + (["genetic_diagnosis"] if "genetic_diagnosis" in nuclei else [])
donors = donors.merge(nuclei.groupby("donor_id")[label_columns].first().reset_index(), on="donor_id")
donors.round(2).to_csv(OUT / "donor_labels.csv", index=False)
wrong = donors[~donors["sex_ok"]]
numbers["sex per donor"] = {"donors": len(donors), "sex label agrees": int(donors["sex_ok"].sum()),
                            "not the same or unclear": ", ".join(f"{r.donor_id} (label {r.sex_label}, expected {r.expected_sex}, {r.n_nuclei} nuclei)"
                                                                 for r in wrong.itertuples()) or "none"}
different = donors[donors["expected_sex_EIF1AY"] != donors["sex_label"]]
numbers["sex per donor, only EIF1AY and XIST"] = {"sex label agrees": len(donors) - len(different),
                                                  "not the same or unclear": ", ".join(f"{r.donor_id} (label {r.sex_label}, expected {r.expected_sex_EIF1AY})"
                                                                                       for r in different.itertuples()) or "none"}
if sample_column is not None:
    samples = sex_table(["donor_id", "sample"])
    samples.round(2).to_csv(OUT / "sample_sex.csv", index=False)
    enough = samples[samples["n_nuclei"] >= MIN_NUCLEI_SAMPLE]
    wrong_samples = enough[~enough["sex_ok"]]
    numbers["sex per sample"] = {f"samples with at least {MIN_NUCLEI_SAMPLE} nuclei": len(enough), "sex label agrees": int(enough["sex_ok"].sum()),
                                 "not the same or unclear": ", ".join(f"{r.donor_id}/{r.sample} (label {r.sex_label}, expected {r.expected_sex})"
                                                                      for r in wrong_samples.itertuples()) or "none"}
else:
    numbers["sex per sample"] = {"result": "no sample column found, only checked per donor"}

# ---------------------------------------------------------------- figure of the sex check
# A: every dot is one sample (or one donor, if there is no sample column); wrong or unclear ones are large and have a name
# B: all samples of the donors that have a wrong or unclear sample
COLOURS = {"female": "#f47230", "male": "#257de0"}
if sample_column is not None:
    dots = enough.copy()
    # the donor first: the sample names of some donors have another number (BS_H15 is donor H5, not H15)
    dots["name"] = dots["donor_id"] + ": " + dots["sample"].str.replace("_premrna", "")
else:
    dots = donors.copy()
    dots["name"] = dots["donor_id"]
marked = dots[~dots["sex_ok"]]
shown = dots[dots["donor_id"].isin(marked["donor_id"])].sort_values(["donor_id", "name"]).reset_index(drop=True)

if len(marked) > 0:
    fig, (ax, ax_bar) = plt.subplots(1, 2, figsize=(14, max(6.5, 0.6 * len(shown))), gridspec_kw={"width_ratios": [1.2, 1]})
else:
    fig, ax = plt.subplots(figsize=(8, 6.5))
for sex, colour in COLOURS.items():
    group = dots[dots["sex_label"] == sex]
    ax.scatter(group["percent_XIST"], group["percent_EIF1AY"], s=55, color=colour, edgecolor="white", linewidth=0.5, label=f"label {sex} ({len(group)})")
n_left, n_right = 0, 0
for r in marked.itertuples():
    ax.scatter(r.percent_XIST, r.percent_EIF1AY, s=190, color=COLOURS[r.sex_label], edgecolor="black", linewidth=1.8, zorder=3)
    if r.percent_XIST < 50:                # text to the lower right of the dot
        place, side = (45, -40 - 40 * n_left), "left"
        n_left += 1
    else:                                  # text above the dot
        place, side = (0, 45 + 40 * n_right), "center"
        n_right += 1
    ax.annotate(f"{r.name}\nlabel {r.sex_label}, expected {r.expected_sex}", (r.percent_XIST, r.percent_EIF1AY), xytext=place,
                textcoords="offset points", ha=side, fontsize=12, fontweight="bold", arrowprops={"arrowstyle": "-", "shrinkB": 8}, zorder=4)
ax.set_xlim(-4, 104)
ax.set_xlabel("nuclei with XIST, the female gene (%)", fontsize=13)
ax.set_ylabel("nuclei with EIF1AY, the male gene (%)", fontsize=13)
ax.set_title(f"All {len(dots)} {'samples' if sample_column is not None else 'donors'}", fontsize=14, fontweight="bold", loc="left", pad=32)
ax.legend(frameon=False, fontsize=12, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2)

if len(marked) > 0:
    y = np.arange(len(shown))
    ax_bar.barh(y - 0.19, shown["percent_XIST"], height=0.34, color=COLOURS["female"], label="XIST (female)")
    ax_bar.barh(y + 0.19, shown["percent_EIF1AY"], height=0.34, color=COLOURS["male"], label="EIF1AY (male)")
    for i, r in shown.iterrows():
        for value, height in [(r["percent_XIST"], i - 0.19), (r["percent_EIF1AY"], i + 0.19)]:
            ax_bar.text(value + 1, height, "<1" if value < 1 else f"{value:.0f}", va="center", fontsize=11)
    ax_bar.set_yticks(y)
    ax_bar.set_yticklabels([f"{r.name}\n(label {r.sex_label})" for r in shown.itertuples()], fontsize=11)
    for i, tick in enumerate(ax_bar.get_yticklabels()):
        if not shown["sex_ok"][i]:
            tick.set_fontweight("bold")    # the wrong samples
    for i in range(1, len(shown)):         # a line between the donors
        if shown["donor_id"][i] != shown["donor_id"][i - 1]:
            ax_bar.axhline(i - 0.5, color="grey", linewidth=0.8)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(0, 104)
    ax_bar.set_xlabel("cardiomyocyte nuclei with the gene (%)", fontsize=13)
    ax_bar.set_title("Donors with a wrong sample (in bold)", fontsize=14, fontweight="bold", loc="left", pad=32)
    ax_bar.legend(frameon=False, fontsize=12, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2)
for a in fig.axes:
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(axis="x", labelsize=11)
ax.tick_params(axis="y", labelsize=11)
fig.tight_layout()
fig.savefig(OUT / "F_sex_check.pdf")
fig.savefig(OUT / "F_sex_check.png", dpi=200)
plt.close(fig)

# ---------------------------------------------------------------- 2. disease
labels_per_donor = nuclei.groupby("donor_id")["disease"].nunique()
sexes_per_donor = nuclei.groupby("donor_id")["sex_label"].nunique()
disease_of = donors.set_index("donor_id")["disease"]
known = [(d, disease_of[d] == "normal") for d in AUTHORS_CONTROL if d in disease_of] + \
        [(d, disease_of[d] != "normal") for d in AUTHORS_DISEASE if d in disease_of]
numbers["disease"] = {"donors per disease": donors["disease"].value_counts().to_dict(),
                      "donors with more than one disease label": int((labels_per_donor > 1).sum()),
                      "donors with more than one sex label": int((sexes_per_donor > 1).sum()),
                      "donors in the table of the authors with the same status (control or diseased)": f"{sum(ok for _, ok in known)} of {len(known)}",
                      "different": ", ".join(d for d, ok in known if not ok) or "none"}
if "genetic_diagnosis" in donors:
    pd.crosstab(donors["genetic_diagnosis"], donors["disease"]).to_csv(OUT / "genetic_diagnosis_by_disease.csv")

# ---------------------------------------------------------------- 3. swap test (same model as the disease contrasts in step 4)
score_table = pd.read_csv(settings.SCORE_TABLE).drop_duplicates("ENSEMBL").set_index("ENSEMBL")
control_counts = pd.read_csv(settings.CONTROL_COUNTS).set_index("ENSEMBL")
summed, meta = helpers.pseudobulk(counts, obs[["donor_id", "disease"]].astype(str), ["donor_id", "disease"])
cpm = summed / summed.sum(axis=1, keepdims=True) * 1e6
keep = ((cpm >= 1).mean(axis=0) >= MIN_DETECTED) & np.isin(gene_ids, score_table.index) & np.isin(gene_ids, control_counts.index)
genes = gene_ids[keep]
expression = helpers.log2cpm(summed)[:, keep]
depth = np.log10(meta["n_nuclei"].values)
true_labels = meta["disease"].values


def zscore(x):
    return (x - x.mean()) / x.std()


# the PPRE score (first row) and the control scores, without the part that is explained by expression, length and GC
bins = score_table.reindex(control_counts.index)[["length_bin", "gc_tertile"]]
scores = [zscore(score_table.loc[genes, "PPRE_score_percentile"].values.astype(float))]
for column in [c for c in control_counts.columns if c.startswith("n_")]:
    s = control_counts[column].groupby([bins["length_bin"], bins["gc_tertile"]]).rank(pct=True) * 100
    s = s.reindex(genes).values
    scores.append(zscore(np.nan_to_num(s, nan=np.nanmean(s))))
scores = np.array(scores)
log_length = zscore(np.log(score_table.loc[genes, "promoter_length"].values.astype(float)))
gc = zscore(score_table.loc[genes, "promoter_gc"].values.astype(float))
spline = np.asarray(dmatrix("cr(x, df=4) - 1", {"x": expression.mean(axis=0)}))
q, _ = np.linalg.qr(np.column_stack([np.ones(len(genes)), spline, log_length, gc]))
scores = scores - (scores @ q) @ q.T
scores = scores / (scores ** 2).sum(axis=1, keepdims=True)


def disease_result(labels, level, use_donor=None):
    """Slope of the disease effect on the PPRE score, and its z value against the control scores."""
    use = np.isin(labels, [level, "normal"])
    if use_donor is not None:
        use = use & use_donor
    is_disease = (labels[use] == level).astype(float)
    X = np.column_stack([np.ones(use.sum()), is_disease, depth[use] - depth[use].mean()])
    xtx_inv = np.linalg.inv(X.T @ X)
    Y = expression[use]
    beta = xtx_inv @ X.T @ Y
    sigma2 = ((Y - X @ beta) ** 2).sum(axis=0) / (len(is_disease) - 3)
    t = np.nan_to_num(beta[1] / np.sqrt(xtx_inv[1, 1] * sigma2 + 1e-12))
    slopes = scores @ t
    return slopes[0], (slopes[0] - slopes[1:].mean()) / slopes[1:].std(ddof=1)


def swap_labels(labels, n_swaps):
    """Swap the labels of n random pairs of donors that have a different disease label."""
    new = labels.copy()
    free = np.ones(len(labels), dtype=bool)        # a donor is swapped only once
    for _ in range(n_swaps):
        # the first donor must still have a free partner with another label
        possible = [i for i in np.where(free)[0] if (free & (labels != labels[i])).any()]
        first = rng.choice(possible)
        second = rng.choice(np.where(free & (labels != labels[first]))[0])
        new[first], new[second] = labels[second], labels[first]
        free[[first, second]] = False
    return new


rows = []
sex_ok = meta["donor_id"].map(donors.set_index("donor_id")["sex_ok"]).values.astype(bool)
for level in sorted(set(true_labels) - {"normal"}):
    n_level = int((true_labels == level).sum())
    if n_level < 3:
        continue
    slope, z = disease_result(true_labels, level)
    text = {"donors": f"{n_level} against {int((true_labels == 'normal').sum())} controls", "labels as in the atlas": f"slope {slope:.3f}, z = {z:.1f}"}
    rows.append({"disease": level, "swapped_pairs": 0, "slope_median": slope, "z_median": z, "z_low": z, "z_high": z, "share_outside_2SD": float(abs(z) > 2)})
    if not sex_ok.all() and (sex_ok & (true_labels == level)).sum() >= 3:
        slope_ok, z_ok = disease_result(true_labels, level, sex_ok)
        text["without the donors with a wrong or unclear sex"] = f"slope {slope_ok:.3f}, z = {z_ok:.1f}"
    for n_swaps in N_SWAPS:
        repeats = np.array([disease_result(swap_labels(true_labels, n_swaps), level) for _ in range(N_REPEATS)])
        low, high = np.percentile(repeats[:, 1], [2.5, 97.5])
        outside = (np.abs(repeats[:, 1]) > 2).mean()
        rows.append({"disease": level, "swapped_pairs": n_swaps, "slope_median": np.median(repeats[:, 0]), "z_median": np.median(repeats[:, 1]),
                     "z_low": low, "z_high": high, "share_outside_2SD": outside})
        text[f"{n_swaps} swapped pairs"] = f"median z = {np.median(repeats[:, 1]):.1f} (95% of the repeats {low:.1f} to {high:.1f}), |z| > 2 in {outside * 100:.1f}% of the repeats"
    numbers[f"swap test: {level} vs normal"] = text
pd.DataFrame(rows).to_csv(OUT / "swap_test.csv", index=False)

helpers.write_numbers(OUT / "numbers_check_donor_labels.md", "Check of the donor labels", numbers)
print((OUT / "numbers_check_donor_labels.md").read_text(encoding="utf-8"))
print("done, see", OUT)
