"""Step 7: every panel of the atlas figure as its own file, plus one assembled page. Run it after steps 2 and 3.

Every panel is drawn at the size it has on the page, so do not rescale them: text is then equally
large everywhere. The page is 7.2 inch wide and 8.4 inch high, which leaves room for a caption on A4.

      A  control genes (3.6 x 3.0)        B  top 2,000 genes (3.6 x 3.0)
      C  cardiomyocyte clusters (3.6 x 2.9)   D  difference per cluster (3.6 x 2.9)
      E  depth (2.4 x 2.5)    F  score (2.4 x 2.5)    G  score without depth (2.4 x 2.5)

It only reads saved results, so it is fast. Output in results/08_snrnaseq/step7_separate_panels (PDF and PNG).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

import settings

LETTERS = True      # False: no panel letters, if you add them yourself
SHORT_NAMES = {"cardiac muscle cell": "cardiomyocyte", "fibroblast of cardiac tissue": "fibroblast"}
RED, BLUE, GREY = "tab:red", "steelblue", "lightgrey"
STYLE = {"font.size": 7.5, "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.labelsize": 7.5,
         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42}
OUT = settings.OUT / "step7_separate_panels"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- read what steps 2 and 3 saved
scores = pd.read_csv(settings.OUT / "step2_atlas_figures" / "atlas_module_scores.csv.gz")
cm_scores = pd.read_csv(settings.OUT / "step2_atlas_figures" / "cardiomyocyte_scores.csv", index_col=0)
cm_scores.index = cm_scores.index.astype(str)   # nucleus names can be plain numbers, which pandas reads as integers
effects = pd.read_csv(settings.OUT / "step3_cluster_tests" / "cluster_effects.csv", dtype={"cluster": str})
random_max = pd.read_csv(settings.OUT / "step3_cluster_tests" / "random_gene_sets.csv")["largest_effect_percent"].values
vcm = sc.read_h5ad(settings.CLUSTERED)
cm_scores = cm_scores.loc[vcm.obs_names]

order = list(scores.groupby("cell_type")["top_score"].median().sort_values(ascending=False).index)   # same in A and B
clusters = vcm.obs["leiden_final"].astype(str).values
names = sorted(set(clusters), key=int)
reference = names[0]
colours = {c: plt.get_cmap("tab10")(int(c) % 10) for c in names}
candidates = effects[(effects["p_adjusted"] < 0.05) & (effects["effect_percent"] > 0)]
target = candidates.sort_values("effect_percent", ascending=False).iloc[0]["cluster"] if len(candidates) else None
umap = vcm.obsm["X_umap"]
rng = np.random.default_rng(settings.SEED)
shown = rng.permutation(vcm.n_obs)[:60000]      # random order, so that no cluster lies on top of the others


# ---------------------------------------------------------------- the panels; each draws into a figure or subfigure
def boxplot(f, column, title):
    ax = f.add_axes([0.16, 0.29, 0.82, 0.62])
    boxes = ax.boxplot([scores.loc[scores["cell_type"] == g, column] for g in order], showfliers=False,
                       patch_artist=True, widths=0.65, medianprops={"color": "black", "linewidth": 0.8},
                       boxprops={"linewidth": 0.6}, whiskerprops={"linewidth": 0.6}, capprops={"linewidth": 0.6})
    for box, cell_type in zip(boxes["boxes"], order):
        box.set_facecolor(RED if cell_type == settings.CM_LABEL else GREY)
    ax.set_xticks(range(1, len(order) + 1), [SHORT_NAMES.get(g, g) for g in order], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel("module score")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)


def panel_a(f):
    boxplot(f, "control_score", f"Control genes (n = {len(settings.CONTROL_GENES)})")


def panel_b(f):
    boxplot(f, "top_score", f"Top {settings.N_TOP:,} candidate genes")


def umap_axes(ax):
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")


def panel_c(f):
    ax = f.add_axes([0.03, 0.03, 0.94, 0.87])
    ax.scatter(umap[shown, 0], umap[shown, 1], c=[colours[c] for c in clusters[shown]], s=0.4, linewidths=0, rasterized=True)
    for c in names:
        x, y = np.median(umap[clusters == c], axis=0)[:2]
        ax.text(x, y, c, fontsize=9, fontweight="bold", ha="center", va="center",
                bbox={"boxstyle": "circle,pad=0.15", "facecolor": "white", "edgecolor": "none", "alpha": 0.8})
    ax.set_title("Cardiomyocyte clusters")
    umap_axes(ax)


def panel_d(f):
    ax = f.add_axes([0.16, 0.16, 0.82, 0.74])
    values = effects.set_index("cluster")["effect_percent"].to_dict()
    values[reference] = 0.0
    heights = [values.get(c, np.nan) for c in names]
    lo, hi = np.percentile(random_max, [2.5, 97.5])
    ax.axhspan(lo, hi, color=GREY, alpha=0.8, label="random gene sets (95% range)")
    ax.axhline(np.median(random_max), color="dimgray", linestyle="--", linewidth=0.8, label="random gene sets (median)")
    ax.bar(names, heights, color=[RED if c == str(target) else BLUE for c in names])
    ax.set_ylim(min(0, np.nanmin(heights) * 1.2), max(hi, np.nanmax(heights)) * 1.4)     # room for the legend
    ax.set_xlabel(f"cluster (reference = {reference})")
    ax.set_ylabel("score difference to reference (%)")
    ax.set_title("Effect per cluster")
    ax.legend(loc="upper left", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)


def depth_umap(f, column, title):
    ax = f.add_axes([0.03, 0.17, 0.94, 0.69])
    values = cm_scores[column].values
    vmin, vmax = np.percentile(values, [1, 99])
    points = ax.scatter(umap[shown, 0], umap[shown, 1], c=values[shown], s=0.3, linewidths=0, vmin=vmin, vmax=vmax, rasterized=True)
    f.colorbar(points, cax=f.add_axes([0.12, 0.11, 0.76, 0.035]), orientation="horizontal")
    ax.set_title(title, fontsize=8)
    umap_axes(ax)


def panel_e(f):
    depth_umap(f, "log_n_counts", "Depth\n(log transcripts per nucleus)")


def panel_f(f):
    depth_umap(f, "score_raw", "Module score\nof the top list")


def panel_g(f):
    depth_umap(f, "score_corrected", "Module score\nafter removing depth")


# name, function, width and height in inch, row, first and last column of a 6-column grid
PANELS = [("A_control_genes", panel_a, 3.6, 3.0, 0, 0, 3), ("B_top_genes", panel_b, 3.6, 3.0, 0, 3, 6),
          ("C_clusters", panel_c, 3.6, 2.9, 1, 0, 3), ("D_cluster_effects", panel_d, 3.6, 2.9, 1, 3, 6),
          ("E_depth", panel_e, 2.4, 2.5, 2, 0, 2), ("F_score", panel_f, 2.4, 2.5, 2, 2, 4),
          ("G_score_without_depth", panel_g, 2.4, 2.5, 2, 4, 6)]


def add_letter(f, name, height):
    if LETTERS:
        f.text(0.02, 1 - 0.04 / height, name[0], fontsize=11, fontweight="bold", va="top")


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", dpi=600)
    fig.savefig(OUT / f"{name}.png", dpi=600)
    plt.close(fig)


with plt.rc_context(STYLE):
    for name, draw, width, height, *_ in PANELS:        # no bbox_inches="tight": the size must stay exact
        fig = plt.figure(figsize=(width, height))
        draw(fig)
        add_letter(fig, name, height)
        save(fig, name)

    fig = plt.figure(figsize=(7.2, 8.4))
    grid = fig.add_gridspec(3, 6, height_ratios=[3.0, 2.9, 2.5], left=0, right=1, top=1, bottom=0, wspace=0, hspace=0)
    for name, draw, width, height, row, start, end in PANELS:
        sub = fig.add_subfigure(grid[row, start:end])
        draw(sub)
        add_letter(sub, name, height)
    save(fig, "atlas_figure_assembled")

print("done, see", OUT)
