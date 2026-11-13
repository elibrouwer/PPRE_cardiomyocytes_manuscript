"""Consolidated ventricular cardiomyocyte (vCM) subclustering and PPRE
pseudobulk analysis pipeline.

Replaces Berlin_zoomin_clustering.ipynb, Berlin_zoomin_clustering(3).ipynb,
and Objective2_Overlap_snRNAseq(2).ipynb with one linear, top-to-bottom
runnable script covering only what's used for the manuscript. A notebook
can silently produce results computed in a different cell order than the
one on screen (confirmed to have happened in Berlin_zoomin_clustering(3):
its Harmony-integration cell was never actually executed even though all
downstream cells were) -- a script can't drift that way.

Methodology decisions baked in here (team discussion, 2026-09-12), matched
to what the manuscript's Materials & Methods actually states:
  - CM subclustering uses the EXISTING PCA representation already present
    on the source h5ad (no renormalization, no new HVG selection, no
    Harmony integration, no rescaling) -- per: "Leiden clustering was then
    performed within the ventricular CM subset using the existing PCA
    representation ... silhouette scores were calculated in PCA space."
  - Visualization reuses the EXISTING atlas UMAP coordinates, sliced to the
    vCM subset -- per: "subsetted cells were visualised using the original
    atlas UMAP coordinates to preserve their position within the global
    cellular landscape." No UMAP is ever recomputed for the subset.
  - vCM0 is EXCLUDED before subclustering.
  - The PPRE module/pseudobulk score uses the TOP 2000 scoring cPPRE genes
    (matching the manuscript's reported module-score numbers), not the full
    ~11,834-gene candidate list.
  - A PPRE gene is called "expressed" in a pseudobulk sample at CPM > 10.

A donor-mixing (kNN label entropy) check is included as a supplementary QC
diagnostic -- it answers the manuscript's own open to-do item ("check
donor mixing... rerun with Harmony if needed") without changing the
clustering method itself, since donor mixing turned out not to require
Harmony correction.

Raw counts are kept in a separate AnnData (`raw_counts`) that pseudobulk
work operates on exclusively, with final cluster labels attached onto it.
This avoids relying on AnnData's `.raw` slot surviving a chain of
subsetting operations, which is what caused the ambiguity in the original
notebooks.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from anndata import AnnData
from matplotlib.backends.backend_pdf import PdfPages
from scipy import sparse, stats
from sklearn.metrics import silhouette_score, adjusted_rand_score
from sklearn.neighbors import NearestNeighbors
from scipy.stats import entropy
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf


# =============================================================================
# Configuration -- every tunable knob lives here, nowhere else in the file.
# =============================================================================
@dataclass
class Config:
    h5ad_path: Path
    ppre_bed_path: Path
    outdir: Path

    # Clustering (on the EXISTING PCA representation -- see module docstring)
    n_neighbors_sweep: tuple = (20, 30, 40)
    resolution_sweep: tuple = (0.1, 0.2, 0.3, 0.5, 0.8)
    final_n_pcs: int = 20
    final_n_neighbors: int = 40  # sweep's own best silhouette at resolution=0.3 (0.1649 vs 0.1342 at nn=20)
    final_resolution: float = 0.3
    silhouette_sample_size: int = 5000

    # PPRE gene set / pseudobulk
    n_top_ppre_genes: int = 2000
    cpm_detection_threshold: float = 10.0
    min_cells_per_pseudobulk: int = 100
    min_group_n: int = 10  # below this, a group's stats are exploratory only
    robustness_alt_n_neighbors: int = 20  # cluster identity/effect stability check

    # n_counts technical-confound diagnostic
    confound_genes: tuple = ("TNNI3", "ACTB")
    flagship_gene: str = "MALAT1"
    confound_plot_sample_size: int = 300_000

    # Cluster characterization: does a cluster correspond to a known substate,
    # and does it carry a coherent marker-gene identity beyond the PPRE set itself?
    marker_gene_symbols: tuple = ("PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG",
                                   "ACADVL", "HADHA", "HADHB", "CPT1B")
    n_top_de_genes: int = 20

    # Detection-threshold sensitivity (is "% PPRE expressed" stable across thresholds?)
    detection_threshold_sweep: tuple = (1.0, 5.0, 10.0, 20.0)

    # Genotype column for the RBM20/LMNA/TTN/PKP2 enrichment check
    genotype_col: str = "Primary.Genetic.Diagnosis"

    # Whole-atlas figures (ported from the older, superseded notebooks)
    n_top_ppre_genes_atlas: int = 2000  # matches n_top_ppre_genes; kept separate for clarity in whole-atlas plots
    # Local .gmt file, not the Enrichr web API -- MyDRE's domain allowlist does not
    # include Enrichr, so live API calls fail there. This file (Reactome_2022,
    # downloaded once from a machine with internet access) ships in the repo and
    # is used for fully offline enrichment via gseapy's local gp.enrich().
    reactome_gmt_path: Path = Path(__file__).parent / "Reactome_2022.gmt"
    enrichment_padj_cutoff: float = 0.05

    # Minimum fold-change (target cluster mean CPM / population median CPM) for a
    # PPRE gene to count as part of a cluster's "signature" -- a bare >median
    # inequality includes hundreds of genes that are only marginally above the
    # median (e.g. 0.45 vs 0.44 CPM), which is noise, not a signature. 1.5x was
    # picked because on the real cluster-5 data it lands at 422 genes, matching
    # the ~500 ballpark from the original request; adjust if that changes.
    signature_fold_change_threshold: float = 1.5

    random_state: int = 0

    def __post_init__(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        # sc.pp.neighbors' approximate-nearest-neighbor step (pynndescent) is
        # multi-threaded and NOT fully deterministic across runs even with a fixed
        # random_state -- confirmed directly: an identical (n_neighbors=40,
        # resolution=0.3) config produced 6 clusters in one run and 5 in another.
        # Forcing single-threaded execution here removes the thread-scheduling
        # source of that nondeterminism, so re-running this notebook reproduces
        # the same clustering every time. Slower, but reproducibility matters more
        # than wall-clock time for a result going into a manuscript.
        sc.settings.n_jobs = 1


# =============================================================================
# Step 1: Load and subset to vCM (excluding vCM0)
# =============================================================================
def load_vcm_subset(cfg: Config) -> AnnData:
    """Load the full dataset and subset to vCM nuclei (vCM0 excluded).

    Deliberately does NOT renormalize, rescale, reselect HVGs, or recompute
    PCA/UMAP: the manuscript's stated method reuses the EXISTING PCA
    representation and EXISTING atlas UMAP coordinates already present on
    the source h5ad, sliced down to this subset. Whatever `.obsm["X_pca"]`
    and `.obsm["X_umap"]` the source file already has is what this pipeline
    clusters and plots with.
    """
    adata = sc.read_h5ad(cfg.h5ad_path)

    cell_states = adata.obs["cell_states"].astype(str)
    is_vcm = cell_states.str.startswith("vCM") & (cell_states != "vCM0")
    vcm = adata[is_vcm].copy()
    del adata

    if "X_pca" not in vcm.obsm:
        raise ValueError(
            "Source h5ad has no existing 'X_pca' in .obsm -- the manuscript's stated "
            "method requires reusing the existing PCA representation, not computing a new one."
        )
    print(f"[load] {vcm.n_obs} vCM nuclei (vCM0 excluded), {vcm.n_vars} genes, "
          f"existing PCA with {vcm.obsm['X_pca'].shape[1]} components")
    return vcm


def extract_raw_counts(vcm: AnnData) -> AnnData:
    """Pull the untouched, full-gene raw-count AnnData out of `vcm.raw` for
    pseudobulk work. This is a one-time snapshot taken right after loading,
    before anything else touches `vcm` -- pseudobulk code operates on this
    object exclusively and never on `vcm` itself.
    """
    raw_counts = vcm.raw.to_adata()
    raw_counts.obs = vcm.obs.copy()

    values = raw_counts.X.data if sparse.issparse(raw_counts.X) else np.asarray(raw_counts.X).ravel()
    frac_non_integer = np.mean(np.abs(values - np.round(values)) > 1e-8)
    if frac_non_integer > 0:
        warnings.warn(
            f"{frac_non_integer:.1%} of values in raw_counts.X are non-integer -- "
            "this does not look like raw counts. Check the .raw slot of the source h5ad."
        )
    return raw_counts


# =============================================================================
# Step 2: Donor-mixing check (kNN label entropy) -- reported, not gating
# =============================================================================
def knn_label_entropy(adata: AnnData, label_key: str, use_rep: str, k: int = 30,
                       random_state: int = 0) -> np.ndarray:
    """Per-cell entropy of `label_key` among its k nearest neighbors in
    `use_rep`. Low entropy = neighbors mostly share one label (e.g. one
    donor dominates a neighborhood); high entropy = well-mixed.
    """
    X = adata.obsm[use_rep]
    labels = adata.obs[label_key].astype(str).values

    nn = NearestNeighbors(n_neighbors=k + 1)
    nn.fit(X)
    neighbor_idx = nn.kneighbors(X, return_distance=False)[:, 1:]

    entropies = np.empty(X.shape[0])
    for i, idxs in enumerate(neighbor_idx):
        probs = pd.Series(labels[idxs]).value_counts(normalize=True)
        entropies[i] = entropy(probs)
    return entropies


def report_cluster_donor_mixing(adata: AnnData, cluster_key: str, outdir: Path,
                                 use_rep: str = "X_pca", k: int = 30,
                                 random_state: int = 0) -> pd.DataFrame:
    """Per-cluster donor-mixing diagnostic, combining two independent checks:
      - composition: what fraction of each cluster comes from its single
        largest-contributing donor (flags a cluster that is really "one
        donor's cells" rather than a shared biological state)
      - kNN label entropy: for each cell, how mixed are its neighbors'
        donor identities in `use_rep` (low entropy = a neighborhood
        dominated by one donor, independent of cluster boundaries)
    Neither check is used to gate or alter the clustering -- this answers
    the manuscript's own "check donor mixing" to-do item as a reported
    diagnostic alongside the existing-PCA-based clustering.
    """
    comp = pd.crosstab(adata.obs[cluster_key], adata.obs["donor_id"])
    donor_frac = comp.div(comp.sum(axis=1), axis=0)

    entropies = knn_label_entropy(adata, label_key="donor_id", use_rep=use_rep,
                                   k=k, random_state=random_state)
    adata.obs["donor_knn_entropy"] = entropies
    mean_entropy_per_cluster = adata.obs.groupby(cluster_key, observed=True)["donor_knn_entropy"].mean()

    summary = pd.DataFrame({
        "n_cells": comp.sum(axis=1),
        "n_donors_present": (comp > 0).sum(axis=1),
        "top_donor_fraction": donor_frac.max(axis=1).round(3),
        "mean_donor_knn_entropy": mean_entropy_per_cluster.round(3),
    })
    print("Per-cluster donor mixing summary:")
    print(summary)
    summary.to_csv(outdir / "cluster_donor_mixing_summary.csv")

    suspect = summary[summary["top_donor_fraction"] > 0.5]
    if len(suspect):
        warnings.warn(
            f"Clusters {list(suspect.index)} are each >50% dominated by a single donor -- "
            "inspect these before trusting them as biological subpopulations."
        )
    return summary


# =============================================================================
# Step 3: Leiden parameter sweep on the EXISTING PCA representation
# =============================================================================
def leiden_parameter_sweep(vcm: AnnData, cfg: Config) -> pd.DataFrame:
    """Sweep n_neighbors x resolution using the existing `X_pca` already on
    `vcm` (default `use_rep` for sc.pp.neighbors). Silhouette is computed
    on X_pca, matching "silhouette scores were calculated in PCA space" in
    Methods, and capped to `silhouette_sample_size` cells, since
    silhouette_score is O(n^2): at n=60,000 that's the difference between
    ~0.3s and ~27s per call, and this loop calls it once per
    (n_neighbors, resolution) combination. UMAP is never touched here --
    the manuscript's stated method never recomputes it for this subset.
    """
    results = []
    for nn in cfg.n_neighbors_sweep:
        sc.pp.neighbors(vcm, n_neighbors=nn, n_pcs=cfg.final_n_pcs,
                         random_state=cfg.random_state)

        for res in cfg.resolution_sweep:
            key = f"leiden_nn{nn}_res{str(res).replace('.', '')}"
            sc.tl.leiden(
                vcm, resolution=res, key_added=key,
                flavor="igraph", n_iterations=2, directed=False,
                random_state=cfg.random_state,
            )
            sample_size = min(cfg.silhouette_sample_size, vcm.n_obs)
            score = silhouette_score(
                vcm.obsm["X_pca"][:, :cfg.final_n_pcs], vcm.obs[key],
                sample_size=sample_size, random_state=cfg.random_state,
            )
            n_clusters = vcm.obs[key].nunique()
            results.append({
                "n_neighbors": nn, "resolution": res, "key": key,
                "n_clusters": n_clusters, "silhouette": round(score, 4),
            })
            print(f"  n_neighbors={nn} res={res}: {n_clusters} clusters, silhouette={score:.4f}")

    results_df = pd.DataFrame(results).sort_values("silhouette", ascending=False)
    return results_df


def finalize_clusters(vcm: AnnData, cfg: Config, cluster_key: str = "leiden_final") -> AnnData:
    """Recompute neighbors/Leiden at the chosen final parameters (still on
    the existing X_pca) so the cluster labels actually reflect a graph
    built with those exact parameters -- the original notebook picked its
    final (n_neighbors, resolution) but then plotted a UMAP left over from
    a *different* sweep iteration, so the picture shown didn't match the
    graph that produced the clusters. Per the manuscript's stated method,
    UMAP itself is still never recomputed here -- only `vcm.obsm["X_umap"]`
    (the existing atlas UMAP, sliced to this subset) is ever plotted.
    """
    sc.pp.neighbors(vcm, n_neighbors=cfg.final_n_neighbors, n_pcs=cfg.final_n_pcs,
                     random_state=cfg.random_state)
    sc.tl.leiden(
        vcm, resolution=cfg.final_resolution, key_added=cluster_key,
        flavor="igraph", n_iterations=2, directed=False,
        random_state=cfg.random_state,
    )
    return vcm


# =============================================================================
# Step 4: PPRE gene set (top-N by score)
# =============================================================================
def load_top_ppre_genes(cfg: Config) -> list[str]:
    bed = pd.read_csv(cfg.ppre_bed_path, sep="\t", comment="#", header=0)
    # Some lists (e.g. the notebook-05 list) contain a few repeated Ensembl IDs; a repeated ID makes
    # `df[gene]` return two columns and crashes the per-gene tests, so keep the first (best-ranked) row.
    top = (bed.sort_values("score", ascending=False, kind="mergesort")
              .drop_duplicates("ensembl_genes", keep="first").head(cfg.n_top_ppre_genes))   # stable: scores tie (percentiles), ties keep the file order (more PPRE sites first)
    return top["ensembl_genes"].tolist()


def load_full_ppre_gene_list(cfg: Config) -> list[str]:
    """The full candidate cPPRE-RG list (all rows in the bed file), not just the
    top-N scoring subset -- needed for the manuscript's ~99% CM-expression overlap
    figure, which is computed against the full candidate list, not the top 2000.
    """
    bed = pd.read_csv(cfg.ppre_bed_path, sep="\t", comment="#", header=0)
    return bed["ensembl_genes"].drop_duplicates().tolist()   # repeated IDs removed (see load_top_ppre_genes)


# =============================================================================
# Step 4b: Whole-atlas figures
#
# Ported from the older, superseded notebooks (Section2_Berlin_markers_ppre*)
# so every figure the manuscript cites has one home. These need the FULL atlas
# (all cell types), not just the vCM subset -- loaded here in backed mode and
# materialized only for the specific genes needed, so the full ~880k x 33k
# matrix is never densified (same reasoning as make_pseudobulk's fix).
# =============================================================================
def load_full_atlas_for_genes(cfg: Config, ensembl_ids: list[str]) -> AnnData:
    """Backed-mode load of the whole atlas, materialized only for the given genes
    (plus obs and the existing UMAP) -- keeps memory bounded regardless of how
    many of the ~880k nuclei x 33k genes the full matrix actually has.
    """
    adata = sc.read_h5ad(cfg.h5ad_path, backed="r")
    present = [g for g in ensembl_ids if g in adata.var_names]
    missing = set(ensembl_ids) - set(present)
    if missing:
        warnings.warn(f"{len(missing)} of {len(ensembl_ids)} requested genes not found in "
                       "the full atlas and will be skipped.")
    sub = adata[:, present].to_memory()
    adata.file.close()
    return sub


def _rasterize_scatter(ax) -> None:
    """Rasterize an axes' scatter points before saving to PDF. A vector PDF with
    one path per nucleus (up to ~880k of them) balloons to hundreds of MB;
    rasterizing just the point cloud (axes/labels/text stay vector) keeps file
    size proportional to pixel count instead of cell count.
    """
    for coll in ax.collections:
        coll.set_rasterized(True)


def plot_celltype_composition(cfg: Config, pdf: PdfPages) -> pd.DataFrame:
    """Per-donor cell-type composition, split by disease -- Fig. SX. Answers
    "how much does cell-type abundance vary between samples" before any
    cPPRE-specific analysis, since uneven composition could otherwise confound
    cross-cell-type comparisons.
    """
    full_atlas_obs = load_full_atlas_obs(cfg, columns=("cell_type", "donor_id", "disease"))
    counts = (full_atlas_obs[["donor_id", "cell_type", "disease"]]
              .value_counts(["donor_id", "cell_type", "disease"])
              .rename("n").reset_index())
    counts["frac"] = counts.groupby("donor_id", observed=True)["n"].transform(lambda x: x / x.sum())

    cell_order = counts["cell_type"].unique().tolist()
    diseases = list(counts["disease"].unique())

    fig, axes = plt.subplots(1, len(diseases), figsize=(4.5 * len(diseases), 6), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, dis in zip(axes, diseases):
        sub = counts[counts["disease"] == dis]
        wide = sub.pivot(index="donor_id", columns="cell_type", values="frac").fillna(0)
        wide = wide.reindex(columns=cell_order).fillna(0)
        cum = np.zeros(len(wide))
        for ct in wide.columns:
            ax.barh(wide.index, wide[ct].values, left=cum, label=ct)
            cum += wide[ct].values
        ax.set_xlim(0, 1)
        ax.set_title(str(dis), fontsize=10)
        ax.tick_params(axis="y", labelsize=6)
    axes[0].set_xlabel("Fraction of nuclei")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=min(len(cell_order), 5), fontsize=8,
               bbox_to_anchor=(0.5, -0.05))
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    counts.to_csv(cfg.outdir / "celltype_composition_by_donor.csv", index=False)

    cm_frac = counts[counts["cell_type"] == "cardiac muscle cell"]
    print("Cardiomyocyte fraction per donor, by disease group:")
    print(cm_frac.groupby("disease", observed=True)["frac"].describe().round(3).to_string())
    return counts


def plot_marker_gene_umaps(cfg: Config, vcm: AnnData, pdf: PdfPages) -> dict:
    """The manuscript's 4-control + 6-heterodimer marker gene panel (correcting
    "eight heterodimer-related genes" in the draft text -- there are only six:
    PPARA/PPARD/PPARG/RXRA/RXRB/RXRG), visualised on the existing UMAP for both
    the whole atlas (cell-type specificity) and the vCM subset (within-CM
    heterogeneity) -- Fig. SXA.
    """
    marker_ids = {}
    for symbol in cfg.marker_gene_symbols:
        ensembl_id = gene_symbol_to_ensembl(vcm, symbol)
        if ensembl_id is None:
            warnings.warn(f"Marker gene '{symbol}' not found -- skipped from UMAP panel.")
            continue
        marker_ids[symbol] = ensembl_id

    full_atlas = load_full_atlas_for_genes(cfg, list(marker_ids.values()))

    def panel(adata, title):
        n = len(marker_ids)
        ncols = 4
        nrows = -(-n // ncols)
        fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.6 * nrows))
        axes = np.atleast_1d(axes).ravel()
        for ax, (symbol, ensembl_id) in zip(axes, marker_ids.items()):
            sc.pl.umap(adata, color=ensembl_id, ax=ax, show=False, title=symbol, use_raw=False)
            _rasterize_scatter(ax)
        for ax in axes[len(marker_ids):]:
            ax.axis("off")
        fig.suptitle(title, fontsize=13)
        plt.tight_layout()
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    panel(full_atlas, "Marker gene expression -- whole atlas (cell-type specificity)")
    panel(vcm, "Marker gene expression -- vCM subset (within-CM heterogeneity)")

    return {"marker_ids": marker_ids}


def plot_marker_module_score(cfg: Config, vcm: AnnData, pdf: PdfPages) -> dict:
    """Combined 10-gene module score: by cell type (whole atlas, Fig. 3A/3C) and
    by disease (Fig. SXB) -- "in disease, the same cells continue to express the
    PPRE markers; only the magnitude of expression within the cells changes."
    """
    marker_ids = [gene_symbol_to_ensembl(vcm, s) for s in cfg.marker_gene_symbols]
    marker_ids = [g for g in marker_ids if g is not None]

    full_atlas = load_full_atlas_for_genes(cfg, marker_ids)
    full_atlas_obs = load_full_atlas_obs(cfg, columns=("cell_type", "donor_id", "disease"))
    full_atlas.obs["cell_type"] = full_atlas_obs.loc[full_atlas.obs_names, "cell_type"].values
    full_atlas.obs["disease"] = full_atlas_obs.loc[full_atlas.obs_names, "disease"].values

    sc.tl.score_genes(full_atlas, gene_list=marker_ids, score_name="marker_module_score")

    plt.figure(figsize=(9, 5))
    order = (full_atlas.obs.groupby("cell_type", observed=True)["marker_module_score"]
             .median().sort_values(ascending=False).index)
    sns.boxplot(data=full_atlas.obs, x="cell_type", y="marker_module_score", order=order, showfliers=False)
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Marker module score")
    plt.xlabel("")
    plt.title("Combined marker module score by cell type (whole atlas)")
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    sc.pl.umap(full_atlas, color="marker_module_score", ax=axes[0], show=False, title="Whole atlas")
    _rasterize_scatter(axes[0])
    cm_mask = full_atlas.obs["cell_type"] == "cardiac muscle cell"
    if cm_mask.any():
        sc.pl.umap(full_atlas[cm_mask], color="marker_module_score", ax=axes[1], show=False,
                   title="Cardiomyocytes only")
        _rasterize_scatter(axes[1])
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    diseases = full_atlas.obs["disease"].astype(str).unique()
    fig, axes = plt.subplots(1, len(diseases), figsize=(4.5 * len(diseases), 4.5))
    axes = np.atleast_1d(axes)
    vmin, vmax = full_atlas.obs["marker_module_score"].quantile([0.01, 0.99])
    for ax, dis in zip(axes, diseases):
        mask = full_atlas.obs["disease"].astype(str) == dis
        sc.pl.umap(full_atlas[mask], color="marker_module_score", ax=ax, show=False,
                   title=dis, vmin=vmin, vmax=vmax)
        _rasterize_scatter(ax)
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    return {"full_atlas_module_score": full_atlas.obs[["cell_type", "disease", "marker_module_score"]]}


def compute_cppre_cm_overlap(raw_counts: AnnData, cfg: Config, pdf: PdfPages) -> dict:
    """What fraction of the full candidate cPPRE-RG list is actually detected in
    cardiomyocytes (Fig. X, ~99%), and which genes are detected ONLY in diseased
    samples (Fig. X, the 148-gene set + its enrichment).
    """
    full_ppre_genes = load_full_ppre_gene_list(cfg)
    present = [g for g in full_ppre_genes if g in raw_counts.var_names]

    X = raw_counts[:, present].X
    detected_any = np.asarray((X > 0).sum(axis=0)).ravel() > 0
    n_detected = int(detected_any.sum())
    pct_detected = 100 * n_detected / len(full_ppre_genes)
    print(f"[cPPRE-RG x CM overlap] {n_detected} of {len(full_ppre_genes)} candidate cPPRE-RGs "
          f"detected in cardiomyocytes ({pct_detected:.1f}%).")

    disease = raw_counts.obs["disease"].astype(str)
    is_control = disease.str.contains("normal", case=False, na=False)
    X_control = raw_counts[is_control.values, :][:, present].X
    X_disease = raw_counts[~is_control.values, :][:, present].X
    detected_control = np.asarray((X_control > 0).sum(axis=0)).ravel() > 0
    detected_disease = np.asarray((X_disease > 0).sum(axis=0)).ravel() > 0
    disease_only_mask = detected_disease & ~detected_control
    disease_only_genes = [g for g, m in zip(present, disease_only_mask) if m]
    print(f"[Disease-only detection] {len(disease_only_genes)} candidate cPPRE-RGs detected "
          f"only in diseased samples, never in controls.")

    fig = plt.figure(figsize=(6, 5))
    plt.bar(["Detected in CMs", "Not detected"], [n_detected, len(full_ppre_genes) - n_detected],
            color=["#2A9D8F", "#D9D9D9"])
    plt.ylabel("Number of candidate cPPRE-RGs")
    plt.title(f"cPPRE-RG detection in cardiomyocytes\n{pct_detected:.1f}% of {len(full_ppre_genes)} candidates")
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    pd.DataFrame({"gene": disease_only_genes}).to_csv(
        cfg.outdir / "disease_only_ppre_genes.csv", index=False)

    return {"n_detected": n_detected, "pct_detected": pct_detected,
            "disease_only_genes": disease_only_genes}


def run_disease_gene_enrichment(disease_only_genes: list[str], raw_counts: AnnData, cfg: Config,
                                 pdf: PdfPages) -> pd.DataFrame | None:
    """Functional enrichment of the disease-only gene set (Fig. X). Uses gseapy's
    offline hypergeometric test (gp.enrich) against a local Reactome_2022 .gmt
    file shipped in the repo -- NOT the Enrichr web API, which needs live
    internet access that MyDRE's domain allowlist does not grant. This is a
    Python equivalent of the original R analysis (ReactomePA/clusterProfiler),
    a different engine and gene-set snapshot, so exact pathway names/statistics
    are not guaranteed to match the original R output, though the underlying
    question (is this gene set biologically coherent, or diffuse/likely-
    artifactual) is the same. Fails gracefully (warns, returns None) if the
    .gmt file is missing or gseapy isn't installed.
    """
    try:
        import gseapy as gp
    except ImportError:
        warnings.warn("gseapy not installed -- skipping disease-only gene enrichment. "
                       "Install with `pip install gseapy` to enable this step.")
        return None

    if not cfg.reactome_gmt_path.exists():
        warnings.warn(f"Reactome gene-set file not found at {cfg.reactome_gmt_path} -- "
                       "skipping disease-only gene enrichment. This file ships in the repo; "
                       "if it's missing, re-pull or regenerate it on a machine with internet "
                       "access via gseapy.get_library(name='Reactome_2022', organism='human').")
        return None

    if len(disease_only_genes) < 5:
        warnings.warn(f"Only {len(disease_only_genes)} disease-only genes -- too few for a "
                       "reliable enrichment test.")
        return None

    symbols = []
    for g in disease_only_genes:
        if g in raw_counts.var_names:
            sym = raw_counts.var.loc[g, "feature_name"] if "feature_name" in raw_counts.var else g
            symbols.append(str(sym))

    try:
        enr = gp.enrich(gene_list=symbols, gene_sets=str(cfg.reactome_gmt_path),
                         outdir=None, no_plot=True)
    except Exception as e:
        warnings.warn(f"Offline gseapy enrichment failed: {e}. Skipping disease-only gene enrichment.")
        return None

    results = enr.results.sort_values("Adjusted P-value")
    sig = results[results["Adjusted P-value"] < cfg.enrichment_padj_cutoff]
    results.to_csv(cfg.outdir / "disease_only_gene_enrichment.csv", index=False)
    print(f"Disease-only gene enrichment (offline, {cfg.reactome_gmt_path.name}): "
          f"{len(sig)} terms significant at padj<{cfg.enrichment_padj_cutoff}.")
    print(results.head(10)[["Term", "Overlap", "Adjusted P-value"]].to_string(index=False))

    top = results.head(15).iloc[::-1]
    plt.figure(figsize=(8, 6))
    plt.barh(top["Term"], -np.log10(top["Adjusted P-value"].clip(lower=1e-300)), color="#E63946")
    plt.xlabel("-log10 adjusted p-value")
    plt.title(f"Disease-only cPPRE-RG enrichment ({cfg.reactome_gmt_path.stem})")
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    return results


# =============================================================================
# Low-memory helpers (the atlas has ~2.75 million nuclei; copying it or reading its obsm/uns ran MyDRE out of memory)
# =============================================================================
def _anndata_io():
    try:
        from anndata.io import read_elem, sparse_dataset
    except ImportError:
        from anndata.experimental import read_elem, sparse_dataset
    return read_elem, sparse_dataset


def read_atlas_obs_light(cfg: Config, columns) -> pd.DataFrame:
    """Read only the requested .obs columns (and the index) of the h5ad with h5py.
    Unlike sc.read_h5ad(backed='r') this never loads .obsm / .uns, which are large for the whole atlas."""
    import h5py
    read_elem, _ = _anndata_io()
    with h5py.File(cfg.h5ad_path, "r") as f:
        g = f["obs"]
        index = np.asarray(read_elem(g[g.attrs["_index"]])).astype(str)
        data = {c: read_elem(g[c]) for c in columns}
    return pd.DataFrame(data, index=pd.Index(index))


def _control_gene_indices(means: np.ndarray, gene_idx: np.ndarray, n_bins: int = 25, ctrl_size: int = 50,
                          random_state: int = 0) -> np.ndarray:
    """Control genes as in scanpy.tl.score_genes: genes are binned by mean expression and, for every bin that holds a
    list gene, ctrl_size genes are drawn from that bin (list genes excluded)."""
    obs_avg = pd.Series(means)
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    gene_set = set(gene_idx.tolist())
    control = set()
    for cut in np.unique(obs_cut.values[gene_idx]):
        r_genes = obs_cut.index[obs_cut.values == cut]
        if ctrl_size < len(r_genes):
            r_genes = r_genes.to_series().sample(ctrl_size, random_state=random_state).index
        control.update(set(r_genes.tolist()) - gene_set)
    return np.array(sorted(control), dtype=int)


def module_score_lowmem(X, var_names, genes: list[str], chunk: int = 50_000, n_bins: int = 25,
                        ctrl_size: int = 50, random_state: int = 0) -> tuple[np.ndarray, list[str]]:
    """Same score as scanpy.tl.score_genes (mean of the list genes minus mean of binned control genes), computed in
    chunks of cells so the sparse matrix is never copied as a whole. X may be a scipy matrix, a numpy array or an
    anndata backed sparse dataset (anything that supports X[start:stop] on the rows)."""
    var_names = np.asarray(var_names).astype(str)
    pos = {g: i for i, g in enumerate(var_names)}
    present = [g for g in genes if g in pos]
    gene_idx = np.array([pos[g] for g in present], dtype=int)
    n = X.shape[0]

    def rows(s, e):
        b = X[s:e]
        return b.tocsr() if sparse.issparse(b) else np.asarray(b)

    sums = np.zeros(X.shape[1], dtype=np.float64)
    for s in range(0, n, chunk):
        sums += np.asarray(rows(s, min(s + chunk, n)).sum(axis=0), dtype=np.float64).ravel()
    ctrl_idx = _control_gene_indices(sums / n, gene_idx, n_bins, ctrl_size, random_state)
    scores = np.empty(n, dtype=np.float32)
    for s in range(0, n, chunk):
        e = min(s + chunk, n)
        b = rows(s, e)
        scores[s:e] = (np.asarray(b[:, gene_idx].mean(axis=1)).ravel() - np.asarray(b[:, ctrl_idx].mean(axis=1)).ravel())
    return scores, present


def atlas_module_score_lowmem(cfg: Config, genes: list[str], chunk: int = 50_000) -> tuple[np.ndarray, list[str]]:
    """Module score for every nucleus of the whole atlas, read from the h5ad in chunks (never loaded as a whole)."""
    import h5py
    read_elem, sparse_dataset = _anndata_io()
    with h5py.File(cfg.h5ad_path, "r") as f:
        var_names = np.asarray(read_elem(f["var"][f["var"].attrs["_index"]])).astype(str)
        return module_score_lowmem(sparse_dataset(f["X"]), var_names, genes, chunk=chunk)


def plot_top_ppre_module_by_celltype(cfg: Config, ppre_genes: list[str], pdf: PdfPages) -> dict:
    """Top-N cPPRE-RG module score by cell type (Fig. 3D) and by disease
    (Fig. SXC) across the whole atlas.
    """
    # only the obs columns and the requested genes are read, chunk by chunk (no copy of the atlas, no .uns/.obsm);
    # scores are computed with the scanpy score_genes algorithm, control genes chosen once from whole-atlas gene means
    obs = read_atlas_obs_light(cfg, ["cell_type", "donor_id", "disease"])
    scores, present = atlas_module_score_lowmem(cfg, ppre_genes)
    obs["ppre_module_score"] = scores
    plt.figure(figsize=(9, 5))
    order = (obs.groupby("cell_type", observed=True)["ppre_module_score"]
             .median().sort_values(ascending=False).index)
    sns.boxplot(data=obs, x="cell_type", y="ppre_module_score", order=order, showfliers=False)
    plt.xticks(rotation=45, ha="right")
    plt.ylabel(f"Top-{len(present)} cPPRE-RG module score")
    plt.xlabel("")
    plt.title("cPPRE-RG module score by cell type (whole atlas)")
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    diseases = obs["disease"].astype(str).unique()
    plt.figure(figsize=(8, 5))
    sns.boxplot(data=obs, x="cell_type", y="ppre_module_score", hue=obs["disease"].astype(str),
                order=order, showfliers=False)
    plt.xticks(rotation=45, ha="right")
    plt.ylabel(f"Top-{len(present)} cPPRE-RG module score")
    plt.xlabel("")
    plt.title("cPPRE-RG module score by cell type, split by disease")
    plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    return {"full_atlas_ppre_score": obs[["cell_type", "disease", "ppre_module_score"]]}


def compute_depth_corrected_score(vcm: AnnData, ppre_genes: list[str], cfg: Config,
                                   pdf: PdfPages) -> dict:
    """Single-nucleus depth-corrected cPPRE score (Fig. 3F): regress the module
    score on log-transformed n_counts and keep the residuals. This is the
    single-cell-level complement to the donor-level pseudobulk correction
    (Part A) -- a different correction applied at a different resolution, not a
    duplicate of it.
    """
    # same as sc.tl.score_genes(vcm, ...) (which scores on .raw when present) but in chunks of nuclei: the scanpy call
    # copied the whole sparse matrix (2.5 GB) and ran out of memory on MyDRE
    src = vcm.raw if vcm.raw is not None else vcm
    scores_sc, present = module_score_lowmem(src.X, src.var_names, ppre_genes, random_state=0)
    vcm.obs["ppre_module_score_sc"] = scores_sc

    log_n_counts = np.log1p(vcm.obs["n_counts"].values)
    score = vcm.obs["ppre_module_score_sc"].values
    slope, intercept = np.polyfit(log_n_counts, score, 1)
    predicted = slope * log_n_counts + intercept
    residual = score - predicted
    vcm.obs["ppre_score_depth_corrected"] = residual

    r2 = 1 - np.sum(residual ** 2) / np.sum((score - score.mean()) ** 2)
    print(f"[Depth correction] module score ~ log(n_counts): R^2 = {r2:.3f} "
          f"(fraction of single-nucleus variance attributable to depth)")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    sc.pl.umap(vcm, color="ppre_module_score_sc", ax=axes[0], show=False, title="Raw module score")
    _rasterize_scatter(axes[0])
    sc.pl.umap(vcm, color="ppre_score_depth_corrected", ax=axes[1], show=False,
               title=f"Depth-corrected (residual)\nR² removed = {r2:.2f}")
    _rasterize_scatter(axes[1])
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    return {"r2": r2, "depth_corrected_score": vcm.obs["ppre_score_depth_corrected"]}


# =============================================================================
# Step 5: Pseudobulk construction (sparse-aware -- no full densification)
# =============================================================================
def make_pseudobulk(adata: AnnData, groupby: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw counts per group. Sums are computed directly on the sparse
    matrix per group; only the small resulting pseudobulk matrix is ever
    densified. The original version of this function called `X.toarray()`
    on the FULL matrix before grouping -- for a 315,618 x 33,145 count
    matrix that allocates ~40GB for a result that only needs to be
    471 x 33,145 (~60MB). This is very likely the actual reason the full
    pipeline was too slow to run outside MyDRE.
    """
    X = adata.X
    obs = adata.obs[groupby].copy()
    obs["_pos"] = np.arange(len(obs))
    groups = obs.groupby(groupby, observed=True)["_pos"].apply(list)

    pb_rows, pb_meta_rows = [], []
    for group_key, pos in groups.items():
        summed = np.asarray(X[pos, :].sum(axis=0)).ravel()
        pb_rows.append(summed)
        keys = group_key if isinstance(group_key, tuple) else (group_key,)
        meta = dict(zip(groupby, keys))
        meta["n_cells"] = len(pos)
        pb_meta_rows.append(meta)

    pb_matrix = pd.DataFrame(np.vstack(pb_rows), columns=adata.var_names)
    pb_meta = pd.DataFrame(pb_meta_rows)
    pb_matrix.index = pb_meta.index.astype(str)
    pb_meta.index = pb_meta.index.astype(str)
    return pb_matrix, pb_meta


def compute_cpm(pb_counts: pd.DataFrame) -> pd.DataFrame:
    library_sizes = pb_counts.sum(axis=1)
    return pb_counts.div(library_sizes, axis=0) * 1e6


def compute_ppre_detection_pct(pb_cpm_ppre: pd.DataFrame, pb_meta: pd.DataFrame,
                                threshold: float) -> pd.DataFrame:
    """% of the PPRE gene set with CPM > threshold, per pseudobulk sample."""
    detected = pb_cpm_ppre > threshold
    result = pb_meta.copy()
    result["n_ppre_total"] = detected.shape[1]
    result["n_ppre_expressed"] = detected.sum(axis=1).values
    result["pct_ppre_expressed"] = detected.mean(axis=1).values * 100
    return result


# =============================================================================
# Step 5b: n_counts technical-confound diagnostic
#
# Answers the manuscript's own "n_counts: biological or technical?" open question:
# does apparent expression of housekeeping/marker genes just track sequencing depth?
# =============================================================================
def load_full_atlas_obs(cfg: Config, columns=("cell_type", "solo_score", "n_counts")) -> pd.DataFrame:
    """Read a few .obs columns for the WHOLE atlas (every cell type, not only vCM) --
    needed for the SOLO-score-by-cell-type panel. Uses backed mode so the full
    expression matrix (hundreds of thousands of nuclei x genes) is never loaded.
    """
    try:
        return read_atlas_obs_light(cfg, columns)
    except Exception as err:   # fall back to the anndata backed reader
        warnings.warn(f"light obs reader failed ({err!r}); using sc.read_h5ad(backed='r')")
        adata = sc.read_h5ad(cfg.h5ad_path, backed="r")
        obs = adata.obs[list(columns)].copy()
        adata.file.close()
        return obs


def gene_symbol_to_ensembl(raw_counts: AnnData, symbol: str) -> str | None:
    """Map an HGNC symbol to its Ensembl ID via var['feature_name']. Returns None
    (never raises) if not found, so a missing gene skips its panel with a warning
    instead of crashing the whole diagnostic report.
    """
    matches = raw_counts.var_names[raw_counts.var["feature_name"].astype(str) == symbol]
    return matches[0] if len(matches) else None


def get_gene_raw_counts(raw_counts: AnnData, ensembl_id: str) -> np.ndarray:
    col = raw_counts[:, ensembl_id].X
    return np.asarray(col.todense()).ravel() if sparse.issparse(col) else np.asarray(col).ravel()


def run_ncounts_confound_diagnostics(vcm: AnnData, raw_counts: AnnData, full_atlas_obs: pd.DataFrame,
                                      cfg: Config, cluster_key: str, pdf: PdfPages) -> dict:
    """n_counts technical-confound report: cluster/n_counts UMAPs, SOLO doublet score
    by cell type (whole atlas) and versus n_counts (vCM), housekeeping/marker gene raw
    counts versus n_counts with Spearman rho + detection %, and one flagship gene
    (default MALAT1) shown as a depth-binned density plot plus its own UMAP.
    """
    out = {}
    rng = np.random.RandomState(cfg.random_state)

    def save_fig():
        pdf.savefig(plt.gcf(), bbox_inches="tight")

    # --- UMAP by cluster and by n_counts (existing atlas UMAP, never recomputed) ---
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    sc.pl.umap(vcm, color=cluster_key, ax=axes[0], show=False, title=cluster_key)
    sc.pl.umap(vcm, color="n_counts", ax=axes[1], show=False, title="n_counts")
    plt.tight_layout()
    save_fig()
    plt.close(fig)

    # --- SOLO doublet score by cell type, WHOLE atlas (not just vCM) ---
    plt.figure(figsize=(10, 5))
    order = full_atlas_obs.groupby("cell_type", observed=True)["solo_score"].median().sort_values().index
    sns.boxplot(data=full_atlas_obs, x="cell_type", y="solo_score", order=order, showfliers=False)
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("SOLO score")
    plt.xlabel("")
    plt.title("SOLO doublet score by cell type (whole atlas)")
    plt.tight_layout()
    save_fig()
    plt.close()

    # --- SOLO score vs n_counts, within vCM ---
    n_counts_full = raw_counts.obs["n_counts"].values
    rho_solo, p_solo = stats.spearmanr(n_counts_full, raw_counts.obs["solo_score"])
    sample_idx = rng.choice(raw_counts.n_obs,
                             size=min(cfg.confound_plot_sample_size, raw_counts.n_obs), replace=False)
    plt.figure(figsize=(6, 5))
    plt.scatter(n_counts_full[sample_idx], raw_counts.obs["solo_score"].values[sample_idx],
                s=6, alpha=0.15, color="steelblue")
    plt.xscale("log")
    plt.xlabel("n_counts")
    plt.ylabel("SOLO score")
    plt.title(f"SOLO score versus n_counts\nSpearman rho = {rho_solo:.2f}, p = {p_solo:.1e}")
    plt.tight_layout()
    save_fig()
    plt.close()
    out["solo_vs_ncounts"] = (rho_solo, p_solo)

    # --- Housekeeping/marker genes: raw counts vs n_counts, with rho + detection % ---
    gene_stats = []
    for gene_symbol in cfg.confound_genes:
        ensembl_id = gene_symbol_to_ensembl(raw_counts, gene_symbol)
        if ensembl_id is None:
            warnings.warn(f"Gene symbol '{gene_symbol}' not found in var['feature_name'] -- skipped.")
            continue

        gene_counts = get_gene_raw_counts(raw_counts, ensembl_id)
        rho, p = stats.spearmanr(n_counts_full, gene_counts)
        detection_pct = 100 * np.mean(gene_counts > 0)
        gene_stats.append({"gene": gene_symbol, "ensembl_id": ensembl_id,
                            "rho_vs_n_counts": rho, "p": p, "detection_pct": detection_pct})

        sample_idx = rng.choice(len(gene_counts),
                                 size=min(cfg.confound_plot_sample_size, len(gene_counts)), replace=False)
        plt.figure(figsize=(6, 5))
        plt.scatter(n_counts_full[sample_idx], gene_counts[sample_idx], s=4, alpha=0.15, color="firebrick")
        plt.xlabel("n_counts")
        plt.ylabel(f"{gene_symbol} raw counts")
        plt.title(f"{gene_symbol} raw counts versus n_counts in cardiomyocytes\n"
                  f"Sample n = {len(sample_idx):,}, Spearman rho = {rho:.2f}, detection = {detection_pct:.1f}%")
        plt.tight_layout()
        save_fig()
        plt.close()

    gene_stats_df = pd.DataFrame(gene_stats)
    if not gene_stats_df.empty:
        gene_stats_df.to_csv(cfg.outdir / "ncounts_confound_gene_stats.csv", index=False)
    out["gene_stats"] = gene_stats_df

    # --- Flagship gene: depth-binned density plot (IQR band + binned median) + UMAP ---
    flagship_id = gene_symbol_to_ensembl(raw_counts, cfg.flagship_gene)
    if flagship_id is None:
        warnings.warn(f"Flagship gene '{cfg.flagship_gene}' not found in var['feature_name'] -- skipped.")
        return out

    flagship_counts = get_gene_raw_counts(raw_counts, flagship_id)
    rho_f, p_f = stats.spearmanr(n_counts_full, flagship_counts)
    detection_f = 100 * np.mean(flagship_counts > 0)

    n_bins = 30
    bin_edges = np.linspace(n_counts_full.min(), n_counts_full.max(), n_bins + 1)
    bin_idx = np.digitize(n_counts_full, bin_edges)
    binned = pd.DataFrame({"bin": bin_idx, "n_counts": n_counts_full, "gene_counts": flagship_counts})
    stats_per_bin = (
        binned.groupby("bin")
        .agg(n_counts_mid=("n_counts", "median"),
             median=("gene_counts", "median"),
             q25=("gene_counts", lambda s: s.quantile(0.25)),
             q75=("gene_counts", lambda s: s.quantile(0.75)))
        .dropna()
        .sort_values("n_counts_mid")
    )

    plt.figure(figsize=(6, 5))
    hb = plt.hexbin(n_counts_full, flagship_counts, gridsize=60, cmap="magma", bins="log", mincnt=1)
    plt.colorbar(hb, label="Number of nuclei per hexagon, log scale")
    plt.fill_between(stats_per_bin["n_counts_mid"], stats_per_bin["q25"], stats_per_bin["q75"],
                      color="lightblue", alpha=0.4, label="Interquartile range")
    plt.plot(stats_per_bin["n_counts_mid"], stats_per_bin["median"], color="steelblue",
              label="Binned median")
    plt.xlabel("Total counts per nucleus")
    plt.ylabel(f"{cfg.flagship_gene} raw counts")
    plt.title(f"{cfg.flagship_gene} raw counts versus total counts\n"
              f"n = {len(flagship_counts):,}, Spearman rho = {rho_f:.2f}, detection = {detection_f:.1f}%")
    plt.legend()
    plt.tight_layout()
    save_fig()
    plt.close()

    vcm.obs["_flagship_log1p"] = np.log1p(flagship_counts)
    plt.figure(figsize=(6, 5))
    sc.pl.umap(vcm, color="_flagship_log1p", show=False,
               title=f"{cfg.flagship_gene} expression in cardiomyocytes\nDisplayed nuclei = {vcm.n_obs:,}")
    save_fig()
    plt.close()
    del vcm.obs["_flagship_log1p"]

    out["flagship_gene_stats"] = {"gene": cfg.flagship_gene, "ensembl_id": flagship_id,
                                   "rho_vs_n_counts": rho_f, "p": p_f, "detection_pct": detection_f}
    return out


# =============================================================================
# Step 5b2: Cluster characterization
#
# A cluster with a "significant" pseudobulk effect is only worth reporting as a
# real finding if it's also a coherent biological population -- not just a label
# from one specific Leiden run. Two checks: does it correspond to a substate
# already annotated in the source atlas (cell_states), and does it carry a marker
# -gene identity (the manuscript's own PPAR/RXR/fatty-acid-oxidation gene set,
# plus an unbiased top-DE-genes scan) beyond just the PPRE module score itself?
# =============================================================================
def characterize_clusters(vcm: AnnData, cfg: Config, cluster_key: str, pdf: PdfPages) -> dict:
    out = {}

    def save_fig():
        pdf.savefig(plt.gcf(), bbox_inches="tight")

    def add_text_page(title, text, fontsize=8):
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, title, fontsize=13, fontweight="bold", va="top")
        fig.text(0.04, 0.90, text, fontsize=fontsize, va="top", family="monospace")
        plt.axis("off")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    # --- 0. QC sanity check: is a cluster with a PPRE effect just low-quality/stressed
    #        nuclei, rather than a real substate? A cluster with unusual n_counts,
    #        n_genes, percent_mito, percent_ribo, or solo_score relative to the rest
    #        should be treated with far more suspicion than one with ordinary QC.
    qc_cols = [c for c in ["n_counts", "n_genes", "percent_mito", "percent_ribo", "solo_score"]
               if c in vcm.obs.columns]
    if qc_cols:
        qc_summary = vcm.obs.groupby(cluster_key, observed=True)[qc_cols].median()
        print("Per-cluster QC metric medians -- a cluster far outside the rest here "
              "(especially high percent_mito or solo_score) may be a low-quality/stressed "
              "population rather than a genuine substate, regardless of its PPRE effect:")
        print(qc_summary.round(4).to_string())
        qc_summary.to_csv(cfg.outdir / "cluster_qc_metrics_median.csv")

        fig, axes = plt.subplots(1, len(qc_cols), figsize=(4 * len(qc_cols), 4))
        axes = np.atleast_1d(axes)
        for ax, col in zip(axes, qc_cols):
            sns.boxplot(data=vcm.obs, x=cluster_key, y=col, ax=ax, showfliers=False)
            ax.set_title(col)
        plt.tight_layout()
        save_fig()
        plt.close(fig)
        out["qc_summary"] = qc_summary
    else:
        warnings.warn("None of the expected QC columns (n_counts, n_genes, percent_mito, "
                       "percent_ribo, solo_score) were found on vcm.obs -- skipping QC check.")

    # --- 1. Crosswalk against the atlas's own pre-existing substate annotation ---
    crosstab = pd.crosstab(vcm.obs[cluster_key], vcm.obs["cell_states"])
    crosstab_frac = crosstab.div(crosstab.sum(axis=1), axis=0)
    crosstab.to_csv(cfg.outdir / "cluster_vs_cell_states_crosstab.csv")
    crosstab_frac.round(3).to_csv(cfg.outdir / "cluster_vs_cell_states_crosstab_fraction.csv")

    print("Crosswalk: new cluster composition by pre-existing cell_states label "
          "(fraction of each new cluster's cells carrying each original atlas label) -- "
          "a cluster dominated by one pre-existing label is arguably the same population "
          "under a new name; a cluster split across many pre-existing labels is more "
          "likely a novel split, or noise, from this specific reclustering:")
    print(crosstab_frac.round(3).to_string())

    plt.figure(figsize=(10, 5))
    sns.heatmap(crosstab_frac, cmap="viridis", annot=True, fmt=".2f")
    plt.xlabel("Pre-existing cell_states label (source atlas)")
    plt.ylabel(cluster_key)
    plt.title("New cluster composition versus pre-existing cardiomyocyte substate annotation")
    plt.tight_layout()
    save_fig()
    plt.close()
    add_text_page("Crosswalk: new cluster vs. pre-existing cell_states (fraction of cluster)",
                  crosstab_frac.round(3).to_string())
    out["crosstab"] = crosstab
    out["crosstab_frac"] = crosstab_frac

    # --- 2. Manuscript's own PPAR/RXR/fatty-acid-oxidation marker genes, per cluster ---
    marker_ids = {}
    for symbol in cfg.marker_gene_symbols:
        ensembl_id = gene_symbol_to_ensembl(vcm, symbol)
        if ensembl_id is None:
            warnings.warn(f"Marker gene '{symbol}' not found in var['feature_name'] -- skipped.")
            continue
        marker_ids[symbol] = ensembl_id

    if marker_ids:
        marker_expr = pd.DataFrame(index=vcm.obs_names)
        for symbol, ensembl_id in marker_ids.items():
            col = vcm[:, ensembl_id].X
            marker_expr[symbol] = np.asarray(col.todense()).ravel() if sparse.issparse(col) else np.asarray(col).ravel()
        marker_expr[cluster_key] = vcm.obs[cluster_key].values
        marker_means = marker_expr.groupby(cluster_key, observed=True).mean()
        marker_means.to_csv(cfg.outdir / "cluster_marker_gene_means.csv")

        print("\nMean expression of PPAR/RXR/fatty-acid-oxidation marker genes per cluster "
              "(does the cluster with an elevated PPRE score also show elevated expression "
              "of the genes that define the PPRE program itself, not just its downstream targets?):")
        print(marker_means.round(3).to_string())

        plt.figure(figsize=(8, 5))
        sns.heatmap(marker_means, cmap="magma", annot=True, fmt=".2f")
        plt.xlabel("Marker gene")
        plt.ylabel(cluster_key)
        plt.title("PPAR/RXR/fatty-acid-oxidation marker gene expression per cluster")
        plt.tight_layout()
        save_fig()
        plt.close()
        add_text_page("Marker gene means per cluster", marker_means.round(3).to_string())
        out["marker_means"] = marker_means

    # --- 3. Unbiased top differentially-expressed genes per cluster (Wilcoxon vs. rest) ---
    sc.tl.rank_genes_groups(vcm, groupby=cluster_key, method="wilcoxon", use_raw=False)
    top_genes = {}
    for cl in sorted(vcm.obs[cluster_key].unique(), key=int):
        names = vcm.uns["rank_genes_groups"]["names"][cl][:cfg.n_top_de_genes]
        lfc = vcm.uns["rank_genes_groups"]["logfoldchanges"][cl][:cfg.n_top_de_genes]
        padj = vcm.uns["rank_genes_groups"]["pvals_adj"][cl][:cfg.n_top_de_genes]
        symbols = vcm.var.loc[names, "feature_name"].values if "feature_name" in vcm.var else names
        df = pd.DataFrame({"ensembl": names, "symbol": symbols, "log2FC": lfc, "padj": padj})
        top_genes[cl] = df
        df.to_csv(cfg.outdir / f"cluster_{cl}_top_markers.csv", index=False)
        add_text_page(f"Top {cfg.n_top_de_genes} marker genes for cluster {cl} (Wilcoxon vs. rest)",
                      df.to_string(index=False))

    print(f"\nTop {cfg.n_top_de_genes} marker genes per cluster saved as cluster_<N>_top_markers.csv -- "
          "check whether the cluster(s) with a robust PPRE effect also have a coherent, "
          "nameable top-marker-gene identity, or just noisy/housekeeping genes at the top.")
    out["top_genes"] = top_genes

    return out


# =============================================================================
# Step 5c: Reusable mixed-model fit (shared by the main analysis and the
# clustering-robustness check, so both use identical statistics)
# =============================================================================
def fit_cluster_mixed_model(pbB_meta: pd.DataFrame, cluster_key: str, min_group_n: int) -> dict:
    """Fit the donor-random-intercept mixed model (PPRE score ~ cluster + disease,
    grouped by donor) plus paired post-hoc Wilcoxon tests vs. the reference cluster.
    Pure computation, no file/plot I/O -- callers decide what to save.
    """
    model_df = pbB_meta.copy()
    model_df[cluster_key] = model_df[cluster_key].astype(str)
    model_df["donor_id"] = model_df["donor_id"].astype(str)

    # Sort numerically, not lexicographically -- cluster labels are strings, and
    # sorted(["0",...,"10","2"]) puts "10" before "2".
    reference_cluster = sorted(model_df[cluster_key].unique(), key=int)[0]
    mixed_model = smf.mixedlm(
        f"PPRE_mean_expression ~ C({cluster_key}, Treatment(reference='{reference_cluster}')) "
        "+ C(disease, Treatment(reference='normal'))",
        data=model_df, groups=model_df["donor_id"],
    )
    mixed_result = mixed_model.fit(reml=True)
    convergence_check = None
    if not mixed_result.converged:
        alt_result = mixed_model.fit(reml=True, method=["lbfgs"])
        convergence_check = pd.DataFrame({
            "coef_default": mixed_result.params, "coef_lbfgs": alt_result.params,
            "p_default": mixed_result.pvalues, "p_lbfgs": alt_result.pvalues,
        })

    # "Group Var" is the donor random-intercept variance, not a fixed effect -- the
    # 2**coef-1 "% CPM change" transform and its p-value are meaningless for it.
    is_variance_row = mixed_result.params.index == "Group Var"
    effect_sizes = pd.DataFrame({"coef": mixed_result.params, "p": mixed_result.pvalues})
    effect_sizes["approx_pct_CPM_change"] = np.where(
        is_variance_row, np.nan, (2 ** effect_sizes["coef"] - 1) * 100
    )

    other_clusters = sorted((c for c in model_df[cluster_key].unique() if c != reference_cluster), key=int)
    pairwise_pvals, pairwise_labels, pairwise_n = [], [], []
    for cl in other_clusters:
        ref_vals = model_df.loc[model_df[cluster_key] == reference_cluster,
                                 ["donor_id", "PPRE_mean_expression"]].set_index("donor_id")
        cmp_vals = model_df.loc[model_df[cluster_key] == cl,
                                 ["donor_id", "PPRE_mean_expression"]].set_index("donor_id")
        paired = ref_vals.join(cmp_vals, lsuffix="_ref", rsuffix="_cmp", how="inner")
        if len(paired) < min_group_n:
            continue
        stat, p = stats.wilcoxon(paired["PPRE_mean_expression_cmp"], paired["PPRE_mean_expression_ref"])
        pairwise_pvals.append(p)
        pairwise_labels.append(f"cluster_{cl}_vs_{reference_cluster}")
        pairwise_n.append(len(paired))

    pairwise_results = None
    if pairwise_pvals:
        reject, padj, _, _ = multipletests(pairwise_pvals, method="fdr_bh")
        pairwise_results = pd.DataFrame({
            "contrast": pairwise_labels, "n_paired_donors": pairwise_n,
            "p_raw": pairwise_pvals, "p_adj_BH": padj, "significant": reject,
        })

    return {
        "reference_cluster": reference_cluster,
        "mixed_result": mixed_result,
        "effect_sizes": effect_sizes,
        "pairwise_results": pairwise_results,
        "convergence_check": convergence_check,
    }


# =============================================================================
# Step 6: Pseudobulk statistics
#   Part A: donor-level (no cluster split)
#   Part B: donor x cluster, with explicit retention/representation reporting
#   Part C: mixed-effects model (donor random intercept) + paired post-hoc
# =============================================================================
def run_pseudobulk_analysis(raw_counts: AnnData, ppre_genes: list[str], cfg: Config,
                             cluster_key: str, pdf: PdfPages) -> dict:
    donor_condition = raw_counts.obs[["donor_id", "disease"]].drop_duplicates()
    dup_donors = donor_condition["donor_id"][donor_condition["donor_id"].duplicated()].unique()
    if len(dup_donors):
        raise ValueError(
            f"donor_id(s) {list(dup_donors)} map to more than one 'disease' value in .obs -- "
            "disease is expected to be a donor-level attribute. Merging pseudobulk metadata "
            "against this would silently duplicate rows for these donors and corrupt every "
            "downstream statistic. Fix the inconsistent metadata before proceeding."
        )
    out = {}

    def save_fig():
        pdf.savefig(plt.gcf(), bbox_inches="tight")

    def add_text_page(title, text, fontsize=8):
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, title, fontsize=13, fontweight="bold", va="top")
        fig.text(0.04, 0.90, text, fontsize=fontsize, va="top", family="monospace")
        plt.axis("off")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    # ---- Part A: donor-level pseudobulk ----
    pbA_counts, pbA_meta = make_pseudobulk(raw_counts, groupby=["donor_id"])
    pbA_meta = pbA_meta.merge(donor_condition, on="donor_id", how="left")
    pbA_meta.index = pbA_counts.index

    ppre_present = [g for g in ppre_genes if g in pbA_counts.columns]
    missing = set(ppre_genes) - set(ppre_present)
    if missing:
        print(f"[PPRE gene set] {len(missing)} of {len(ppre_genes)} requested genes "
              f"not found in the dataset and will be skipped.")

    pbA_cpm = compute_cpm(pbA_counts)
    pbA_logcpm = np.log2(pbA_cpm[ppre_present] + 1)
    pbA_meta["PPRE_mean_expression"] = pbA_logcpm.mean(axis=1)

    rho_A, p_A = stats.spearmanr(pbA_meta["n_cells"], pbA_meta["PPRE_mean_expression"])
    print(f"[Donor-level] Spearman rho(PPRE score, n_cells) = {rho_A:.3f}, p = {p_A:.2e}")

    plt.figure(figsize=(6, 5))
    sns.scatterplot(data=pbA_meta, x="n_cells", y="PPRE_mean_expression", hue="disease", alpha=0.8)
    plt.xscale("log")
    plt.xlabel("Nuclei per donor pseudobulk")
    plt.ylabel("Mean PPRE expression [log2(CPM+1)]")
    plt.title(f"Donor-level PPRE score vs. pseudobulk depth\nrho={rho_A:.2f}, p={p_A:.1e}")
    plt.tight_layout()
    save_fig()
    plt.close()

    pbA_meta.to_csv(cfg.outdir / "pseudobulk_donor_level_PPRE_scores.csv", index=False)
    out["pbA_meta"] = pbA_meta
    out["depth_confound_donor_level"] = (rho_A, p_A)

    # ---- Part B: donor x cluster pseudobulk, with retention reporting ----
    pbB_counts_raw, pbB_meta_raw = make_pseudobulk(raw_counts, groupby=["donor_id", cluster_key])
    pbB_meta_raw = pbB_meta_raw.merge(donor_condition, on="donor_id", how="left")
    pbB_meta_raw.index = pbB_counts_raw.index

    # observed=False here is deliberate: a cluster that loses every one of its
    # pseudobulks to the MIN_CELLS filter should still show up with n_after=0,
    # not silently disappear from the retention table.
    n_before = pbB_meta_raw.groupby(cluster_key, observed=False).size()
    keep = pbB_meta_raw["n_cells"] >= cfg.min_cells_per_pseudobulk
    pbB_counts = pbB_counts_raw.loc[keep].copy()
    pbB_meta = pbB_meta_raw.loc[keep].copy()
    n_after = pbB_meta.groupby(cluster_key, observed=False).size()

    retention = pd.DataFrame({"n_before": n_before, "n_after": n_after}).fillna(0).astype(int)
    retention["pct_retained"] = (100 * retention["n_after"] / retention["n_before"]).round(1)
    print(f"Pseudobulk retention per cluster (n_cells >= {cfg.min_cells_per_pseudobulk}):")
    print(retention)

    if pbB_meta.empty:
        raise ValueError(
            f"Every donor x cluster pseudobulk was dropped by the "
            f"min_cells_per_pseudobulk={cfg.min_cells_per_pseudobulk} filter (see retention "
            "table above) -- there is nothing left for Part B/C. Lower the threshold or check "
            "that `cluster_key` and `raw_counts` actually line up."
        )
    retention.to_csv(cfg.outdir / "pseudobulk_cluster_retention.csv")
    add_text_page("Part B: Pseudobulk retention per cluster", retention.to_string())

    for cluster, n in n_after.items():
        if n < cfg.min_group_n:
            warnings.warn(
                f"Cluster {cluster} has only {n} donor-pseudobulks after filtering -- "
                "treat any statistics for it as exploratory, and check whether it's a "
                "low-depth/technical group rather than a distinct CM population."
            )

    disease_by_cluster = pd.crosstab(pbB_meta[cluster_key], pbB_meta["disease"])
    disease_by_cluster.to_csv(cfg.outdir / "pseudobulk_cluster_disease_representation.csv")
    add_text_page("Part B: Disease representation per cluster after filtering",
                  disease_by_cluster.to_string())
    for cluster, row in disease_by_cluster.iterrows():
        present = row[row > 0].index.tolist()
        if len(present) <= 1:
            warnings.warn(f"Cluster {cluster} contains only {present} after filtering -- "
                           "no disease contrast is possible for it.")

    ppre_present_B = [g for g in ppre_genes if g in pbB_counts.columns]
    pbB_cpm = compute_cpm(pbB_counts)
    pbB_logcpm = np.log2(pbB_cpm[ppre_present_B] + 1)
    pbB_meta["PPRE_mean_expression"] = pbB_logcpm.mean(axis=1)

    ppre_detection = compute_ppre_detection_pct(
        pbB_cpm[ppre_present_B], pbB_meta, threshold=cfg.cpm_detection_threshold
    )
    ppre_detection.to_csv(cfg.outdir / "pseudobulk_ppre_detection_pct.csv", index=False)

    # cfg.cpm_detection_threshold is otherwise a single hardcoded number with no
    # justification behind it. Show the per-cluster detection percentage across a
    # range of thresholds instead -- if cluster rank order barely moves, the
    # conclusion doesn't depend on which exact threshold was picked.
    threshold_rows = []
    for t in cfg.detection_threshold_sweep:
        det_t = compute_ppre_detection_pct(pbB_cpm[ppre_present_B], pbB_meta, threshold=t)
        per_cluster = det_t.groupby(cluster_key, observed=True)["pct_ppre_expressed"].mean()
        for cl, val in per_cluster.items():
            threshold_rows.append({cluster_key: cl, "threshold_cpm": t, "mean_pct_ppre_expressed": val})
    threshold_df = pd.DataFrame(threshold_rows)
    threshold_pivot = threshold_df.pivot(index=cluster_key, columns="threshold_cpm",
                                          values="mean_pct_ppre_expressed")
    threshold_pivot.to_csv(cfg.outdir / "ppre_detection_threshold_sensitivity.csv")
    print(f"PPRE detection % across CPM thresholds {cfg.detection_threshold_sweep} "
          f"(currently using {cfg.cpm_detection_threshold}) -- check that cluster rank "
          f"order is stable regardless of the exact threshold chosen:")
    print(threshold_pivot.round(1).to_string())
    add_text_page(f"Detection-threshold sensitivity (CPM thresholds {cfg.detection_threshold_sweep})",
                  threshold_pivot.round(1).to_string())

    plt.figure(figsize=(7, 5))
    for cl in threshold_pivot.index:
        plt.plot(threshold_pivot.columns, threshold_pivot.loc[cl], marker="o", label=f"Cluster {cl}")
    plt.xlabel("CPM detection threshold")
    plt.ylabel("Mean % PPRE genes expressed")
    plt.title("Detection-threshold sensitivity by cluster")
    plt.legend(fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    save_fig()
    plt.close()

    out["detection_threshold_sensitivity"] = threshold_pivot

    rho_B, p_B = stats.spearmanr(pbB_meta["n_cells"], pbB_meta["PPRE_mean_expression"])
    print(f"[Donor x cluster] Spearman rho(PPRE score, n_cells) = {rho_B:.3f}, p = {p_B:.2e}")

    per_cluster_depth = []
    for cl, sub in pbB_meta.groupby(cluster_key, observed=True):
        if len(sub) < cfg.min_group_n:
            continue
        rho_cl, p_cl = stats.spearmanr(sub["n_cells"], sub["PPRE_mean_expression"])
        per_cluster_depth.append({"cluster": cl, "n": len(sub), "rho": rho_cl, "p_raw": p_cl})
    if per_cluster_depth:
        per_cluster_depth = pd.DataFrame(per_cluster_depth)
        per_cluster_depth["p_adj_BH"] = multipletests(per_cluster_depth["p_raw"], method="fdr_bh")[1]
        print("Per-cluster depth-confound check (Simpson's-paradox guard -- a pooled rho can hide "
              "a strong depth relationship inside one specific cluster):")
        print(per_cluster_depth.to_string(index=False))
        per_cluster_depth.to_csv(cfg.outdir / "pseudobulk_per_cluster_depth_confound.csv", index=False)
        add_text_page("Part B: Per-cluster depth-confound check (Spearman, BH-adjusted)",
                      per_cluster_depth.to_string(index=False))
        out["per_cluster_depth"] = per_cluster_depth

    plt.figure(figsize=(9, 5))
    sns.boxplot(data=pbB_meta, x=cluster_key, y="PPRE_mean_expression", color="white", showfliers=False)
    sns.stripplot(data=pbB_meta, x=cluster_key, y="PPRE_mean_expression", hue="disease", dodge=True,
                  size=4, alpha=0.8)
    plt.xlabel("Cardiomyocyte cluster")
    plt.ylabel("Mean PPRE expression [log2(CPM+1)]")
    plt.title(f"Pseudobulk PPRE expression per CM cluster (n_cells >= {cfg.min_cells_per_pseudobulk})")
    plt.legend(title="Disease", bbox_to_anchor=(1.02, 1), loc="upper left")
    sns.despine()
    plt.tight_layout()
    save_fig()
    plt.close()

    pbB_meta.to_csv(cfg.outdir / "pseudobulk_donor_cluster_PPRE_scores.csv", index=False)
    out["pbB_meta"] = pbB_meta
    out["ppre_detection"] = ppre_detection
    out["depth_confound_cluster_level"] = (rho_B, p_B)

    # ---- Part C: mixed-effects model + paired post-hoc ----
    fit = fit_cluster_mixed_model(pbB_meta, cluster_key, cfg.min_group_n)
    mixed_result = fit["mixed_result"]
    effect_sizes = fit["effect_sizes"]
    pairwise_results = fit["pairwise_results"]

    if fit["convergence_check"] is not None:
        warnings.warn(
            "Mixed model did not converge cleanly (MLE may be on the boundary of the "
            "parameter space) -- refitting with an alternative optimizer as a robustness "
            "check; if effect sizes/p-values barely move, the original fit can be trusted "
            "despite the warning."
        )
        print("Convergence robustness check (default optimizer vs. lbfgs):")
        print(fit["convergence_check"].round(4).to_string())
        fit["convergence_check"].to_csv(cfg.outdir / "pseudobulk_mixedlm_convergence_check.csv")
        out["convergence_check"] = fit["convergence_check"]

    with open(cfg.outdir / "pseudobulk_mixedlm_summary.txt", "w") as f:
        f.write(mixed_result.summary().as_text())
    add_text_page("Part C: Mixed-effects model (donor random intercept)",
                  mixed_result.summary().as_text(), fontsize=6)

    effect_sizes.to_csv(cfg.outdir / "pseudobulk_mixedlm_effect_sizes.csv")
    add_text_page(
        "Part C: Mixed model effect sizes (approx. % CPM change; "
        "'Group Var' is the donor random-intercept variance, not a fixed effect)",
        effect_sizes.round(4).to_string(),
    )

    if pairwise_results is not None:
        pairwise_results.to_csv(cfg.outdir / "pseudobulk_cluster_PPRE_pairwise_tests.csv", index=False)
        add_text_page("Part C: Paired post-hoc tests vs. reference cluster (Wilcoxon, BH-adjusted)",
                      pairwise_results.to_string(index=False))
        out["pairwise_results"] = pairwise_results

    out["mixed_result"] = mixed_result
    out["effect_sizes"] = effect_sizes
    return out


# =============================================================================
# Step 6b: Clustering robustness check
#
# Leiden cluster numbers are not guaranteed to refer to the same population of
# cells across two separate graph-construction choices. Comparing a "cluster 3"
# effect between an n_neighbors=20 and an n_neighbors=40 run at face value can
# silently compare two different partitions of the data. This check makes that
# explicit: cell-level overlap (Adjusted Rand Index + per-cluster best match)
# plus a side-by-side effect-size table matched by that overlap, not by label.
# =============================================================================
def check_clustering_robustness(vcm: AnnData, raw_counts: AnnData, ppre_genes: list[str], cfg: Config,
                                 primary_key: str, primary_effect_sizes: pd.DataFrame,
                                 pdf: PdfPages) -> dict:
    out = {}
    alt_nn = cfg.robustness_alt_n_neighbors
    alt_key = f"leiden_alt_nn{alt_nn}"

    sc.pp.neighbors(vcm, n_neighbors=alt_nn, n_pcs=cfg.final_n_pcs, random_state=cfg.random_state)
    sc.tl.leiden(vcm, resolution=cfg.final_resolution, key_added=alt_key,
                 flavor="igraph", n_iterations=2, directed=False, random_state=cfg.random_state)

    primary_labels = vcm.obs[primary_key].astype(str)
    alt_labels = vcm.obs[alt_key].astype(str)
    ari = adjusted_rand_score(primary_labels, alt_labels)

    overlap = pd.crosstab(primary_labels, alt_labels)
    overlap_frac = overlap.div(overlap.sum(axis=1), axis=0)
    match_table = pd.DataFrame({
        "n_cells": overlap.sum(axis=1),
        "best_match_alt_cluster": overlap_frac.idxmax(axis=1),
        "overlap_fraction": overlap_frac.max(axis=1).round(3),
    })

    print(f"Adjusted Rand Index between {primary_key} (nn={cfg.final_n_neighbors}) and "
          f"{alt_key} (nn={alt_nn}), both at resolution={cfg.final_resolution}: {ari:.3f}")
    print("Per-cluster best match in the alternative clustering, by cell overlap "
          "(a low overlap_fraction means this cluster's membership is unstable to the "
          "n_neighbors choice -- do not report an effect attributed to it alone):")
    print(match_table.to_string())
    match_table.to_csv(cfg.outdir / f"clustering_robustness_overlap_nn{alt_nn}.csv")

    def add_text_page(title, text, fontsize=8):
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, title, fontsize=13, fontweight="bold", va="top")
        fig.text(0.04, 0.90, text, fontsize=fontsize, va="top", family="monospace")
        plt.axis("off")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    add_text_page(
        f"Clustering robustness: ARI = {ari:.3f} between nn={cfg.final_n_neighbors} "
        f"and nn={alt_nn} (resolution={cfg.final_resolution})",
        match_table.to_string(),
    )

    # Rebuild donor x alt-cluster pseudobulk and fit the same mixed model on it.
    raw_counts_alt = raw_counts.copy()
    raw_counts_alt.obs[alt_key] = raw_counts_alt.obs.index.map(vcm.obs[alt_key])
    donor_condition = raw_counts.obs[["donor_id", "disease"]].drop_duplicates()

    pbB_counts_raw, pbB_meta_raw = make_pseudobulk(raw_counts_alt, groupby=["donor_id", alt_key])
    pbB_meta_raw = pbB_meta_raw.merge(donor_condition, on="donor_id", how="left")
    pbB_meta_raw.index = pbB_counts_raw.index
    keep = pbB_meta_raw["n_cells"] >= cfg.min_cells_per_pseudobulk
    pbB_counts = pbB_counts_raw.loc[keep].copy()
    pbB_meta = pbB_meta_raw.loc[keep].copy()

    ppre_present = [g for g in ppre_genes if g in pbB_counts.columns]
    pbB_cpm = compute_cpm(pbB_counts)
    pbB_meta["PPRE_mean_expression"] = np.log2(pbB_cpm[ppre_present] + 1).mean(axis=1)

    alt_fit = fit_cluster_mixed_model(pbB_meta, alt_key, cfg.min_group_n)
    alt_effect_sizes = alt_fit["effect_sizes"]
    primary_ref = sorted(primary_labels.unique(), key=int)[0]
    alt_ref = alt_fit["reference_cluster"]

    def pct_change_for(effect_sizes: pd.DataFrame, key: str, ref: str, cluster: str):
        if cluster == ref:
            return 0.0, np.nan  # a cluster compared against itself, by definition
        param = f"C({key}, Treatment(reference='{ref}'))[T.{cluster}]"
        if param not in effect_sizes.index:
            return np.nan, np.nan
        return effect_sizes.loc[param, "approx_pct_CPM_change"], effect_sizes.loc[param, "p"]

    comparison_rows = []
    for cl, row in match_table.iterrows():
        alt_cl = row["best_match_alt_cluster"]
        primary_pct, primary_p = pct_change_for(primary_effect_sizes, primary_key, primary_ref, cl)
        alt_pct, alt_p = pct_change_for(alt_effect_sizes, alt_key, alt_ref, alt_cl)
        comparison_rows.append({
            "primary_cluster": cl,
            "best_match_alt_cluster": alt_cl,
            "cell_overlap_fraction": row["overlap_fraction"],
            "primary_pct_CPM_change": primary_pct,
            "primary_p": primary_p,
            "alt_pct_CPM_change": alt_pct,
            "alt_p": alt_p,
        })
    comparison_df = pd.DataFrame(comparison_rows)

    print("\nSide-by-side effect-size comparison, matched by cell overlap (not by cluster "
          "label) -- a cluster whose effect changes sign or drops significance here should "
          "not be reported as a standalone finding; one that holds up across both is robust:")
    print(comparison_df.to_string(index=False))
    comparison_df.to_csv(cfg.outdir / "clustering_robustness_effect_comparison.csv", index=False)
    add_text_page("Clustering robustness: side-by-side effect-size comparison",
                  comparison_df.to_string(index=False))

    out["ari"] = ari
    out["match_table"] = match_table
    out["comparison_df"] = comparison_df
    out["alt_fit"] = alt_fit
    return out


# =============================================================================
# Step 6c: Per-gene PPRE differential expression for one cluster of interest
#
# Opt-in, not run automatically from main() -- which cluster to test is a
# decision made AFTER inspecting the sweep, robustness check, and
# characterization results, not something to hardcode. Fills the manuscript's
# "revealing XXX genes that are differentially expressed" placeholder with an
# actual gene list, at the individual-gene level rather than only the
# aggregate module score.
#
# Uses paired (donor-matched) Wilcoxon tests per gene with BH correction --
# the same statistical logic already used for the aggregate score in
# fit_cluster_mixed_model's post-hoc tests, just applied gene-by-gene, rather
# than DESeq2 with donor_id as a fixed effect (the original notebooks' approach
# -- ~79 fixed-effect parameters against a few hundred samples is
# mis-specified and was dropped for exactly that reason).
# =============================================================================
def run_ppre_gene_level_de(raw_counts: AnnData, ppre_genes: list[str], cfg: Config,
                            cluster_key: str, target_cluster: str, reference_cluster: str,
                            pdf: PdfPages | None = None) -> pd.DataFrame:
    pb_counts, pb_meta = make_pseudobulk(raw_counts, groupby=["donor_id", cluster_key])
    keep = pb_meta["n_cells"] >= cfg.min_cells_per_pseudobulk
    pb_counts = pb_counts.loc[keep].copy()
    pb_meta = pb_meta.loc[keep].copy()
    pb_meta[cluster_key] = pb_meta[cluster_key].astype(str)

    ppre_present = [g for g in ppre_genes if g in pb_counts.columns]
    # Keep genes with at least 10 raw counts in at least 5 pseudobulk samples,
    # matching the manuscript's own stated filtering rule for pseudobulk DE.
    keep_mask = (pb_counts[ppre_present] >= 10).sum(axis=0) >= 5
    ppre_present = list(pd.Index(ppre_present)[keep_mask.values])
    if not ppre_present:
        warnings.warn("No PPRE genes passed the expression filter -- cannot run gene-level DE.")
        return pd.DataFrame()

    pb_cpm = compute_cpm(pb_counts)[ppre_present].copy()
    pb_cpm[cluster_key] = pb_meta[cluster_key].values
    pb_cpm["donor_id"] = pb_meta["donor_id"].values

    target = pb_cpm[pb_cpm[cluster_key] == str(target_cluster)].set_index("donor_id")
    reference = pb_cpm[pb_cpm[cluster_key] == str(reference_cluster)].set_index("donor_id")
    paired_donors = target.index.intersection(reference.index)

    if len(paired_donors) < cfg.min_group_n:
        warnings.warn(
            f"Only {len(paired_donors)} donors have both cluster {target_cluster} and "
            f"{reference_cluster} pseudobulks (min_group_n={cfg.min_group_n}) -- too few "
            "for reliable per-gene DE. Reporting nothing rather than an unreliable result."
        )
        return pd.DataFrame()

    results = []
    for gene in ppre_present:
        t_vals = target.loc[paired_donors, gene]
        r_vals = reference.loc[paired_donors, gene]
        if np.allclose(t_vals.values, r_vals.values):
            continue
        stat, p = stats.wilcoxon(t_vals, r_vals)
        log2fc = np.log2((t_vals.mean() + 1) / (r_vals.mean() + 1))
        results.append({
            "gene": gene, "log2FC": log2fc, "p_raw": p,
            "mean_cpm_target": t_vals.mean(), "mean_cpm_reference": r_vals.mean(),
        })

    de_df = pd.DataFrame(results)
    if de_df.empty:
        warnings.warn("No PPRE genes showed any within-donor difference -- nothing to report.")
        return de_df

    de_df["padj"] = multipletests(de_df["p_raw"], method="fdr_bh")[1]
    de_df = de_df.sort_values("padj").reset_index(drop=True)
    out_path = cfg.outdir / f"ppre_gene_level_de_cluster{target_cluster}_vs_{reference_cluster}.csv"
    de_df.to_csv(out_path, index=False)

    n_sig = int((de_df["padj"] < 0.05).sum())
    print(f"PPRE gene-level DE, cluster {target_cluster} vs {reference_cluster} "
          f"(paired Wilcoxon, n={len(paired_donors)} donors, {len(ppre_present)} genes tested): "
          f"{n_sig} significant at padj<0.05. Saved to {out_path}")
    print(de_df.head(20).to_string(index=False))

    if pdf is not None:
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, f"PPRE gene-level DE: cluster {target_cluster} vs {reference_cluster} "
                              f"(top 30 by padj)", fontsize=12, fontweight="bold", va="top")
        fig.text(0.04, 0.90, de_df.head(30).to_string(index=False), fontsize=6, va="top", family="monospace")
        plt.axis("off")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

        plot_df = de_df.copy()
        plot_df["neglog10_padj"] = -np.log10(plot_df["padj"].clip(lower=1e-300))
        plt.figure(figsize=(6, 5))
        sns.scatterplot(data=plot_df, x="log2FC", y="neglog10_padj",
                         hue=plot_df["padj"] < 0.05, alpha=0.7, s=20)
        plt.axhline(-np.log10(0.05), linestyle="--", color="black")
        plt.xlabel(f"log2 fold change (cluster {target_cluster} vs {reference_cluster})")
        plt.ylabel("-log10 adjusted p-value")
        plt.title(f"PPRE gene-level DE: cluster {target_cluster} vs {reference_cluster}")
        plt.tight_layout()
        pdf.savefig(plt.gcf(), bbox_inches="tight")
        plt.close()

    return de_df


# =============================================================================
# Step 6d: Cluster-specific PPRE signature genes + cohort-level heatmap
#
# From the ~1,728 PPRE genes that pass the pseudobulk detection filter (the
# same filter used in run_ppre_gene_level_de above), identifies the subset
# upregulated in one cluster of interest relative to the median across all
# cardiomyocyte donor x cluster pseudobulks, then visualizes those genes
# across the full donor cohort and compares them by disease status and by
# cluster. Opt-in, like run_ppre_gene_level_de -- target_cluster is a decision
# made after reading the characterization/robustness results, not hardcoded.
# =============================================================================
def identify_cluster_signature_genes(raw_counts: AnnData, ppre_genes: list[str], cfg: Config,
                                      cluster_key: str, target_cluster: str) -> tuple[list[str], pd.DataFrame]:
    """PPRE genes upregulated in `target_cluster` relative to the median across
    all cardiomyocytes. "Upregulated" is defined as: this cluster's mean CPM
    (across its donor pseudobulks) exceeds `cfg.signature_fold_change_threshold`
    times the median CPM across ALL donor x cluster pseudobulks (i.e. the whole
    CM population, not just this cluster) -- a bare >median inequality includes
    hundreds of genes only marginally above the median, which is noise rather
    than a real signature. Restricted to genes that already pass the same
    detection filter as run_ppre_gene_level_de (>=10 raw counts in >=5
    pseudobulk samples) so this operates on the same ~1,728-gene tested
    universe, not the raw top-2000 list.
    """
    pb_counts, pb_meta = make_pseudobulk(raw_counts, groupby=["donor_id", cluster_key])
    keep = pb_meta["n_cells"] >= cfg.min_cells_per_pseudobulk
    pb_counts = pb_counts.loc[keep].copy()
    pb_meta = pb_meta.loc[keep].copy()
    pb_meta[cluster_key] = pb_meta[cluster_key].astype(str)

    ppre_present = [g for g in ppre_genes if g in pb_counts.columns]
    keep_mask = (pb_counts[ppre_present] >= 10).sum(axis=0) >= 5
    ppre_tested = list(pd.Index(ppre_present)[keep_mask.values])

    pb_cpm = compute_cpm(pb_counts)[ppre_tested].copy()
    pb_cpm[cluster_key] = pb_meta[cluster_key].values

    overall_median = pb_cpm[ppre_tested].median(axis=0)
    target_mask = pb_cpm[cluster_key] == str(target_cluster)
    target_mean = pb_cpm.loc[target_mask, ppre_tested].mean(axis=0)

    # Avoid a divide-by-zero blowup for genes with a zero population median --
    # any positive expression in the target cluster already clears a 0 floor,
    # so the fold-change is effectively infinite and correctly passes.
    fold_change = target_mean / overall_median.clip(lower=1e-9)
    passes = fold_change >= cfg.signature_fold_change_threshold
    signature = target_mean[passes].sort_values(ascending=False)
    print(f"[Cluster {target_cluster} signature] {len(signature)} of {len(ppre_tested)} tested "
          f"PPRE genes are upregulated in cluster {target_cluster} "
          f"(>= {cfg.signature_fold_change_threshold}x the median across all "
          "cardiomyocyte donor x cluster pseudobulks).")

    result = pd.DataFrame({
        "gene": signature.index,
        f"mean_cpm_cluster{target_cluster}": signature.values,
        "median_cpm_all_cm": overall_median.loc[signature.index].values,
        "fold_change": fold_change.loc[signature.index].values,
    })
    out_path = cfg.outdir / f"cluster{target_cluster}_signature_genes.csv"
    result.to_csv(out_path, index=False)
    print(f"Saved to {out_path}")

    return result["gene"].tolist(), result


def plot_cluster_signature_heatmap(raw_counts: AnnData, signature_genes: list[str], cfg: Config,
                                    target_cluster: str, pdf: PdfPages) -> pd.DataFrame:
    """Donor-level heatmap of the cluster-<target_cluster> signature genes
    (columns) across every donor in the cohort (rows), using whole-CM
    donor-level pseudobulk CPM -- not restricted to the target cluster -- so
    the figure shows whether a cluster-defined signature is also visible in
    each donor's overall cardiomyocyte population. Row color bar marks
    disease status; both axes are hierarchically clustered.
    """
    pbA_counts, pbA_meta = make_pseudobulk(raw_counts, groupby=["donor_id"])
    donor_condition = raw_counts.obs[["donor_id", "disease"]].drop_duplicates()
    pbA_meta = pbA_meta.merge(donor_condition, on="donor_id", how="left")
    pbA_meta.index = pbA_counts.index

    present = [g for g in signature_genes if g in pbA_counts.columns]
    pbA_cpm = compute_cpm(pbA_counts)[present]
    pbA_cpm.index = pbA_meta["donor_id"].values
    log_cpm = np.log2(pbA_cpm + 1)
    z = (log_cpm - log_cpm.mean(axis=0)) / log_cpm.std(axis=0)

    disease = pd.Series(pbA_meta["disease"].astype(str).values, index=pbA_meta["donor_id"].values)
    palette = dict(zip(sorted(disease.unique()), sns.color_palette("Set2", disease.nunique())))
    row_colors = disease.map(palette)

    g = sns.clustermap(z, row_colors=row_colors, cmap="vlag", center=0,
                        xticklabels=False, yticklabels=True, figsize=(12, 14))
    g.ax_heatmap.set_xlabel(f"Cluster {target_cluster} signature genes (n={len(present)})")
    g.ax_heatmap.set_ylabel("Donor")
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8)
               for c in palette.values()]
    g.ax_heatmap.legend(handles, list(palette.keys()), title="Disease",
                         bbox_to_anchor=(1.3, 1), loc="upper left")
    pdf.savefig(g.fig, bbox_inches="tight")
    plt.close(g.fig)

    z_out = z.copy()
    z_out.insert(0, "disease", disease.values)
    z_out.to_csv(cfg.outdir / f"cluster{target_cluster}_signature_heatmap_zscores.csv")

    return z_out


def compare_signature_disease_and_clusters(raw_counts: AnnData, signature_genes: list[str], cfg: Config,
                                            cluster_key: str, target_cluster: str, pdf: PdfPages) -> dict:
    """Compares the cluster-<target_cluster> signature (mean log2 CPM across
    its genes) (a) between disease and healthy donors within that cluster, and
    (b) across all clusters -- checking whether the signature is
    disease-associated and genuinely cluster-specific rather than shared.
    """
    pb_counts, pb_meta = make_pseudobulk(raw_counts, groupby=["donor_id", cluster_key])
    keep = pb_meta["n_cells"] >= cfg.min_cells_per_pseudobulk
    pb_counts = pb_counts.loc[keep].copy()
    pb_meta = pb_meta.loc[keep].copy()
    pb_meta[cluster_key] = pb_meta[cluster_key].astype(str)
    donor_condition = raw_counts.obs[["donor_id", "disease"]].drop_duplicates()
    pb_meta = pb_meta.merge(donor_condition, on="donor_id", how="left")

    present = [g for g in signature_genes if g in pb_counts.columns]
    pb_cpm = compute_cpm(pb_counts)[present]
    pb_meta["signature_score"] = np.log2(pb_cpm + 1).mean(axis=1).values

    target = pb_meta[pb_meta[cluster_key] == str(target_cluster)]
    order = sorted(target["disease"].astype(str).unique())

    plt.figure(figsize=(6, 5))
    sns.boxplot(data=target, x="disease", y="signature_score", order=order, showfliers=False)
    sns.stripplot(data=target, x="disease", y="signature_score", order=order, color="black", alpha=0.5)
    plt.xticks(rotation=30, ha="right")
    plt.ylabel(f"Cluster {target_cluster} signature score [mean log2(CPM+1)]")
    plt.xlabel("")
    plt.title(f"Cluster {target_cluster} signature score by disease")
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    disease_stat = None
    groups = [target.loc[target["disease"].astype(str) == d, "signature_score"].values for d in order]
    if len(order) >= 2 and all(len(g) >= 2 for g in groups):
        if len(order) > 2:
            stat, p = stats.kruskal(*groups)
            test_name = "kruskal"
        else:
            stat, p = stats.mannwhitneyu(*groups)
            test_name = "mannwhitneyu"
        disease_stat = {"test": test_name, "stat": float(stat), "p": float(p)}
        print(f"[Cluster {target_cluster} signature vs disease] {test_name}: "
              f"stat={stat:.3f}, p={p:.3e}")

    order_clusters = sorted(pb_meta[cluster_key].unique(), key=lambda x: int(x))
    plt.figure(figsize=(8, 5))
    sns.boxplot(data=pb_meta, x=cluster_key, y="signature_score", order=order_clusters, showfliers=False)
    plt.ylabel(f"Cluster {target_cluster} signature score [mean log2(CPM+1)]")
    plt.xlabel("Cluster")
    plt.title(f"Cluster {target_cluster} signature score across all clusters")
    plt.tight_layout()
    pdf.savefig(plt.gcf(), bbox_inches="tight")
    plt.close()

    out_path = cfg.outdir / f"cluster{target_cluster}_signature_score_by_donor_cluster.csv"
    pb_meta.to_csv(out_path, index=False)
    print(f"Saved to {out_path}")

    return {"pb_meta": pb_meta, "disease_stat": disease_stat}


# =============================================================================
# Step 6d: Genotype enrichment for one cluster of interest
#
# Also opt-in. vCM1.3 (which cluster 4 matched in the characterization
# crosswalk) is described in the source atlas as "modestly increased in
# RBM20" -- RBM20 is a specific pathogenic-variant genotype in this cohort,
# not one of the coarse "disease" categories the mixed model already tests.
# Checks whether donors carrying a given genotype contribute a larger share
# of their cardiomyocytes to the target cluster than other donors do.
# =============================================================================
def check_genotype_enrichment(raw_counts: AnnData, cfg: Config, cluster_key: str,
                               target_cluster: str, genotype_substring: str = "RBM20",
                               pdf: PdfPages | None = None) -> pd.DataFrame | None:
    if cfg.genotype_col not in raw_counts.obs.columns:
        warnings.warn(f"'{cfg.genotype_col}' not found in .obs -- skipping genotype enrichment check.")
        return None

    obs = raw_counts.obs
    donor_totals = obs.groupby("donor_id", observed=True).size()
    donor_in_target = obs[obs[cluster_key].astype(str) == str(target_cluster)].groupby(
        "donor_id", observed=True).size()
    frac_in_target = (donor_in_target / donor_totals).fillna(0.0)

    donor_genotype = (obs[["donor_id", cfg.genotype_col]]
                       .drop_duplicates(subset="donor_id")
                       .set_index("donor_id")[cfg.genotype_col])

    df = pd.DataFrame({"frac_in_target_cluster": frac_in_target}).join(donor_genotype)
    df["has_genotype"] = df[cfg.genotype_col].astype(str).str.contains(
        genotype_substring, case=False, na=False)

    with_genotype = df.loc[df["has_genotype"], "frac_in_target_cluster"]
    without_genotype = df.loc[~df["has_genotype"], "frac_in_target_cluster"]

    print(f"Fraction of each donor's cardiomyocytes falling in cluster {target_cluster}: "
          f"{genotype_substring} donors (n={len(with_genotype)}) median="
          f"{with_genotype.median() if len(with_genotype) else float('nan'):.4f} vs. "
          f"other donors (n={len(without_genotype)}) median="
          f"{without_genotype.median() if len(without_genotype) else float('nan'):.4f}")

    if len(with_genotype) >= 3 and len(without_genotype) >= 3:
        stat, p = stats.mannwhitneyu(with_genotype, without_genotype, alternative="two-sided")
        print(f"Mann-Whitney U p = {p:.4f}")
    else:
        warnings.warn(
            f"Only {len(with_genotype)} {genotype_substring} donor(s) found -- "
            "too few for a reliable statistical test; reporting descriptive numbers only."
        )

    out_path = cfg.outdir / f"cluster{target_cluster}_{genotype_substring}_enrichment.csv"
    df.to_csv(out_path)
    print(f"Saved to {out_path}")

    if pdf is not None:
        plot_df = df.copy()
        plot_df["group"] = np.where(plot_df["has_genotype"], genotype_substring, "Other donors")
        plt.figure(figsize=(5.5, 5))
        sns.boxplot(data=plot_df, x="group", y="frac_in_target_cluster", showfliers=False,
                    order=[genotype_substring, "Other donors"])
        sns.stripplot(data=plot_df, x="group", y="frac_in_target_cluster",
                      order=[genotype_substring, "Other donors"], color="black", alpha=0.5, size=4)
        plt.xlabel("")
        plt.ylabel(f"Fraction of donor's cardiomyocytes\nin cluster {target_cluster}")
        plt.title(f"{genotype_substring} enrichment in cluster {target_cluster}")
        plt.tight_layout()
        pdf.savefig(plt.gcf(), bbox_inches="tight")
        plt.close()

    return df


# =============================================================================
# Main
# =============================================================================
def main(cfg: Config):
    vcm = load_vcm_subset(cfg)
    raw_counts = extract_raw_counts(vcm)

    print("\nRunning n_neighbors x resolution sweep on the existing PCA representation...")
    sweep_results = leiden_parameter_sweep(vcm, cfg)
    sweep_results.to_csv(cfg.outdir / "param_sweep_results.csv", index=False)
    print(sweep_results.head(10).to_string(index=False))

    vcm = finalize_clusters(vcm, cfg, cluster_key="leiden_final")
    report_cluster_donor_mixing(vcm, "leiden_final", cfg.outdir, use_rep="X_pca")

    vcm.write_h5ad(cfg.outdir / "vcm_clustered.h5ad")

    raw_counts.obs["leiden_final"] = raw_counts.obs.index.map(vcm.obs["leiden_final"])

    print("\nRunning n_counts technical-confound diagnostics...")
    confound_pdf_path = cfg.outdir / "ncounts_confound_diagnostics.pdf"
    full_atlas_obs = load_full_atlas_obs(cfg)
    with PdfPages(confound_pdf_path) as confound_pdf:
        confound_results = run_ncounts_confound_diagnostics(
            vcm, raw_counts, full_atlas_obs, cfg, cluster_key="leiden_final", pdf=confound_pdf
        )
    print(f"n_counts confound diagnostics saved to {confound_pdf_path}")

    print("\nCharacterizing clusters (crosswalk against pre-existing substates + marker genes)...")
    characterization_pdf_path = cfg.outdir / "cluster_characterization.pdf"
    with PdfPages(characterization_pdf_path) as characterization_pdf:
        characterization_results = characterize_clusters(
            vcm, cfg, cluster_key="leiden_final", pdf=characterization_pdf
        )
    print(f"Cluster characterization saved to {characterization_pdf_path}")

    ppre_genes = load_top_ppre_genes(cfg)
    print(f"\nUsing top {len(ppre_genes)} PPRE-scored genes for pseudobulk analysis.")

    print("\nGenerating whole-atlas figures (composition, marker genes, module scores, "
          "cPPRE-RG/CM overlap, depth correction)...")
    print("Each figure is written to its own PDF (rather than one combined file) so no "
          "single output is too large to open or to push to GitHub.")

    with PdfPages(cfg.outdir / "whole_atlas_composition.pdf") as pdf:
        composition_df = plot_celltype_composition(cfg, pdf)
    with PdfPages(cfg.outdir / "whole_atlas_marker_umaps.pdf") as pdf:
        marker_umap_results = plot_marker_gene_umaps(cfg, vcm, pdf)
    with PdfPages(cfg.outdir / "whole_atlas_marker_module_score.pdf") as pdf:
        marker_module_results = plot_marker_module_score(cfg, vcm, pdf)
    with PdfPages(cfg.outdir / "whole_atlas_cppre_cm_overlap.pdf") as pdf:
        overlap_results = compute_cppre_cm_overlap(raw_counts, cfg, pdf)
    with PdfPages(cfg.outdir / "whole_atlas_disease_gene_enrichment.pdf") as pdf:
        enrichment_results = run_disease_gene_enrichment(
            overlap_results["disease_only_genes"], raw_counts, cfg, pdf
        )
    with PdfPages(cfg.outdir / "whole_atlas_top_module_by_celltype.pdf") as pdf:
        top_module_results = plot_top_ppre_module_by_celltype(cfg, ppre_genes, pdf)
    with PdfPages(cfg.outdir / "whole_atlas_depth_correction.pdf") as pdf:
        depth_correction_results = compute_depth_corrected_score(vcm, ppre_genes, cfg, pdf)
    print(f"Whole-atlas figures saved as separate PDFs under {cfg.outdir}")

    pdf_path = cfg.outdir / "pseudobulk_PPRE_all_results.pdf"
    with PdfPages(pdf_path) as pdf:
        results = run_pseudobulk_analysis(raw_counts, ppre_genes, cfg,
                                           cluster_key="leiden_final", pdf=pdf)
    print(f"\nCombined report saved to {pdf_path}")

    print(f"\nChecking clustering robustness against n_neighbors={cfg.robustness_alt_n_neighbors}...")
    robustness_pdf_path = cfg.outdir / "clustering_robustness.pdf"
    with PdfPages(robustness_pdf_path) as robustness_pdf:
        robustness_results = check_clustering_robustness(
            vcm, raw_counts, ppre_genes, cfg,
            primary_key="leiden_final", primary_effect_sizes=results["effect_sizes"],
            pdf=robustness_pdf,
        )
    print(f"Clustering robustness report saved to {robustness_pdf_path}")

    results["confound_results"] = confound_results
    results["characterization_results"] = characterization_results
    results["robustness_results"] = robustness_results
    results["whole_atlas"] = {
        "composition": composition_df,
        "marker_umap": marker_umap_results,
        "marker_module": marker_module_results,
        "cppre_cm_overlap": overlap_results,
        "disease_gene_enrichment": enrichment_results,
        "top_module_by_celltype": top_module_results,
        "depth_correction": depth_correction_results,
    }
    return results


if __name__ == "__main__":
    cfg = Config(
        h5ad_path=Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/ACM_DCM_snRNAseq.h5ad"),
        ppre_bed_path=Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/PPRE_gtex_ranked_scores_abs_3k_test(1).bed"),
        outdir=Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/Results"),
    )
    main(cfg)
