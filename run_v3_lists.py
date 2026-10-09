"""run_v3_lists.py -- run the list-dependent steps of the pipeline for several PPRE gene lists in one go.

For every list (default: v3, v3noTSS, original_sum) it
  1. reloads the already clustered object (clustering is list independent and is NOT redone),
  2. takes the top 2,000 genes of that list,
  3. runs the donor-level pseudobulk analysis, the cPPRE / cardiomyocyte overlap (+ offline enrichment),
     the top-2000 module score by cell type and disease, and the depth-corrected score,
  4. writes everything to its own folder Results_<list>/ next to this script.

A list that already has Results_<list>/DONE.txt is skipped, so the script can be restarted after an interruption.
A failing step is logged in Results_<list>/run_log.txt and the remaining steps and lists still run.

Run from a terminal in this folder:      python run_v3_lists.py            (main steps)
                                         python run_v3_lists.py --stage signature   (which genes drive cluster 5)
or from a notebook cell:                 from run_v3_lists import run_all; run_all()
Options (all optional): --lists v3,v3noTSS,original_sum   --h5ad <atlas.h5ad>   --clustered <vcm_clustered.h5ad>
                        --bed-dir <folder with the .bed files>   --out-root <folder for the Results_* folders>
"""
import argparse
import gc
import time
import traceback
from pathlib import Path

import scanpy as sc
from matplotlib.backends.backend_pdf import PdfPages

from vcm_pseudobulk_pipeline import (
    Config,
    extract_raw_counts,
    load_top_ppre_genes,
    run_pseudobulk_analysis,
    compute_cppre_cm_overlap,
    run_disease_gene_enrichment,
    plot_top_ppre_module_by_celltype,
    compute_depth_corrected_score,
    run_ppre_gene_level_de,
    identify_cluster_signature_genes,
)

HERE = Path(__file__).resolve().parent
BED_FILES = {
    "v3": "PPRE_v3_ranked.bed",
    "v3noTSS": "PPRE_v3noTSS_ranked.bed",
    "original_sum": "PPRE_original_sum_ranked.bed",
    "sitecount": "PPRE_sitecount_ranked.bed",   # final score: number of PPRE sites, percentile within promoter length x GC groups (run with --lists sitecount)
}
DEFAULT_H5AD = Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/ACM_DCM_snRNAseq.h5ad")


def _step(log, name, fn):
    """Run one step; log success or the traceback and carry on."""
    t0 = time.time()
    try:
        out = fn()
        log.append(f"OK    {name} ({time.time() - t0:.0f}s)")
        return out
    except Exception:
        log.append(f"FAIL  {name}\n{traceback.format_exc()}")
        print(f"!! {name} failed, continuing (see run_log.txt)")
        return None


def run_one(name, bed_path, h5ad, clustered, out_root, min_cells=None):
    outdir = Path(out_root) / f"Results_{name}"
    outdir.mkdir(parents=True, exist_ok=True)
    if (outdir / "DONE.txt").exists():
        print(f"[{name}] already done, skipping")
        return
    print(f"\n=== {name}: {bed_path.name} -> {outdir} ===")
    extra = {"min_cells_per_pseudobulk": min_cells} if min_cells else {}   # only used for tests on small synthetic data
    cfg = Config(h5ad_path=Path(h5ad), ppre_bed_path=Path(bed_path), outdir=outdir, **extra)
    log = [f"list {name}  bed {bed_path}  clustered {clustered}"]
    vcm = sc.read_h5ad(clustered)
    raw_counts = extract_raw_counts(vcm)            # carries leiden_final from the clustered object
    ppre_genes = load_top_ppre_genes(cfg)
    print(f"[{name}] {vcm.n_obs} clustered nuclei, top {len(ppre_genes)} genes")

    def pseudobulk():
        with PdfPages(outdir / "pseudobulk_PPRE_all_results.pdf") as pdf:
            return run_pseudobulk_analysis(raw_counts, ppre_genes, cfg, cluster_key="leiden_final", pdf=pdf)

    results = _step(log, "pseudobulk analysis", pseudobulk)
    if results is not None:
        for key in ("effect_sizes", "pairwise_results"):
            tab = results.get(key)
            if tab is not None and hasattr(tab, "to_csv"):
                tab.to_csv(outdir / f"summary_{key}.csv")

    def overlap():
        with PdfPages(outdir / "whole_atlas_cppre_cm_overlap.pdf") as pdf:
            return compute_cppre_cm_overlap(raw_counts, cfg, pdf)

    overlap_results = _step(log, "cPPRE / cardiomyocyte overlap", overlap)

    if overlap_results is not None:
        def enrichment():
            with PdfPages(outdir / "whole_atlas_disease_gene_enrichment.pdf") as pdf:
                return run_disease_gene_enrichment(overlap_results["disease_only_genes"], raw_counts, cfg, pdf)
        _step(log, "disease-only gene enrichment", enrichment)

    def top_module():
        with PdfPages(outdir / "whole_atlas_top_module_by_celltype.pdf") as pdf:
            return plot_top_ppre_module_by_celltype(cfg, ppre_genes, pdf)

    _step(log, "top-2000 module by cell type", top_module)

    def depth():
        with PdfPages(outdir / "whole_atlas_depth_correction.pdf") as pdf:
            return compute_depth_corrected_score(vcm, ppre_genes, cfg, pdf)

    _step(log, "depth-corrected score", depth)

    (outdir / "run_log.txt").write_text("\n".join(log), encoding="utf-8")
    failed = [l for l in log if l.startswith("FAIL")]
    (outdir / "DONE.txt").write_text(f"finished, {len(failed)} failed step(s)\n", encoding="utf-8")
    print("\n".join(l.split("\n")[0] for l in log))
    del vcm, raw_counts
    gc.collect()


def run_signature_one(name, bed_path, h5ad, clustered, out_root, min_cells=None, target="5", reference="0"):
    """Which genes of this list drive the cluster effect: per-gene DE (target vs reference cluster, donor-level pseudobulk)
    and the signature genes of the target cluster (>= 1.5x the median over all cardiomyocyte pseudobulks)."""
    outdir = Path(out_root) / f"Results_{name}"
    outdir.mkdir(parents=True, exist_ok=True)
    if (outdir / "DONE_signature.txt").exists():
        print(f"[{name}] signature step already done, skipping")
        return
    print(f"\n=== {name} (cluster {target} vs {reference}): {bed_path.name} ===")
    extra = {"min_cells_per_pseudobulk": min_cells} if min_cells else {}
    cfg = Config(h5ad_path=Path(h5ad), ppre_bed_path=Path(bed_path), outdir=outdir, **extra)
    log = [f"signature stage, list {name}, cluster {target} vs {reference}"]
    vcm = sc.read_h5ad(clustered)
    raw_counts = extract_raw_counts(vcm)
    ppre_genes = load_top_ppre_genes(cfg)

    def de():
        with PdfPages(outdir / f"ppre_gene_level_de_cluster{target}_vs_{reference}.pdf") as pdf:
            return run_ppre_gene_level_de(raw_counts, ppre_genes, cfg, cluster_key="leiden_final",
                                          target_cluster=target, reference_cluster=reference, pdf=pdf)

    _step(log, f"per-gene DE cluster {target} vs {reference}", de)
    _step(log, f"cluster {target} signature genes",
          lambda: identify_cluster_signature_genes(raw_counts, ppre_genes, cfg, cluster_key="leiden_final", target_cluster=target))
    (outdir / "run_log_signature.txt").write_text("\n".join(log), encoding="utf-8")
    n_failed = sum(1 for l in log if l.startswith("FAIL"))
    (outdir / "DONE_signature.txt").write_text(f"finished, {n_failed} failed step(s)\n", encoding="utf-8")
    print("\n".join(l.split("\n")[0] for l in log))
    del vcm, raw_counts
    gc.collect()


def run_all(lists=("v3", "v3noTSS", "original_sum"), h5ad=DEFAULT_H5AD, clustered=None, bed_dir=None, out_root=None, min_cells=None,
            stage="main", target="5", reference="0"):
    bed_dir = Path(bed_dir) if bed_dir else HERE / "v3_gene_lists"
    out_root = Path(out_root) if out_root else HERE
    clustered = Path(clustered) if clustered else HERE / "Results" / "vcm_clustered.h5ad"
    if not clustered.exists():
        raise FileNotFoundError(f"{clustered} not found: run the clustering once first (main notebook)")
    for name in lists:
        try:
            if stage == "signature":
                run_signature_one(name, bed_dir / BED_FILES[name], h5ad, clustered, out_root, min_cells, target, reference)
            else:
                run_one(name, bed_dir / BED_FILES[name], h5ad, clustered, out_root, min_cells)
        except Exception:
            print("!! list " + name + " could not be run:\n" + traceback.format_exc())
    print("\nAll lists finished. Results folders:", ", ".join(f"Results_{n}" for n in lists))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lists", default="v3,v3noTSS,original_sum")
    ap.add_argument("--h5ad", default=str(DEFAULT_H5AD))
    ap.add_argument("--clustered", default=None)
    ap.add_argument("--bed-dir", default=None)
    ap.add_argument("--out-root", default=None)
    ap.add_argument("--min-cells", type=int, default=None, help="testing only: override min_cells_per_pseudobulk")
    ap.add_argument("--stage", choices=["main", "signature"], default="main",
                    help="main = pseudobulk/overlap/module/depth; signature = per-gene DE + signature genes of one cluster")
    ap.add_argument("--target", default="5"); ap.add_argument("--reference", default="0")
    a = ap.parse_args()
    run_all(tuple(a.lists.split(",")), a.h5ad, a.clustered, a.bed_dir, a.out_root, a.min_cells, a.stage, a.target, a.reference)
