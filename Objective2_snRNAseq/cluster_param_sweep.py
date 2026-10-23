"""Leiden/UMAP parameter sweep for cardiomyocyte subclustering.

Optimized version of the sweep in Berlin_zoomin_clustering.ipynb (cell 8):
  - silhouette_score is capped to a sample of cells instead of using every
    cell, which avoids the O(n^2) pairwise-distance blowup on large datasets.
  - leiden uses flavor="igraph" (scanpy's faster backend for large graphs)
    instead of the legacy leidenalg flavor.
  - Accepts --subsample so the exact same script can be pointed at a small
    local test file before running on the full dataset on MyDRE.

Usage:
    python cluster_param_sweep.py --h5ad vcm_subset.h5ad --outdir results/
    python cluster_param_sweep.py --h5ad full.h5ad --subsample 5000 --outdir results/
"""
import argparse
import time
from pathlib import Path

import pandas as pd
import scanpy as sc
from sklearn.metrics import silhouette_score


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h5ad", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--subsample", type=int, default=None,
                   help="Randomly subsample to this many cells before clustering (for local testing)")
    p.add_argument("--n-pcs", type=int, default=20)
    p.add_argument("--n-neighbors", type=int, nargs="+", default=[20, 30, 40])
    p.add_argument("--resolutions", type=float, nargs="+", default=[0.1, 0.2, 0.3, 0.5, 0.8])
    p.add_argument("--silhouette-sample-size", type=int, default=5000,
                   help="Cap on cells used for silhouette_score; avoids O(n^2) blowup on large datasets")
    p.add_argument("--seed", type=int, default=0)
    return p.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    adata = sc.read_h5ad(args.h5ad)
    print(f"[{time.time()-t0:6.1f}s] loaded {adata.n_obs} cells x {adata.n_vars} genes")

    if args.subsample and adata.n_obs > args.subsample:
        sc.pp.subsample(adata, n_obs=args.subsample, random_state=args.seed)
        print(f"[{time.time()-t0:6.1f}s] subsampled to {adata.n_obs} cells")

    results = []
    for nn in args.n_neighbors:
        t_nn = time.time()
        sc.pp.neighbors(adata, n_neighbors=nn, n_pcs=args.n_pcs)
        sc.tl.umap(adata)
        print(f"[{time.time()-t0:6.1f}s] neighbors+umap (n_neighbors={nn}) took {time.time()-t_nn:.1f}s")

        for res in args.resolutions:
            t_res = time.time()
            key = f"leiden_nn{nn}_res{str(res).replace('.', '')}"
            sc.tl.leiden(
                adata,
                resolution=res,
                key_added=key,
                flavor="igraph",
                n_iterations=2,
                directed=False,
            )

            sample_size = min(args.silhouette_sample_size, adata.n_obs)
            score = silhouette_score(
                adata.obsm["X_umap"],
                adata.obs[key],
                sample_size=sample_size,
                random_state=args.seed,
            )
            n_clusters = adata.obs[key].nunique()
            dt = time.time() - t_res

            results.append({
                "n_neighbors": nn,
                "resolution": res,
                "key": key,
                "n_clusters": n_clusters,
                "silhouette": round(score, 4),
                "seconds": round(dt, 2),
            })
            print(f"  [{dt:5.1f}s] res={res} clusters={n_clusters} silhouette={score:.4f}")

    results_df = pd.DataFrame(results).sort_values("silhouette", ascending=False)
    results_df.to_csv(args.outdir / "param_sweep_results.csv", index=False)

    print("\n--- Top parameter combinations ---")
    print(results_df.head(10).to_string(index=False))
    print(f"\nTotal runtime: {time.time()-t0:.1f}s")
    print(f"Results written to {args.outdir / 'param_sweep_results.csv'}")


if __name__ == "__main__":
    main()
