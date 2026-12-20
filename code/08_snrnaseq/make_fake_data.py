"""Makes a small fake atlas and fake gene files so that I can test steps 1 to 4 without the real data.

    python make_fake_data.py fake_data
    set SNRNA_DIR=fake_data  SNRNA_MIN_NUCLEI=20  SNRNA_N_TOP=150      (PowerShell: $env:SNRNA_DIR="fake_data" etc.)
    python step1_cluster_cardiomyocytes.py   ... and so on

The results of the test run go to fake_data/results/08_snrnaseq/. To make step 3 shorter set SNRNA_N_RANDOM_SETS=20; step 8 needs
SNRNA_MIN_NUCLEI_GATING=1 and SNRNA_DETECT_MIN=2 on this small data.

The fake data has 14 donors, 600 genes, four cardiomyocyte states and two other cell types.
It is only for testing that the code runs; the numbers mean nothing.
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

folder = Path(sys.argv[1])
folder.mkdir(parents=True, exist_ok=True)
(folder / "results" / "04_ppre_score").mkdir(parents=True, exist_ok=True)
(folder / "data_external").mkdir(parents=True, exist_ok=True)
(folder / "data" / "controls").mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(1)

n_genes = 600
gene_ids = [f"ENSG{i:011d}" for i in range(n_genes)]
symbols = ["ACADVL", "HADHA", "HADHB", "CPT1B", "TNNI3", "ACTB", "PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG"] + [f"GENE{i}" for i in range(12, n_genes)]
base = rng.gamma(2.0, 0.5, n_genes) + 0.05           # mean expression of every gene

states = ["vCM1.0", "vCM1.1", "vCM1.2", "vCM1.3"]
state_effect = {s: np.where(rng.random(n_genes) < 0.2, 2.5, 1.0) for s in states}   # every state has its own genes

rows, blocks = [], []
for d in range(14):
    donor = f"D{d}"
    disease = "normal" if d < 5 else ("dilated cardiomyopathy" if d < 11 else "arrhythmogenic right ventricular cardiomyopathy")
    for cell_type, n in [("cardiac muscle cell", 400), ("fibroblast of cardiac tissue", 60), ("endothelial cell", 40)]:
        for i in range(n):
            state = rng.choice(states + ["vCM0"], p=[0.3, 0.3, 0.2, 0.15, 0.05]) if cell_type == "cardiac muscle cell" else "other"
            mean = base * (state_effect[state] if state in state_effect else 1.0)
            depth = rng.gamma(4, 0.5)                   # cells differ in how many transcripts they have
            blocks.append(rng.poisson(mean * depth * 2))
            rows.append({"donor_id": donor, "disease": disease, "cell_type": cell_type, "cell_states": state})

counts = np.array(blocks, dtype=np.float32)
obs = pd.DataFrame(rows)
obs.index = [f"cell{i}" for i in range(len(obs))]
obs["n_counts"] = counts.sum(axis=1)
var = pd.DataFrame({"feature_name": symbols}, index=gene_ids)

normalised = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 1e4)
atlas = ad.AnnData(X=sparse.csr_matrix(normalised), obs=obs, var=var)
atlas.raw = ad.AnnData(X=sparse.csr_matrix(counts), obs=obs, var=var)
sc.pp.pca(atlas, n_comps=20)                           # the real atlas already has X_pca
atlas.obsm["X_umap"] = atlas.obsm["X_pca"][:, :2].copy()
atlas.write_h5ad(folder / "data_external" / "ACM_DCM_snRNAseq.h5ad")

# candidate gene list: score is high for the first genes
order = rng.permutation(n_genes)
score = np.linspace(100, 1, n_genes)
pd.DataFrame({"ensembl_genes": np.array(gene_ids)[order][np.argsort(-score)], "symbol": "x", "score": np.sort(score)[::-1]}).to_csv(
    folder / "results" / "04_ppre_score" / "PPRE_sitecount_ranked.bed", sep="\t", index=False)

table = pd.DataFrame({"ENSEMBL": gene_ids, "SYMBOL": symbols, "n_sites": rng.poisson(40, n_genes),
                      "promoter_length": rng.integers(2000, 20000, n_genes), "promoter_gc": rng.uniform(0.35, 0.7, n_genes),
                      "length_bin": rng.integers(1, 11, n_genes), "gc_tertile": rng.integers(1, 4, n_genes)})
table["PPRE_score_percentile"] = table["n_sites"].rank(pct=True) * 100
table.to_csv(folder / "results" / "04_ppre_score" / "PPRE_gene_scores_sitecount.csv", index=False)

controls = pd.DataFrame({"ENSEMBL": gene_ids, **{f"n_rand{i:02d}": rng.poisson(30, n_genes) for i in range(1, 21)}})
controls.to_csv(folder / "data" / "controls" / "random_motif42_gene_counts.csv.gz", index=False)
print("fake data in", folder)
