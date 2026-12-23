"""Make the GTEx heart cardiomyocyte gene lists used in steps 4 and 7.

Input:  GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad
        results/04_ppre_score/PPRE_gene_scores_sitecount.csv
Output: GTEx_8_genes.csv, GTEx_non_zeros_ensembl.csv and GTEx_non_zeros_prt_coding.csv

Genes are identified by the Ensembl ID stored in the atlas. A few genes have a
different Ensembl ID in our score table than in the atlas. If the atlas ID has
no score, the gene is matched by name instead.

Step 4 runs this script itself after it has written the score table.
The atlas is read from PPRE_GTEX_DIR, or data_external/GTEX_single_nuclear_data.
"""
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

repo = Path(__file__).resolve().parents[1]
external = os.environ.get("PPRE_EXTERNAL_DIR", repo / "data_external")
results = Path(os.environ.get("PPRE_RESULTS_DIR", repo / "results"))
gtex_dir = Path(os.environ.get("PPRE_GTEX_DIR", Path(external) / "GTEX_single_nuclear_data"))

atlas = ad.read_h5ad(gtex_dir / "GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad")
# every gene of the atlas (all 8 tissues)
pd.DataFrame({"gene_name": atlas.var_names.astype(str)}).to_csv(gtex_dir / "GTEx_8_genes.csv", index=False)

heart_cm = (atlas.obs["Tissue Site Detail"].astype(str).str.lower().str.contains("heart")
            & atlas.obs["Broad cell type"].astype(str).str.lower().str.contains("myocyte"))
atlas = atlas[heart_cm.values]
print("heart myocyte nuclei:", atlas.n_obs)

genes = pd.DataFrame({
    "name": atlas.var_names.astype(str),
    "ensembl": atlas.var["gene_ids"].astype(str).values,
    "biotype": atlas.var["gene_biotype"].astype(str).values,
    "expression": np.asarray(atlas.X.sum(axis=0, dtype=np.float64)).ravel() / atlas.n_obs,
})

# match by name when the atlas ID has no score
scores = pd.read_csv(results / "04_ppre_score" / "PPRE_gene_scores_sitecount.csv")
id_of_name = dict(zip(scores["SYMBOL"], scores["ENSEMBL"]))
atlas_ids = set(genes["ensembl"])
scored_ids = set(scores["ENSEMBL"])
for i, row in genes.iterrows():
    other_id = id_of_name.get(row["name"])
    if row["ensembl"] not in scored_ids and other_id and other_id not in atlas_ids:
        genes.at[i, "ensembl"] = other_id

expressed = genes[genes["expression"] > 0]
print("expressed genes:", len(expressed))

expressed[["name", "expression", "ensembl"]].rename(
    columns={"name": "HGNC_gene_name", "expression": "expression_value",
             "ensembl": "ensembl_gene_id"}
).to_csv(gtex_dir / "GTEx_non_zeros_ensembl.csv", index=False)

keep = (expressed["biotype"] == "protein_coding") | expressed["ensembl"].isin(scores["ENSEMBL"])
expressed[keep][["name", "ensembl", "biotype"]].rename(
    columns={"name": "hgnc_symbol", "ensembl": "ensembl_gene_id", "biotype": "gene_biotype"}
).to_csv(gtex_dir / "GTEx_non_zeros_prt_coding.csv", index=False)
