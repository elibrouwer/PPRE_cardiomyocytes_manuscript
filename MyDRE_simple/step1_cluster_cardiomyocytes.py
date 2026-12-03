"""Step 1: cluster the ventricular cardiomyocytes.

I use the PCA that is already in the atlas file (20 PCs), a nearest-neighbour graph with
40 neighbours and Leiden clustering with resolution 0.3. These settings gave the best
silhouette score in an earlier test. Run this once; the other steps read the result.
"""
import scanpy as sc

import settings

sc.settings.n_jobs = 1   # one thread, so that the clusters are the same every time

atlas = sc.read_h5ad(settings.ATLAS)

# keep the ventricular cardiomyocytes (cell states vCM...), but not vCM0
states = atlas.obs["cell_states"].astype(str)
is_vcm = states.str.startswith("vCM") & (states != "vCM0")
vcm = atlas[is_vcm].copy()
del atlas
print(len(vcm), "ventricular cardiomyocyte nuclei,", vcm.obs["donor_id"].nunique(), "donors")

sc.pp.neighbors(vcm, n_neighbors=40, n_pcs=20, random_state=settings.SEED)
sc.tl.leiden(vcm, resolution=0.3, key_added="leiden_final", flavor="igraph",
             n_iterations=2, directed=False, random_state=settings.SEED)
print(vcm.obs["leiden_final"].value_counts().sort_index())

settings.CLUSTERED.parent.mkdir(parents=True, exist_ok=True)
vcm.write_h5ad(settings.CLUSTERED)
