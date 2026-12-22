"""Step 9: expression of the PPAR and RXR genes on the UMAP of all heart nuclei.

Makes F_receptor_umaps.pdf and .png: one UMAP per receptor, PPARs on the top row, RXRs on the bottom row.
It only needs the atlas (not the results of the other steps).
Output in results/08_snrnaseq/step9_receptor_umaps/.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

import helpers
import settings

GENES = ["PPARA", "PPARD", "PPARG", "RXRA", "RXRB", "RXRG"]
CHUNK = 50000
OUT = settings.OUT / "step9_receptor_umaps"

OUT.mkdir(parents=True, exist_ok=True)

# backed mode: the matrix stays on disk, only the six receptor columns are kept in memory
atlas = sc.read_h5ad(settings.ATLAS, backed="r")
columns = []
for gene in GENES:
    ids = helpers.symbols_to_ids(atlas.var, [gene])
    if not ids:
        raise ValueError(gene + " is not in the atlas")
    columns.append(atlas.var_names.get_loc(ids[0]))

# atlas.X is the log-normalised expression
blocks = []
for start in range(0, atlas.n_obs, CHUNK):
    block = atlas.X[start:start + CHUNK][:, columns]
    blocks.append(block.toarray() if hasattr(block, "toarray") else np.asarray(block))
expression = np.vstack(blocks)
umap = np.asarray(atlas.obsm["X_umap"])
atlas.file.close()
print(len(umap), "nuclei")

fig, axes = plt.subplots(2, 3, figsize=(10, 7))
for i, (gene, ax) in enumerate(zip(GENES, axes.ravel())):
    values = expression[:, i]
    # nuclei with high expression are drawn last, so they are not hidden under the others
    order = np.argsort(values, kind="stable")
    # the colour scale stops at the 99th percentile, so that a few extreme nuclei do not wash out the picture
    top = np.percentile(values, 99)
    if top == 0:      # gene detected in less than 1% of the nuclei
        top = values.max()
    points = ax.scatter(umap[order, 0], umap[order, 1], c=values[order], s=0.3, linewidths=0,
                        cmap="viridis", vmin=0, vmax=top, rasterized=True)
    fig.colorbar(points, ax=ax)
    ax.set_title(gene, fontsize=13)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])

fig.suptitle("PPAR::RXR heterogeneity on RNA level\nin human heart nuclei", fontsize=15, fontweight="bold")
fig.tight_layout()
fig.savefig(OUT / "F_receptor_umaps.pdf", dpi=300)
fig.savefig(OUT / "F_receptor_umaps.png", dpi=300)
plt.close(fig)
print("done, see", OUT)
