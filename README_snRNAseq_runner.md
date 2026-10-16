# snRNA-seq figures: one runner

**In JupyterLab (MyDRE): open `run_snrnaseq_figures.ipynb` and run the cells from top to bottom.** All the runner code is visible in the notebook; it is generated from `run_snrnaseq_figures.py` by `python make_notebook.py`, so notebook and script always contain the same code (the analysis functions are in `vcm_pseudobulk_pipeline.py`).

`run_snrnaseq_figures.py` creates every snRNA-seq figure and every number quoted in the manuscript, for the final PPRE score, in one go.

```
git pull
python run_snrnaseq_figures.py            # defaults: final score list, Results/vcm_clustered.h5ad, atlas at the MyDRE path
python run_snrnaseq_figures.py --h5ad "<path>\ACM_DCM_snRNAseq.h5ad"     # if the atlas is elsewhere
```

Needs (not in this repository): the atlas `ACM_DCM_snRNAseq.h5ad` and, optionally, `Results/vcm_clustered.h5ad` (reused if present; otherwise the clustering is run first). Uses `v3_gene_lists/PPRE_sitecount_ranked.bed` (top 2,000 genes, ties keep the file order) and `vcm_pseudobulk_pipeline.py`.

Output folder `Results_final/`:
- `README_figures.md` - which figure file shows what and where it goes in the manuscript
- `numbers_for_manuscript.md` - every number for the Results text
- `figures/F01 ... F16 *.pdf`, `tables/*.csv`, `run_log.txt` (OK/FAIL per step, input fingerprints)

**Auto-push.** After every stage the output folder (figures, tables, logs; never `.h5ad` files or files over 90 MB) is committed and pushed to GitHub, so a stopped server loses nothing. `Results_final/RUN_FINISHED.txt` appears on GitHub when everything is done; then the server can be stopped. Run the push check cell (or `Runner(settings).push_test()`) once before the long run; `--no-push` turns pushing off. A push is tried up to 5 times with growing waits (30 s, 60 s, ...); if all tries fail, the run continues and the next stage pushes the waiting commit together with its own results.

Order: gene list, clustering, atlas figures, depth correction, cluster characterisation, donor-level and cluster-level pseudobulk statistics, controls (five re-clusterings with other n_neighbors; 200 expression-matched random gene sets), then the sub-state analyses.

Pre-set rule (not tuned): the sub-state analysed is the cluster with the largest positive mixed-model effect among clusters with BH-adjusted p < 0.05; if none qualifies, the sub-state steps are skipped and the report says so. The random-gene-set control uses the same selection (largest cluster effect), so it is not biased by choosing the best cluster.

Notes
- The candidate list is already restricted to genes expressed in GTEx cardiomyocytes, so "highest in cardiomyocytes" and the share detected in cardiomyocytes are partly by construction; the random-gene-set control is the check that matters.
- Options: `--random-draws 0` skips the control, `--robustness-nn 20` runs a single re-clustering, `--genotype RBM20`.
- Tested end-to-end on synthetic data, as a script and as the notebook (13 of 15 figure steps; the marker-gene steps need the real marker genes, and the random control needs a candidate pool larger than the list). Not yet run on the real atlas.
