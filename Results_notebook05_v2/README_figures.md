# Figures of the snRNA-seq analysis

Created by `run_snrnaseq_figures.py` from the final PPRE score. Figure numbers in the last column are placeholders to be set in the manuscript.

| File | Shows | Manuscript |
|---|---|---|
| figures/F01_celltype_composition.pdf | Cell-type composition per donor and condition | Results, cell-type expression of cPPRE-RGs (Fig. S[X]) | (not created yet or failed, see run_log.txt)
| figures/F02_marker_gene_umaps.pdf | PPAR/RXR genes and the four control genes on the atlas UMAP | Fig. S[X]A | (not created yet or failed, see run_log.txt)
| figures/F03_marker_module_score.pdf | Module score of the control genes by cell type and disease | Fig. 3C | (not created yet or failed, see run_log.txt)
| figures/F04_cppre_cm_overlap.pdf | Share of candidate cPPRE-RGs detected in cardiomyocytes (the list is already filtered for GTEx CM expression, so a high share is partly by construction) | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F05_disease_only_genes_enrichment.pdf | Genes detected only in diseased samples and their enrichment | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F06_top2000_module_by_celltype.pdf | Module score of the top-2,000 PPRE genes by cell type and disease | Fig. 3D | (not created yet or failed, see run_log.txt)
| figures/F07_depth_correction.pdf | Module score against transcripts per nucleus and the depth-corrected score | Fig. 3E,F | (not created yet or failed, see run_log.txt)
| figures/F08_ncounts_confound.pdf | Control genes and doublet score against transcripts per nucleus | Fig. S[X] | (not created yet or failed, see run_log.txt)
| figures/F09_cluster_characterisation.pdf | Clusters against the atlas cell states (vCM1.3 crosswalk) and marker genes | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F10_pseudobulk_results.pdf | Donor-level pseudobulk score, cluster-level mixed model and post hoc tests | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F11_clustering_robustness.pdf | Effect of each cluster after re-clustering with other parameters, matched by cell overlap | Fig. S[X] | (not created yet or failed, see run_log.txt)
| figures/F12_substate_gene_de.pdf | Per-gene PPRE differential expression, target cluster vs reference (donor-paired) | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F13_substate_signature_heatmap.pdf | Signature genes of the target cluster across all donors | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F14_substate_signature_vs_disease.pdf | Signature score by disease and by cluster | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F15_substate_rbm20_enrichment.pdf | Share of each donor's CMs in the target cluster, RBM20 vs other donors | Fig. X | (not created yet or failed, see run_log.txt)
| figures/F16_random_geneset_control.pdf | Largest cluster effect of the top-2,000 list against 200 expression-matched random gene sets of the same size | Fig. S[X] | (not created yet or failed, see run_log.txt)