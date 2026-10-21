"""run_snrnaseq_figures.py -- ONE runner that creates every snRNA-seq figure and number of the manuscript, once, for the final PPRE score.

    python run_snrnaseq_figures.py                       (all defaults)
    python run_snrnaseq_figures.py --h5ad <atlas.h5ad>   (if the atlas is not at the default path)

What it does, in this fixed order (every step is logged; a failing step is recorded and the rest still runs):
  0. Gene list   top 2,000 genes of the final score (PPRE_sitecount_ranked.bed; ties keep the file order)
  1. Clustering  reuses Results/vcm_clustered.h5ad if present (clustering does not depend on the gene list), otherwise clusters the ventricular CMs
  2. Atlas       cell-type composition, marker-gene UMAPs and module score, cPPRE-RG / CM overlap, disease-only genes, top-2,000 module by cell type
  3. Depth       n_counts confound diagnostics and the depth-corrected score
  4. Clusters    cluster characterisation (crosswalk with the atlas cell states, marker genes) and clustering robustness (re-clustering)
  5. Pseudobulk  donor-level and cluster-level pseudobulk statistics (mixed model, donor random intercept)
  5b. Controls   (a) 200 expression-matched random gene sets: is the largest cluster effect larger than for random genes? (b) five re-clusterings with other n_neighbors
  6. Sub-state   the cluster with the largest positive effect (pre-set rule below; NOT hard-coded): per-gene DE, signature genes, genotype (RBM20) enrichment

Pre-set rule for step 6 (fixed before the run): the target cluster is the cluster with the largest positive mixed-model effect
(approx. % CPM change versus the reference cluster) among clusters with Benjamini-Hochberg adjusted p < 0.05 over the cluster contrasts.
If no cluster qualifies, step 6 is skipped and the report says so; nothing is searched for.

Pushing: after every stage the results are committed and pushed to GitHub (git add / commit / pull --rebase / push of the output folder), so partial
results are already online if the server is stopped; the file RUN_FINISHED.txt appears when everything is done. A push is tried up to 5 times with growing waits; a failing push never stops the run (the commit stays local and the next stage pushes it). --no-push turns it off.

Output folder (default Results_final/):
  README_figures.md          which file shows what, and where it belongs in the manuscript
  numbers_for_manuscript.md  every number quoted in the snRNA-seq Results, with the file it came from
  figures/                   one PDF per figure
  tables/                    all CSV tables (and vcm_clustered.h5ad if clustering was run here)
  run_log.txt                OK / FAIL per step, versions, input file fingerprints
"""
import argparse
import datetime
import gc
import hashlib
import os
import platform
import re
import shutil
import subprocess
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.backends.backend_pdf import PdfPages
from statsmodels.stats.multitest import multipletests

import vcm_pseudobulk_pipeline as P

HERE = Path(__file__).resolve().parent
DEFAULT_H5AD = Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/ACM_DCM_snRNAseq.h5ad")
DEFAULT_BED = HERE / "v3_gene_lists" / "PPRE_sitecount_ranked.bed"
DEFAULT_CLUSTERED = HERE / "Results" / "vcm_clustered.h5ad"
KEY = "leiden_final"
PUSH_ATTEMPTS = 5      # tries per push
PUSH_WAIT = 30         # seconds; the wait before try k+1 is PUSH_WAIT * k

# file -> (what it shows, place in the manuscript)
FIGURES = {
    "F01_celltype_composition.pdf":      ("Cell-type composition per donor and condition", "Results, cell-type expression of cPPRE-RGs (Fig. S[X])"),
    "F02_marker_gene_umaps.pdf":         ("PPAR/RXR genes and the four control genes on the atlas UMAP", "Fig. S[X]A"),
    "F03_marker_module_score.pdf":       ("Module score of the control genes by cell type and disease", "Fig. 3C"),
    "F04_cppre_cm_overlap.pdf":          ("Share of candidate cPPRE-RGs detected in cardiomyocytes (the list is already filtered for GTEx CM expression, so a high share is partly by construction)", "Fig. X"),
    "F05_disease_only_genes_enrichment.pdf": ("Genes detected only in diseased samples and their enrichment", "Fig. X"),
    "F06_top2000_module_by_celltype.pdf": ("Module score of the top-2,000 PPRE genes by cell type and disease", "Fig. 3D"),
    "F07_depth_correction.pdf":          ("Module score against transcripts per nucleus and the depth-corrected score", "Fig. 3E,F"),
    "F08_ncounts_confound.pdf":          ("Control genes and doublet score against transcripts per nucleus", "Fig. S[X]"),
    "F09_cluster_characterisation.pdf":  ("Clusters against the atlas cell states (vCM1.3 crosswalk) and marker genes", "Fig. X"),
    "F10_pseudobulk_results.pdf":        ("Donor-level pseudobulk score, cluster-level mixed model and post hoc tests", "Fig. X"),
    "F11_clustering_robustness.pdf":     ("Effect of each cluster after re-clustering with other parameters, matched by cell overlap", "Fig. S[X]"),
    "F12_substate_gene_de.pdf":          ("Per-gene PPRE differential expression, target cluster vs reference (donor-paired)", "Fig. X"),
    "F13_substate_signature_heatmap.pdf": ("Signature genes of the target cluster across all donors", "Fig. X"),
    "F14_substate_signature_vs_disease.pdf": ("Signature score by disease and by cluster", "Fig. X"),
    "F15_substate_rbm20_enrichment.pdf": ("Share of each donor's CMs in the target cluster, RBM20 vs other donors", "Fig. X"),
    "F16_random_geneset_control.pdf":    ("Largest cluster effect of the top-2,000 list against 200 expression-matched random gene sets of the same size", "Fig. S[X]"),
}


class Runner:
    def __init__(self, a):
        self.out = Path(a.out); self.figdir = self.out / "figures"; self.tabdir = self.out / "tables"
        for d in (self.figdir, self.tabdir): d.mkdir(parents=True, exist_ok=True)
        self.a = a; self.log = []; self.num = {}; self.t0 = time.time()
        extra = {"min_cells_per_pseudobulk": a.min_cells} if a.min_cells else {}
        self.cfg = P.Config(h5ad_path=Path(a.h5ad), ppre_bed_path=Path(a.bed), outdir=self.tabdir, **extra)

    # ---------------------------------------------------------------- helpers
    def step(self, name, fn):
        t = time.time()
        try:
            r = fn(); self.log.append(f"OK    {name} ({time.time() - t:.0f}s)"); print(self.log[-1]); return r
        except Exception:
            self.log.append(f"FAIL  {name}\n{traceback.format_exc()}"); print(f"!! {name} failed, continuing (see run_log.txt)"); return None

    def figure(self, fname, name, fn):
        if getattr(self.a, "only", None) and fname[:3] not in self.a.only.split(","): return None
        def run():
            with PdfPages(self.figdir / fname) as pdf: return fn(pdf)
        return self.step(f"{fname}: {name}", run)

    @staticmethod
    def fingerprint(p):
        p = Path(p)
        if not p.exists(): return "missing"
        if p.stat().st_size > 200_000_000: return f"{p.stat().st_size} bytes"
        return hashlib.md5(p.read_bytes()).hexdigest()

    def pick_target(self, effect_sizes, reference):
        """Pre-set rule: largest positive effect among clusters with BH-adjusted p < 0.05 (over the cluster contrasts)."""
        es = effect_sizes.copy(); es["cluster"] = [(re.search(r"\[T\.([^\]]+)\]", i) or [None, None])[1] for i in es.index]
        es = es.dropna(subset=["cluster"]).copy()
        if es.empty: return None, es
        es["p_adj"] = multipletests(es["p"].astype(float), method="fdr_bh")[1]
        ok = es[(es["p_adj"] < 0.05) & (es["approx_pct_CPM_change"] > 0)]
        es.to_csv(self.tabdir / "target_cluster_selection.csv")
        if ok.empty: return None, es
        return str(ok.sort_values("approx_pct_CPM_change", ascending=False).iloc[0]["cluster"]), es

    # ---------------------------------------------------------------- extra checks
    def random_control(self, raw, ppre, res, n_draws, seed=20261013):
        """Selection-aware control: the statistic is the LARGEST positive cluster effect (as in the pre-set rule), computed for the top-2,000 list and for
        n_draws random gene sets of the same size, matched on mean expression decile and drawn from the other candidate genes. Empirical p = (1 + #random >= observed) / (1 + n)."""
        cfg = self.cfg; rng = np.random.default_rng(seed)
        pb_counts, pb_meta = P.make_pseudobulk(raw, groupby=["donor_id", KEY])
        dc = raw.obs[["donor_id", "disease"]].drop_duplicates()
        pb_meta = pb_meta.merge(dc, on="donor_id", how="left"); pb_meta.index = pb_counts.index
        keep = pb_meta["n_cells"] >= cfg.min_cells_per_pseudobulk
        pb_counts, pb_meta = pb_counts.loc[keep].copy(), pb_meta.loc[keep].copy(); pb_meta[KEY] = pb_meta[KEY].astype(str)
        logcpm = np.log2(P.compute_cpm(pb_counts) + 1)
        pool = [g for g in P.load_full_ppre_gene_list(cfg) if g in logcpm.columns]; obs_set = [g for g in ppre if g in logcpm.columns]
        rest = [g for g in pool if g not in set(obs_set)]
        if len(rest) < 2 * len(obs_set): raise ValueError(f"candidate pool too small for a random control ({len(rest)} other genes for {len(obs_set)} list genes)")
        mean_expr = logcpm.mean(axis=0)
        dec = pd.qcut(mean_expr[pool].rank(method="first"), 10, labels=False)
        obs_per_dec = dec[obs_set].value_counts().to_dict(); rest_by_dec = {d: [g for g in rest if dec[g] == d] for d in obs_per_dec}
        def top_effect(genes):
            m = pb_meta.copy(); m["PPRE_mean_expression"] = logcpm[genes].mean(axis=1).values
            fit = P.fit_cluster_mixed_model(m, KEY, cfg.min_group_n); es = fit["effect_sizes"]
            es = es[[bool(re.search(r"\[T\.", i)) for i in es.index]]
            return float(es["coef"].max()), float(es["approx_pct_CPM_change"].max())
        obs_coef, obs_pct = top_effect(obs_set); rows = []; err = ''
        for i in range(n_draws):
            try:
                genes = [g for d, n in obs_per_dec.items() for g in rng.choice(rest_by_dec[d], size=min(n, len(rest_by_dec[d])), replace=False)]
                c, pc = top_effect(genes); rows.append({"draw": i, "max_coef_log2": c, "max_pct_CPM_change": pc})
            except Exception as e:
                err = f"{type(e).__name__}: {e}"
                continue
        if not rows: raise RuntimeError("all random draws failed; last error: " + err)
        R = pd.DataFrame(rows); R.to_csv(self.tabdir / "random_geneset_control.csv", index=False)
        p = (1 + int((R["max_coef_log2"] >= obs_coef).sum())) / (1 + len(R))
        self.num["random gene-set control"] = {"draws completed": len(R), "observed largest effect (% CPM change)": round(obs_pct, 1),
                                               "random sets: median / 95th percentile of the largest effect (% CPM change)": f"{R['max_pct_CPM_change'].median():.1f} / {R['max_pct_CPM_change'].quantile(0.95):.1f}",
                                               "empirical p (selection-aware)": round(p, 4), "matching": "mean expression decile, drawn from the other candidate genes"}
        def plot(pdf):
            import matplotlib.pyplot as plt
            fig = plt.figure(figsize=(6, 4)); plt.hist(R["max_pct_CPM_change"], bins=30, color="#BBBBBB"); plt.axvline(obs_pct, color="#D96C6C", lw=2)
            plt.xlabel("Largest cluster effect (% CPM change vs reference)"); plt.ylabel("Random gene sets (n)"); plt.title(f"Top-2,000 list (red) vs {len(R)} expression-matched random sets, p = {p:.3g}")
            plt.tight_layout(); pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)
        return plot

    def robustness_runs(self, vcm, raw, ppre, res, target, nns):
        """Re-clusterings with other n_neighbors, clusters matched by cell overlap; one PDF for all runs."""
        rows = []
        with PdfPages(self.figdir / "F11_clustering_robustness.pdf") as pdf:
            for nn in nns:
                self.cfg.robustness_alt_n_neighbors = nn
                r = self.step(f"re-clustering n_neighbors={nn}", lambda: P.check_clustering_robustness(vcm, raw, ppre, self.cfg, primary_key=KEY, primary_effect_sizes=res["effect_sizes"], pdf=pdf))
                if r is None: continue
                cd = r["comparison_df"].copy(); cd.insert(0, "n_neighbors", nn); cd["ARI_vs_primary"] = r["ari"]; rows.append(cd)
        if not rows: return
        T = pd.concat(rows, ignore_index=True); T.to_csv(self.tabdir / "robustness_runs.csv", index=False)
        d = {"re-clustering runs completed": len(rows), "n_neighbors tried": ", ".join(str(int(x)) for x in T["n_neighbors"].unique())}
        if target is not None:
            tt = T[T["primary_cluster"].astype(str) == str(target)]
            same = tt[(tt["alt_pct_CPM_change"] > 0) & (tt["alt_p"] < 0.05)]
            d.update({"runs in which the matched target cluster keeps a positive effect with p < 0.05": f"{len(same)} of {len(tt)}",
                      "median cell overlap of the matched cluster": round(float(tt["cell_overlap_fraction"].median()), 2),
                      "effect range of the matched cluster (% CPM change)": f"{tt['alt_pct_CPM_change'].min():.1f} to {tt['alt_pct_CPM_change'].max():.1f}"})
        self.num["re-clustering robustness"] = d

    def cohort_numbers(self, res):
        d = {}
        if res is not None and "depth_confound_donor_level" in res:
            rho, p = res["depth_confound_donor_level"]; d["donor-level Spearman rho (score vs nuclei per donor), p"] = f"{rho:.3f}, {p:.2g}"
        ret = self.tabdir / "pseudobulk_cluster_retention.csv"
        if ret.exists():
            d["donor pseudobulks kept per cluster (n_cells >= minimum)"] = "; ".join(f"cluster {r.iloc[0]}: {int(r['n_after'])} of {int(r['n_before'])}" for _, r in pd.read_csv(ret).iterrows())
        try:
            fo = P.load_full_atlas_obs(self.cfg, columns=("cell_type", "donor_id", "disease"))
            t = pd.crosstab(fo["donor_id"], fo["cell_type"], normalize="index") * 100; t.to_csv(self.tabdir / "cell_type_share_per_donor_pct.csv")
            cm = [c for c in t.columns if str(c).strip().upper() in ("CM", "CMS", "CARDIOMYOCYTE", "CARDIOMYOCYTES", "CARDIAC MUSCLE CELL")]
            if cm:
                s_ = t[cm[0]]; d["share of nuclei that are cardiomyocytes per donor (%)"] = f"mean {s_.mean():.1f}, SD {s_.std():.1f}, range {s_.min():.1f} to {s_.max():.1f} (all donors, {len(s_)})"
            else:
                d["share of cardiomyocytes per donor"] = "cell-type label for cardiomyocytes not recognised; see tables/cell_type_share_per_donor_pct.csv"
        except Exception as e:
            d["cell-type share per donor"] = f"not computed ({type(e).__name__})"
        self.num["cohort"].update(d)

    def substate_extras(self, target, de):
        d = {}
        fr = self.tabdir / "cluster_vs_cell_states_crosstab_fraction.csv"
        if fr.exists():
            t = pd.read_csv(fr, index_col=0); t.index = t.index.astype(str)
            if str(target) in t.index:
                row = t.loc[str(target)].sort_values(ascending=False); d["atlas cell state most common in the target cluster"] = f"{row.index[0]} ({100 * row.iloc[0]:.0f}% of its nuclei)"
        mk = self.tabdir / f"cluster_{target}_top_markers.csv"
        if mk.exists():
            m = pd.read_csv(mk); sym = m["symbol"].astype(str).str.upper().tolist(); d["top differentially expressed genes of the target cluster (first 10)"] = ", ".join(sym[:10])
            d["BMPR1B / GPC5 among its top markers"] = ", ".join(f"{g}: {'yes' if g in sym else 'no'}" for g in ("BMPR1B", "GPC5"))
        if de is not None and len(de) and {"mean_cpm_target", "mean_cpm_reference"} <= set(de.columns):
            for t_ in self.cfg.detection_threshold_sweep:
                sub = de[de[["mean_cpm_target", "mean_cpm_reference"]].max(axis=1) >= t_]; sg = sub[sub["padj"] < 0.05]
                d[f"genes with mean CPM >= {t_:g} in either cluster: significant, higher in target"] = (f"{len(sg)} significant of {len(sub)}; {int((sg['log2FC'] > 0).sum())} higher ({100 * (sg['log2FC'] > 0).mean():.1f}%)" if len(sg) else f"0 significant of {len(sub)}")
        self.num["sub-state details"] = d

    # ---------------------------------------------------------------- run
    def _run(self):
        a, cfg = self.a, self.cfg
        self.log.append(f"started {datetime.datetime.now():%Y-%m-%d %H:%M}; python {platform.python_version()}, scanpy {__import__('importlib.metadata').metadata.version('scanpy')}")
        self.log.append(f"gene list {a.bed} (md5 {self.fingerprint(a.bed)}); atlas {a.h5ad} ({self.fingerprint(a.h5ad)})")
        ppre = self.step("0. top-2,000 gene list", lambda: P.load_top_ppre_genes(cfg))
        if ppre is None: return
        self.log.append(f"top {len(ppre)} genes, md5 of the sorted list {hashlib.md5(','.join(sorted(ppre)).encode()).hexdigest()}")
        self.num["gene list"] = {"genes in top list": len(ppre), "file": str(a.bed)}

        # 1. clustering (reused if present)
        clustered = Path(a.clustered)
        if clustered.exists():
            vcm = self.step("1. load clustered cardiomyocytes", lambda: sc.read_h5ad(clustered)); self.log.append(f"clustering reused from {clustered}")
        else:
            def cluster():
                v = P.load_vcm_subset(cfg); P.leiden_parameter_sweep(v, cfg).to_csv(self.tabdir / "param_sweep_results.csv", index=False)
                v = P.finalize_clusters(v, cfg, cluster_key=KEY); P.report_cluster_donor_mixing(v, KEY, cfg.outdir, use_rep="X_pca")
                v.write_h5ad(self.tabdir / "vcm_clustered.h5ad"); return v
            vcm = self.step("1. cluster the ventricular cardiomyocytes", cluster)
        if vcm is None: return
        raw = self.step("1b. raw counts with cluster labels", lambda: P.extract_raw_counts(vcm))
        if raw is None: return
        self.num["cohort"] = {"clustered nuclei": int(vcm.n_obs), "donors": int(raw.obs["donor_id"].nunique()), "clusters": sorted(map(str, vcm.obs[KEY].unique()), key=lambda x: int(x) if x.isdigit() else x)}

        # 2. whole-atlas figures
        self.num["composition"] = self.figure("F01_celltype_composition.pdf", "composition", lambda pdf: P.plot_celltype_composition(cfg, pdf)) is not None
        self.figure("F02_marker_gene_umaps.pdf", "marker UMAPs", lambda pdf: P.plot_marker_gene_umaps(cfg, vcm, pdf))
        self.figure("F03_marker_module_score.pdf", "marker module score", lambda pdf: P.plot_marker_module_score(cfg, vcm, pdf))
        ov = self.figure("F04_cppre_cm_overlap.pdf", "cPPRE-RG / CM overlap", lambda pdf: P.compute_cppre_cm_overlap(raw, cfg, pdf))
        if ov:
            self.num["overlap with cardiomyocytes"] = {"candidate genes detected in CMs": ov["n_detected"], "share detected (%)": round(ov["pct_detected"], 1), "genes detected only in diseased samples": len(ov["disease_only_genes"]),
                                                       "note": "the candidate list is already restricted to genes expressed in GTEx cardiomyocytes, so the share is high by construction"}
            self.figure("F05_disease_only_genes_enrichment.pdf", "disease-only gene enrichment", lambda pdf: P.run_disease_gene_enrichment(ov["disease_only_genes"], raw, cfg, pdf))
        self.figure("F06_top2000_module_by_celltype.pdf", "top-2,000 module by cell type", lambda pdf: P.plot_top_ppre_module_by_celltype(cfg, ppre, pdf))

        # 3. depth
        dc = self.figure("F07_depth_correction.pdf", "depth-corrected score", lambda pdf: P.compute_depth_corrected_score(vcm, ppre, cfg, pdf))
        if dc is not None: self.num["depth"] = {"R2 of module score on log transcripts": round(float(dc["r2"]), 3)}
        def conf(pdf):
            fo = P.load_full_atlas_obs(cfg); return P.run_ncounts_confound_diagnostics(vcm, raw, fo, cfg, cluster_key=KEY, pdf=pdf)
        self.figure("F08_ncounts_confound.pdf", "n_counts confound", conf)

        self.publish("atlas figures F01-F08")

        # 4. clusters
        self.figure("F09_cluster_characterisation.pdf", "cluster characterisation", lambda pdf: P.characterize_clusters(vcm, cfg, cluster_key=KEY, pdf=pdf))

        self.publish("cluster characterisation")

        if getattr(a, "only", None): return      # --only: just the selected atlas figures

        # 5. pseudobulk
        res = self.figure("F10_pseudobulk_results.pdf", "pseudobulk statistics", lambda pdf: P.run_pseudobulk_analysis(raw, ppre, cfg, cluster_key=KEY, pdf=pdf))
        if res is not None:
            ref = str(sorted(raw.obs[KEY].astype(str).unique(), key=int)[0])
            target, table = self.pick_target(res["effect_sizes"], ref)
            self.num["sub-state selection (pre-set rule)"] = {"reference cluster": ref, "selected cluster": target or "none qualified (p_adj < 0.05 and positive effect)"}
            self.cohort_numbers(res)
            if target is not None:
                row = table[table["cluster"] == target].iloc[0]; self.num["sub-state selection (pre-set rule)"].update({"approx % CPM change": round(float(row["approx_pct_CPM_change"]), 1), "p_adj": float(row["p_adj"])})
                # 6. sub-state
                de = self.figure("F12_substate_gene_de.pdf", "per-gene DE", lambda pdf: P.run_ppre_gene_level_de(raw, ppre, cfg, KEY, target, ref, pdf=pdf))
                if de is not None and len(de):
                    n_sig = int((de["padj"] < 0.05).sum()); self.num["per-gene DE"] = {"genes tested": int(len(de)), "significant (padj < 0.05)": n_sig, "of which higher in the target cluster": int(((de["padj"] < 0.05) & (de["log2FC"] > 0)).sum())}
                self.substate_extras(target, de)
                sig = self.step("signature genes", lambda: P.identify_cluster_signature_genes(raw, ppre, cfg, KEY, target))
                if sig is not None:
                    genes = sig[0]; self.num["signature genes"] = {"genes": len(genes)}
                    self.figure("F13_substate_signature_heatmap.pdf", "signature heatmap", lambda pdf: P.plot_cluster_signature_heatmap(raw, genes, cfg, target, pdf))
                    self.figure("F14_substate_signature_vs_disease.pdf", "signature vs disease and clusters", lambda pdf: P.compare_signature_disease_and_clusters(raw, genes, cfg, KEY, target, pdf))
                gt = self.figure("F15_substate_rbm20_enrichment.pdf", "genotype enrichment", lambda pdf: P.check_genotype_enrichment(raw, cfg, KEY, target, genotype_substring=a.genotype, pdf=pdf))
                if gt is not None and "has_genotype" in gt:
                    from scipy import stats
                    w, o = gt.loc[gt["has_genotype"], "frac_in_target_cluster"], gt.loc[~gt["has_genotype"], "frac_in_target_cluster"]
                    self.num["genotype enrichment"] = {f"{a.genotype} donors": int(len(w)), "other donors": int(len(o)), "Mann-Whitney p": (round(float(stats.mannwhitneyu(w, o, alternative='two-sided')[1]), 4) if len(w) >= 3 and len(o) >= 3 else "too few donors")}
            self.publish("pseudobulk statistics and sub-state analyses")
            self.robustness_runs(vcm, raw, ppre, res, target, [int(x) for x in a.robustness_nn.split(",")])
            self.publish("re-clustering robustness")
            if a.random_draws > 0:
                plot = self.step("random gene-set control (selection-aware)", lambda: self.random_control(raw, ppre, res, a.random_draws))
                if plot is not None: self.figure("F16_random_geneset_control.pdf", "random gene-set control", plot)
                self.publish("random gene-set control")
        return

    # ---------------------------------------------------------------- reports and publishing
    def run(self):
        try:
            self._run()
        except Exception:
            self.log.append("FAIL  unexpected error\n" + traceback.format_exc()); print("!! unexpected error (see run_log.txt)")
        finally:
            self.finish()

    def write_reports(self, final=False):
        status = "FINISHED" if final else f"RUNNING, last update {datetime.datetime.now():%Y-%m-%d %H:%M}"
        (self.out / "run_log.txt").write_text(f"[{status}]\n" + "\n".join(self.log) + f"\nelapsed {(time.time() - self.t0) / 60:.1f} min\n", encoding="utf-8")
        lines = ["# snRNA-seq results for the final PPRE score (generated; do not edit by hand)", "", f"Status: {status}", "",
                 "Every number below was written by `run_snrnaseq_figures.py`; tables are in `tables/`. Effect sizes of the cluster model: `tables/pseudobulk_mixedlm_effect_sizes.csv`.", ""]
        for sec, d in self.num.items():
            lines.append(f"## {sec}")
            if isinstance(d, dict): lines += [f"- {k}: {v}" for k, v in d.items()]
            else: lines.append(f"- {d}")
            lines.append("")
        (self.out / "numbers_for_manuscript.md").write_text("\n".join(lines), encoding="utf-8")
        rd = ["# Figures of the snRNA-seq analysis", "", "Created by `run_snrnaseq_figures.py` from the final PPRE score. Figure numbers in the last column are placeholders to be set in the manuscript.", "",
              "| File | Shows | Manuscript |", "|---|---|---|"]
        for f, (what, where) in FIGURES.items():
            rd.append(f"| figures/{f} | {what} | {where} |" + ("" if (self.figdir / f).exists() else " (not created yet or failed, see run_log.txt)"))
        (self.out / "README_figures.md").write_text("\n".join(rd), encoding="utf-8")

    def publish(self, message, final=False):
        """Commit and push the output folder (figures, tables, logs; never .h5ad or files over 90 MB). Never raises; returns (ok, text)."""
        if not getattr(self.a, "push", True): return True, "push disabled"
        try:
            self.write_reports(final=final)
            repo = HERE.resolve(); outp = self.out.resolve()
            try: outp.relative_to(repo)
            except ValueError:
                msg = "output folder is outside the repository; nothing pushed"; self.log.append(msg); print("!! " + msg); return False, msg
            files = [str(f.relative_to(repo)) for f in outp.rglob("*") if f.is_file() and f.suffix.lower() in (".pdf", ".csv", ".md", ".txt") and f.stat().st_size < 90_000_000]
            def git(*args):
                return subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True, timeout=900)
            r = git("add", "--", *files)
            if r.returncode: raise RuntimeError("git add: " + r.stderr.strip()[-300:])
            r = git("commit", "-m", f"snRNA-seq runner: {message}")
            if r.returncode and "nothing to commit" not in (r.stdout + r.stderr):
                raise RuntimeError("git commit: " + (r.stderr.strip() or r.stdout.strip())[-300:])
            # pushing often fails at the first try (network, login, remote moved), so pull and push are retried with growing waits;
            # if every attempt fails the commit stays local and the next stage pushes it together with its own results
            n_try = int(getattr(self.a, "push_attempts", PUSH_ATTEMPTS)); wait = float(getattr(self.a, "push_wait", PUSH_WAIT)); last = ""
            for k in range(1, n_try + 1):
                for d_ in ("rebase-merge", "rebase-apply"):                     # a pull that was interrupted earlier leaves a half-finished rebase that blocks every later try
                    if (repo / ".git" / d_).exists(): git("rebase", "--abort")
                r = git("push")
                if r.returncode == 0:
                    msg = f"pushed to GitHub: {message}" + (f" (attempt {k})" if k > 1 else ""); self.log.append(msg); print(msg); return True, msg
                last = "git push: " + r.stderr.strip()[-300:]
                if "rejected" in r.stderr or "non-fast-forward" in r.stderr or "fetch first" in r.stderr:   # the remote moved: bring it in, then push again
                    r2 = git("pull", "--rebase", "--autostash")
                    if r2.returncode == 0:
                        r = git("push")
                        if r.returncode == 0:
                            msg = f"pushed to GitHub: {message}" + (f" (attempt {k})" if k > 1 else ""); self.log.append(msg); print(msg); return True, msg
                        last = "git push: " + r.stderr.strip()[-300:]
                    else:
                        git("rebase", "--abort"); last = "git pull --rebase: " + r2.stderr.strip()[-300:]
                print(f"push attempt {k} of {n_try} failed: {last[:160]}")
                if k < n_try: time.sleep(wait * k)
            raise RuntimeError(f"all {n_try} attempts failed; the commit stays local and is pushed with the next stage. Last error: {last}")
        except Exception as e:
            msg = f"PUSH FAILED ({message}): {e}"; self.log.append(msg); print("!! " + msg); return False, msg

    def push_test(self):
        """Run this once before the long run: pushes a tiny test file and says whether it worked."""
        (self.out / "PUSH_TEST.txt").write_text(f"push test {datetime.datetime.now():%Y-%m-%d %H:%M}\n", encoding="utf-8")
        ok, msg = self.publish("push test")
        print("PUSH WORKS - you can start the full run." if ok else "PUSH DID NOT WORK - fix this first (see the message above); the run itself would still work, but results would not reach GitHub.")
        return ok

    def finish(self):
        failed = [l.split("\n")[0] for l in self.log if l.startswith("FAIL")]
        (self.out / "RUN_FINISHED.txt").write_text(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M}; failed steps: {len(failed)}\n" + "\n".join(failed) + "\n", encoding="utf-8")
        self.write_reports(final=True)
        self.publish("run finished", final=True)
        print(f"\nDone. {len(failed)} failed step(s). Output: {self.out}"); [print("  ", x) for x in failed]
        gc.collect()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", default=str(DEFAULT_H5AD), help="full atlas (ACM_DCM_snRNAseq.h5ad)")
    ap.add_argument("--bed", default=str(DEFAULT_BED), help="ranked gene list of the final score")
    ap.add_argument("--clustered", default=str(DEFAULT_CLUSTERED), help="existing vcm_clustered.h5ad (reused if present, else the clustering is run here)")
    ap.add_argument("--out", default=str(HERE / "Results_final"))
    ap.add_argument("--genotype", default="RBM20")
    ap.add_argument("--push-attempts", type=int, default=PUSH_ATTEMPTS, help="tries per push (the wait between tries grows)")
    ap.add_argument("--only", default=None, help="re-run only some atlas figures, e.g. F06 or F06,F02 (F01-F09)")
    ap.add_argument("--no-push", dest="push", action="store_false", help="do not commit and push the results to GitHub")
    ap.add_argument("--random-draws", type=int, default=200, help="random gene sets for the control (0 = skip)")
    ap.add_argument("--robustness-nn", default="10,15,20,30,50", help="n_neighbors of the re-clustering runs")
    ap.add_argument("--min-cells", type=int, default=None, help="testing only: override min_cells_per_pseudobulk")
    Runner(ap.parse_args()).run()
