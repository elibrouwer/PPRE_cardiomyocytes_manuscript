"""run_ppre_perturbation_test.py -- external test of the final PPRE gene list on a PPAR perturbation experiment in human cardiomyocytes (GSE160987).

    python run_ppre_perturbation_test.py --bed PPRE_sitecount_ranked_R_dedup.bed --counts GSE160987_20201015_Dubois_counts.csv.gz --out Results_perturbation_GSE160987

Data      GSE160987 (Wickramasinghe et al. 2022): human pluripotent stem cell-derived cardiomyocytes, 28 days of treatment, RNA-seq gene counts for 105 samples
          (sample table: GSE160987_sample_info.csv). Only the monolayer samples without added fatty acids are used for the two primary contrasts:
            PPARd activation   GW0742 (n = 4) vs Control (n = 3)
            PPARd inhibition   GSK0660 (n = 3) vs Control (n = 3)
Question  Do the top 2,000 genes of the final PPRE score respond to PPARd activation or inhibition more (or less) strongly than expression-matched random genes?
Method    Genes with CPM >= 1 in at least 3 of the samples of a contrast. log2(CPM + 1). Per gene: two-group t value (treatment vs control, equal variance).
          Statistic: mean t of the PPRE genes (positive = higher with the treatment). Null: 10,000 random gene sets of the same size drawn from all candidate genes
          (permutation of the PPRE label), matched on the mean-expression decile; two-sided empirical p = (1 + #|stat_random - mean(stat_random)| >= |stat_PPRE - mean(stat_random)|) / (1 + n).
Family    the two primary contrasts; Bonferroni threshold 0.05 / 2 = 0.025.
Descriptive (not tested)   the share of PPRE genes that go up / down at BH p < 0.05; the same two contrasts in engineered heart tissue (EHT, n = 3 vs 3); WY14643 (PPARa) and
          rosiglitazone (PPARg) vs Control; GW0742 vs control in the presence of long-chain fatty acids (LCFA + GW0742 vs LCFA); known PPARd target genes as a positive control (are they up with GW0742?).
Fixed before the counts were looked at. The result is reported whatever it is. Output: figures/P1_P2_random_sets.pdf, tables/*.csv, numbers_perturbation_test.md, run_log.txt.
The output folder is committed and pushed to GitHub at the end (--no-push turns that off).
"""
import argparse
import datetime
import hashlib
import re
import subprocess
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from run_ppre_hypothesis_tests import SEED, ols_t, random_sets, set_test  # helpers of the first hypothesis-test script (same folder)

HERE = Path(__file__).resolve().parent
ALPHA_FAMILY = 0.05 / 2
POSITIVE_CONTROLS = ["PDK4", "ANGPTL4", "CPT1A", "PLIN2", "FABP3", "ACADVL", "HMGCS2", "SLC25A20"]
# contrast name -> (treated treatment label, control treatment label, format, status)
CONTRASTS = {
    "PPARd activation: GW0742 vs Control (monolayer)": ("GW0742", "Control", "monolayer", "primary"),
    "PPARd inhibition: GSK0660 vs Control (monolayer)": ("GSK0660", "Control", "monolayer", "primary"),
    "PPARd activation in EHT: GW0742 vs Control": ("GW0742", "Control", "EHT", "descriptive"),
    "PPARd inhibition in EHT: GSK0660 vs Control": ("GSK0660", "Control", "EHT", "descriptive"),
    "PPARa agonist: WY14643 vs Control (monolayer)": ("WY14643", "Control", "monolayer", "descriptive"),
    "PPARg agonist: rosiglitazone vs Control (monolayer)": ("Rosiglitazone", "Control", "monolayer", "descriptive"),
    "PPARd activation with fatty acids: LCFA + GW0742 vs LCFA (monolayer)": ("LCFA + GW0742", "LCFA", "monolayer", "descriptive"),
    # post hoc diagnostics, added after the primary result showed the same direction for agonist and antagonist: they do not use the Control samples,
    # so a difference that all treatments share relative to the Control samples cancels out
    "POST HOC: GW0742 vs GSK0660 (monolayer; agonist minus antagonist)": ("GW0742", "GSK0660", "monolayer", "post hoc"),
    "POST HOC: WY14643 vs GSK0660 (monolayer)": ("WY14643", "GSK0660", "monolayer", "post hoc"),
    "POST HOC: rosiglitazone vs GSK0660 (monolayer)": ("Rosiglitazone", "GSK0660", "monolayer", "post hoc"),
}


def load_counts(path, bed, info, log, entrez_map=None):
    """Gene x sample counts with Ensembl IDs as the index and the 105 samples in the order of the sample table. Two formats are read: the counts file of the
    submitters (gene symbols as rows, sample titles as columns) and the counts re-processed by NCBI (Entrez GeneIDs as rows, GSM numbers as columns)."""
    df = pd.read_csv(path, sep=None, engine="python", index_col=0) if str(path).endswith((".tsv", ".tsv.gz")) else pd.read_csv(path, index_col=0, low_memory=False)
    log.append(f"counts file {path}: {df.shape[0]} rows x {df.shape[1]} columns; first columns {list(df.columns[:4])}; last {list(df.columns[-2:])}")
    ncbi = set(info["gsm"]) <= set(df.columns)
    if not ncbi and not set(info["title"]) <= set(df.columns): raise ValueError("the sample columns of the counts file match neither the GSM numbers nor the sample titles of the sample table")
    df = df[list(info["gsm"] if ncbi else info["title"])].apply(pd.to_numeric, errors="coerce")   # columns in the order of the sample table
    n_blank = int(df.isna().sum().sum()); df = df.fillna(0)
    log.append(f"format: {'NCBI re-processed (Entrez GeneIDs)' if ncbi else 'submitters (gene symbols)'}; blank or non-numeric cells set to 0: {n_blank}; duplicated gene identifiers: {int(df.index.duplicated().sum())}")
    if ncbi:
        e2g = pd.read_csv(entrez_map).drop_duplicates("entrez").set_index("entrez")["ensembl"]
        df.index = df.index.astype(int).map(e2g).values; df = df[df.index.notna()]; df = df.groupby(level=0).sum(); df.columns = info["gsm"].values
        log.append(f"genes with an Ensembl ID of the candidate table: {df.shape[0]}"); return df
    ids = pd.Series(df.index.astype(str), index=df.index)
    if ids.str.startswith("ENSG").mean() > 0.5: ids = ids.str.replace(r"\.\d+$", "", regex=True)
    else:
        sym2ens = bed.drop_duplicates("symbol").set_index("symbol")["ensembl_genes"]
        ids = ids.map(sym2ens); log.append("gene identifiers are symbols; mapped to Ensembl through the gene list file")
    df.index = ids.values; df = df[df.index.notna()]; df = df.groupby(level=0).sum()
    df.columns = info["gsm"].values
    return df


def run(a):
    out = Path(a.out); (out / "tables").mkdir(parents=True, exist_ok=True); (out / "figures").mkdir(exist_ok=True)
    log = [f"started {datetime.datetime.now():%Y-%m-%d %H:%M}", f"gene list {a.bed} (md5 {hashlib.md5(Path(a.bed).read_bytes()).hexdigest()})"]
    bed = pd.read_csv(a.bed, sep="\t", comment="#", header=0)
    top = bed.sort_values("score", ascending=False, kind="mergesort").head(2000)["ensembl_genes"].tolist()
    log.append(f"top {len(top)} genes ({len(set(top))} unique)")
    info = pd.read_csv(a.info)
    counts = load_counts(a.counts, bed, info, log, a.entrez_map)
    cpm = counts / counts.sum(axis=0) * 1e6; logc = np.log2(cpm + 1)
    sym = bed.drop_duplicates("ensembl_genes").set_index("ensembl_genes")["symbol"]
    rng = np.random.default_rng(SEED + 3); res, dists, gene_tables = [], {}, {}

    for name, (trt, ctl, fmt, status) in CONTRASTS.items():
        s_t = info[(info.treatment == trt) & (info["format"] == fmt) & (info.duration == "28 days")] if fmt == "monolayer" else info[(info.treatment == trt) & (info["format"] == fmt)]
        s_c = info[(info.treatment == ctl) & (info["format"] == fmt) & (info.duration == "28 days")] if fmt == "monolayer" else info[(info.treatment == ctl) & (info["format"] == fmt)]
        if len(s_t) < 3 or len(s_c) < 3: log.append(f"SKIPPED {name}: {len(s_t)} vs {len(s_c)} samples"); continue
        cols = list(s_c.gsm) + list(s_t.gsm)
        keep = ((cpm[cols] >= 1).sum(axis=1) >= 3).to_numpy()
        genes = [g for g in bed["ensembl_genes"].unique() if g in logc.index and keep[logc.index.get_loc(g)]]
        Y = logc.loc[genes, cols].to_numpy(dtype=float).T          # samples x genes
        X = np.column_stack([np.ones(len(cols)), np.r_[np.zeros(len(s_c)), np.ones(len(s_t))]])
        t, p = ols_t(Y, X, 1); padj = multipletests(p, method="fdr_bh")[1]
        G = {g: i for i, g in enumerate(genes)}; obs = np.array([G[g] for g in top if g in G])
        mean_expr = Y.mean(axis=0); decile = pd.qcut(pd.Series(mean_expr).rank(method="first"), 10, labels=False).to_numpy()
        sets = random_sets(obs, np.arange(len(genes)), decile, a.draws, rng)
        r, d = set_test(t, obs, sets); r.update(test=f"{name}: mean t of the PPRE genes ({len(s_t)} vs {len(s_c)} samples; {len(obs)} PPRE genes, {len(genes)} candidates)", status=status); res.append(r)
        dists[name] = (d, r)
        for lab, ind in (("up", ((padj < 0.05) & (t > 0)).astype(float)), ("down", ((padj < 0.05) & (t < 0)).astype(float))):
            rs, _ = set_test(ind, obs, sets); rs.update(test=f"   share of PPRE genes {lab} at BH p < 0.05", status="descriptive"); res.append(rs)
        gt = pd.DataFrame({"ensembl": genes, "symbol": [sym.get(g, "") for g in genes], "in_ppre_top2000": np.isin(np.arange(len(genes)), obs), "mean_log2cpm": mean_expr, "t": t, "p": p, "padj": padj})
        gene_tables[name] = gt
        if status == "primary" and "activation" in name:
            pc = gt[gt.symbol.isin(POSITIVE_CONTROLS)].set_index("symbol")["t"].round(2).to_dict()
            log.append(f"positive controls, t with GW0742 (expected positive): {pc}")
    if not res: raise RuntimeError("no contrast could be analysed")
    # diagnostic: if the t values of treatment-vs-Control contrasts are correlated across genes, the Control samples contribute a shared component
    names = [n for n in gene_tables if CONTRASTS[n][2] == "monolayer" and CONTRASTS[n][1] == "Control"]
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            m = gene_tables[names[i]].merge(gene_tables[names[j]], on="ensembl", suffixes=("_a", "_b"))
            log.append(f"Spearman correlation of gene-level t, {names[i].split(':')[1].strip()} vs {names[j].split(':')[1].strip()}: all genes {m.t_a.corr(m.t_b, method='spearman'):.2f}; PPRE genes {m[m.in_ppre_top2000_a].t_a.corr(m[m.in_ppre_top2000_a].t_b, method='spearman'):.2f}")

    R = pd.DataFrame(res)[["status", "test", "statistic", "random_mean", "random_sd", "random_2.5%", "random_97.5%", "p_empirical", "n_random_sets"]]
    R["significant_at_0.025"] = np.where(R["status"] == "primary", R["p_empirical"] < ALPHA_FAMILY, np.nan)
    R.to_csv(out / "tables" / "perturbation_tests_summary.csv", index=False)
    for i, (name, gt) in enumerate(gene_tables.items(), 1): gt.to_csv(out / "tables" / f"perturbation_gene_level_{i}_{re.sub('[^A-Za-z0-9]+', '_', name)[:50]}.csv", index=False)

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    prim = [n for n in dists if CONTRASTS[n][3] == "primary"]
    with PdfPages(out / "figures" / "P1_P2_random_sets.pdf") as pdf:
        fig, axes = plt.subplots(1, len(prim), figsize=(5.2 * len(prim), 3.8))
        for ax, name in zip(np.atleast_1d(axes), prim):
            dist, r = dists[name]; ax.hist(dist, bins=50, color="#BBBBBB"); ax.axvline(r["statistic"], color="#D96C6C", lw=2)
            ax.set_xlabel("mean t (treated vs control)"); ax.set_ylabel("random gene sets (n)"); ax.set_title(f"{name.split(':')[0]}\nPPRE (red) vs {len(dist)} matched random sets, p = {r['p_empirical']:.3g}", fontsize=9)
        plt.tight_layout(); pdf.savefig(fig); plt.close(fig)

    lines = ["# External test of the final PPRE gene list on PPAR perturbation in human cardiomyocytes, GSE160987 (generated; do not edit by hand)", "",
             f"PPRE genes: top 2,000 of the final score. Random sets per contrast: {a.draws}. Bonferroni threshold for the two primary contrasts: {ALPHA_FAMILY}.", "", "```", R.round(4).to_string(index=False), "```"]
    (out / "numbers_perturbation_test.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "run_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log)); print(R.round(4).to_string(index=False))
    return out


def publish(out, a):
    def git(*args): return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True)
    git("add", "--", str(out)); r = git("commit", "-m", "perturbation test of the PPRE list on GSE160987")
    if r.returncode: print("git commit:", (r.stderr or r.stdout).strip()[-300:]); return
    for k in range(1, a.push_attempts + 1):
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        git("pull", "--rebase", "--autostash")
        if git("push").returncode == 0: print(f"pushed to GitHub (attempt {k})"); return
        time.sleep(30 * k)
    print("PUSH FAILED: the commit stays local; run `git pull --rebase --autostash` and `git push` later.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", default=str(HERE / "PPRE_sitecount_ranked_R_dedup.bed")); ap.add_argument("--counts", default=str(HERE / "GSE160987_20201015_Dubois_counts.csv.gz"))
    ap.add_argument("--info", default=str(HERE / "GSE160987_sample_info.csv")); ap.add_argument("--entrez-map", default=str(HERE / "PPRE_entrez_ensembl.csv")); ap.add_argument("--out", default=str(HERE / "Results_perturbation_GSE160987"))
    ap.add_argument("--draws", type=int, default=10000); ap.add_argument("--push-attempts", type=int, default=5); ap.add_argument("--no-push", dest="push", action="store_false")
    a = ap.parse_args()
    try:
        o = run(a)
    except Exception:
        traceback.print_exc(); raise SystemExit(1)
    if a.push: publish(o, a)
