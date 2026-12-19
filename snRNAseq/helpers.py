"""Small functions that the four steps share."""
import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

import settings


def read_gene_lists():
    """Return (all candidate genes, top genes) as lists of Ensembl ids, best score first."""
    bed = pd.read_csv(settings.GENE_LIST, sep="\t", comment="#")
    bed = bed.sort_values("score", ascending=False, kind="mergesort")   # mergesort keeps the file order for ties
    bed = bed.drop_duplicates("ensembl_genes")
    all_genes = bed["ensembl_genes"].tolist()
    return all_genes, all_genes[:settings.N_TOP]


def symbols_to_ids(var, symbols):
    """Look up Ensembl ids for gene symbols. var is the gene table of the atlas."""
    names = var["feature_name"].astype(str)
    ids = []
    for symbol in symbols:
        found = var.index[names == symbol]
        if len(found) > 0:
            ids.append(found[0])
    return ids


def pseudobulk(counts, obs, keys, min_nuclei=None):
    """Sum the counts of all nuclei with the same values in `keys` (for example donor and cluster).

    Returns the summed counts (one row per group) and a table that says which group each row is.
    Groups with fewer than min_nuclei nuclei are left out.
    """
    if min_nuclei is None:
        min_nuclei = settings.MIN_NUCLEI
    labels = obs[keys].astype(str).agg("|".join, axis=1).values
    groups, group_of_nucleus = np.unique(labels, return_inverse=True)
    # matrix with one row per group and one column per nucleus (1 if the nucleus is in the group)
    membership = sparse.csr_matrix(
        (np.ones(len(labels)), (group_of_nucleus, np.arange(len(labels)))),
        shape=(len(groups), len(labels)))
    summed = membership @ counts
    if sparse.issparse(summed):
        summed = summed.toarray()
    meta = pd.DataFrame([g.split("|") for g in groups], columns=keys)
    meta["n_nuclei"] = np.asarray(membership.sum(axis=1)).ravel()
    keep = (meta["n_nuclei"] >= min_nuclei).values
    return summed[keep], meta[keep].reset_index(drop=True)


def log2cpm(counts):
    """Counts per million, then log2(x + 1)."""
    cpm = counts / counts.sum(axis=1, keepdims=True) * 1e6
    return np.log2(cpm + 1)


def module_score(X, gene_positions, n_bins=25, n_control=50, chunk=50000, seed=0):
    """Score of a gene list for every nucleus, like scanpy's score_genes.

    score = mean expression of the list genes - mean expression of control genes.
    The control genes come from the same expression bins as the list genes.
    I do it in chunks of nuclei because the atlas is too big to copy in memory.
    """
    n_cells, n_genes = X.shape

    def get_rows(start, stop):
        block = X[start:stop]
        return block.tocsr() if sparse.issparse(block) else np.asarray(block)

    # mean expression of every gene over all nuclei
    totals = np.zeros(n_genes)
    for start in range(0, n_cells, chunk):
        totals += np.asarray(get_rows(start, start + chunk).sum(axis=0)).ravel()
    gene_means = totals / n_cells

    # put the genes in bins of similar mean expression
    rank = pd.Series(gene_means).rank(method="min").values
    bin_of_gene = (rank // np.round(n_genes / (n_bins - 1))).astype(int)

    rng = np.random.default_rng(seed)
    list_set = set(gene_positions)
    control = set()
    for b in np.unique(bin_of_gene[gene_positions]):
        in_bin = np.where(bin_of_gene == b)[0]
        if len(in_bin) > n_control:
            in_bin = rng.choice(in_bin, n_control, replace=False)
        control.update(set(in_bin.tolist()) - list_set)
    control = np.array(sorted(control))

    scores = np.zeros(n_cells)
    for start in range(0, n_cells, chunk):
        rows = get_rows(start, start + chunk)
        list_mean = np.asarray(rows[:, gene_positions].mean(axis=1)).ravel()
        control_mean = np.asarray(rows[:, control].mean(axis=1)).ravel()
        scores[start:start + chunk] = list_mean - control_mean
    return scores


def benjamini_hochberg(p_values):
    return multipletests(p_values, method="fdr_bh")[1]


def write_numbers(path, title, sections):
    """Write the numbers for the manuscript to a text file. sections = {heading: {name: value}}."""
    lines = [f"# {title}", ""]
    for heading, values in sections.items():
        lines.append(f"## {heading}")
        lines += [f"- {name}: {value}" for name, value in values.items()]
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
