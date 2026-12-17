"""Paths and settings for the snRNA-seq analysis. Change things here and nowhere else.

All paths are relative to the repository folder (the folder above MyDRE_simple), or to the
folder in the environment variable SNRNA_DIR, which I use for the test run with fake data.
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get("SNRNA_DIR", Path(__file__).resolve().parent.parent))   # the repository folder, one level above this folder

# input files
# whole heart atlas from CELLxGENE: in the project folder if it is there, otherwise the place where it is on MyDRE
ATLAS = ROOT / "ACM_DCM_snRNAseq.h5ad"
if not ATLAS.exists():
    ATLAS = Path("C:/Users/Eli.Brouwer/Section2_snRNAseq/ACM_DCM_snRNAseq.h5ad")
CLUSTERED = ROOT / "Results" / "vcm_clustered.h5ad"  # made by step 1
GENE_LIST = ROOT / "lists_p1e-4" / "PPRE_sitecount_p1e-4_ranked_CM_protein_coding.bed"   # candidate genes, columns: ensembl_genes, symbol, score
SCORE_TABLE = ROOT / "PPRE_gene_scores_sitecount_p0.0001.csv"  # PPRE score per gene from the R pipeline, with promoter length and GC
CONTROL_COUNTS = ROOT / "random_motif42_gene_counts.csv"  # sites per gene for the 500 control scores (columns n_...)

# output folder
OUT = ROOT / "Results_simple"

# settings
N_TOP = int(os.environ.get("SNRNA_N_TOP", 2000))   # genes in the "top list"
MIN_NUCLEI = int(os.environ.get("SNRNA_MIN_NUCLEI", 100))   # a donor/cluster pseudobulk needs at least this many nuclei
CONTROL_GENES = ["ACADVL", "HADHA", "HADHB", "CPT1B"]
CM_LABEL = "cardiac muscle cell"
SEED = 0
