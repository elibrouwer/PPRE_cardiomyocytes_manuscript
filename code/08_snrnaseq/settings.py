"""Paths and settings for the snRNA-seq analysis. Change things here and nowhere else.

All paths are relative to the repository folder (two folders above this one), or to the
folder in the environment variable SNRNA_DIR, which I use for the test run with fake data.
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get("SNRNA_DIR", Path(__file__).resolve().parents[2]))   # the repository folder: code/08_snrnaseq/ is two levels below it

# input files
# whole heart atlas from CELLxGENE (not on GitHub). The first of these places that has the file is used:
# the file named in the environment variable SNRNA_ATLAS, data_external/ in this repository, and on MyDRE the folder
# Section2_snRNAseq next to the repository folder
ATLAS_PLACES = [ROOT / "data_external" / "ACM_DCM_snRNAseq.h5ad", ROOT.parent / "Section2_snRNAseq" / "ACM_DCM_snRNAseq.h5ad"]
if "SNRNA_ATLAS" in os.environ:
    ATLAS_PLACES.insert(0, Path(os.environ["SNRNA_ATLAS"]))
ATLAS = next((place for place in ATLAS_PLACES if place.exists()), ATLAS_PLACES[0])
# clustered cardiomyocytes, made by step 1 (large, not on GitHub). The clustering does not depend on the motifs, so the file of the
# normal repository folder next to this one is used when it is there
CLUSTERED_PLACES = [ROOT / "data_external" / "vcm_clustered.h5ad", ROOT.parent / "PPRE_cardiomyocytes_manuscript" / "data_external" / "vcm_clustered.h5ad"]
if "SNRNA_CLUSTERED" in os.environ:
    CLUSTERED_PLACES.insert(0, Path(os.environ["SNRNA_CLUSTERED"]))
CLUSTERED = next((place for place in CLUSTERED_PLACES if place.exists()), CLUSTERED_PLACES[0])
GENE_LIST = ROOT / "results" / "04_ppre_score" / "PPRE_sitecount_ranked.bed"   # candidate genes, columns: ensembl_genes, symbol, score (made by code/04_ppre_score_and_gene_lists.Rmd)
SCORE_TABLE = ROOT / "results" / "04_ppre_score" / "PPRE_gene_scores_sitecount.csv"  # PPRE score per gene from the R pipeline (percentile within 100 promoter-length groups x 3 GC groups), with promoter length and GC
CONTROL_COUNTS = ROOT / "data" / "controls" / "random_motif33_gene_counts.csv.gz"  # sites per gene for the 500 control scores (columns n_...)

# output folder: every step writes to its own subfolder
OUT = ROOT / "results" / "08_snrnaseq"

# settings
N_TOP = int(os.environ.get("SNRNA_N_TOP", 2000))   # genes in the "top list"
MIN_NUCLEI = int(os.environ.get("SNRNA_MIN_NUCLEI", 100))   # a donor/cluster pseudobulk needs at least this many nuclei
CONTROL_GENES = ["ACADVL", "HADHA", "HADHB", "CPT1B"]
CM_LABEL = "cardiac muscle cell"
SEED = 0
