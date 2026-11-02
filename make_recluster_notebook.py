"""make_recluster_notebook.py -- builds run_recluster_cardiomyocytes.ipynb from run_recluster_cardiomyocytes.py, so the notebook shows ALL the code and cannot drift from the script.
Run after every change of run_recluster_cardiomyocytes.py:   python make_recluster_notebook.py"""
import re
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).resolve().parent
src = (HERE / "run_recluster_cardiomyocytes.py").read_text(encoding="utf8")
doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
body = src[src.index("import argparse"):src.index('if __name__ == "__main__":')].rstrip() + "\n"
body = body.replace("HERE = Path(__file__).resolve().parent", "HERE = Path.cwd()   # the folder of this notebook (the repository)")
assert "__file__" not in body, "a __file__ reference is left in the notebook code"
marker = "# ------------------------------------------------------------------ run\n"
part1, part2 = body.split(marker, 1)
part2 = marker + part2

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
nb = nbf.v4.new_notebook()
nb.metadata["kernelspec"] = {"display_name": "Python [conda env:.conda-section2_3.11]", "language": "python", "name": "conda-env-.conda-section2_3.11-py"}
nb.cells = [
    md("# Re-normalised cardiomyocyte clustering: is it better than the atlas-PCA clustering?\n\nRun the cells from top to bottom. **All the code is in this notebook** (cells 3 and 4); the helper functions come from `vcm_pseudobulk_pipeline.py` and `run_ppre_hypothesis_tests.py` in the same folder. This notebook is generated from `run_recluster_cardiomyocytes.py` (`python make_recluster_notebook.py`), so the script and the notebook always contain the same code.\n\n**Do not run this at the same time as another runner**: they commit and push to the same repository.\n\n**Pushing to GitHub.** At the end the output folder is committed and pushed (`push=True`). Set `push=False` to keep everything local.\n\n**Time.** Several GB of memory and about one to two hours for the real data (311k nuclei, four variants). For a first look set `variants` to `\"atlas_pca,renorm_harmony_noppre\"`.\n\n```\n" + doc + "\n```"),
    md("## 1. Settings\nOnly change the paths if your files are somewhere else. `max_cells` must stay 0 for the real run (it is for tests only)."),
    code('from pathlib import Path\nfrom types import SimpleNamespace\n\nsettings = SimpleNamespace(\n    bed=str(Path.cwd() / "PPRE_sitecount_ranked_R_dedup.bed"),      # final score; the top 2,000 genes are the PPRE set\n    clustered=str(Path.cwd() / "Results" / "vcm_clustered.h5ad"),    # clustered cardiomyocytes (raw counts in .raw)\n    out=str(Path.cwd() / "Results_recluster"),\n    variants="atlas_pca,renorm,renorm_harmony,renorm_harmony_noppre",\n    n_hvg=3000,                        # variable genes\n    n_pcs=30,                          # principal components\n    subsamples=3,                      # 80 % subsamples for the stability check\n    draws=5000,                        # random gene sets for the PPRE comparison\n    max_cells=0,                       # 0 = all nuclei (tests only: subsample)\n    leiden_flavor="igraph",            # "leidenalg" only if igraph fails on this machine\n    push=True,                         # commit and push the output folder at the end\n    push_attempts=5,\n)\nsettings'),
    md("## 2. Code (1/2): embeddings, clustering and the criteria\nRun this cell; it only defines functions."),
    code(part1),
    md("## 2. Code (2/2): the run and the push\nRun this cell; it only defines `run` and `publish`."),
    code(part2),
    md("## 3. Run\nProgress is printed for every variant. The result is reported whatever it is."),
    code("LEIDEN_FLAVOR = settings.leiden_flavor\nout = run(settings)"),
    md("## 4. Push to GitHub\nSkip this cell if `push=False`. If the push fails, run `git pull --rebase --autostash` and `git push` in a terminal later; the commit stays local."),
    code("if settings.push:\n    publish(out, settings)"),
    md("## 5. Check the result\nThe table of criteria first, then the figure."),
    code('from IPython.display import Markdown, display\nout = Path(settings.out)\ndisplay(Markdown((out / "numbers_recluster.md").read_text(encoding="utf-8")))'),
    code('from IPython.display import IFrame\nprint("figure:", out / "figures" / "recluster_comparison.pdf")\nprint((out / "run_log.txt").read_text(encoding="utf-8")[-3000:])'),
]
nbf.validate(nb)
nbf.write(nb, HERE / "run_recluster_cardiomyocytes.ipynb")
print("notebook written:", len(nb.cells), "cells,", sum(len(c.source.splitlines()) for c in nb.cells if c.cell_type == "code"), "lines of code")
