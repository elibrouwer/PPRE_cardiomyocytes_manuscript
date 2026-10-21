"""make_notebook.py -- builds run_snrnaseq_figures.ipynb from run_snrnaseq_figures.py, so the notebook shows ALL the runner code in its cells
and cannot drift from the script. Run after every change of run_snrnaseq_figures.py:   python make_notebook.py
(The analysis functions themselves live in vcm_pseudobulk_pipeline.py, which both the script and the notebook import.)"""
import re
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).resolve().parent
src = (HERE / "run_snrnaseq_figures.py").read_text(encoding="utf8")
doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
head = src[src.index("import argparse"):src.index("class Runner:")].rstrip() + "\n"
head = head.replace("HERE = Path(__file__).resolve().parent", "HERE = Path.cwd()   # the folder of this notebook (the repository)")
cls = src[src.index("class Runner:"):src.index('if __name__ == "__main__":')].rstrip() + "\n"
assert "__file__" not in head, "a __file__ reference is left in the notebook code"

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
nb = nbf.v4.new_notebook()
nb.metadata["kernelspec"] = {"display_name": "Python [conda env:.conda-section2_3.11]", "language": "python", "name": "conda-env-.conda-section2_3.11-py"}
nb.cells = [
    md("# All snRNA-seq figures for the final PPRE score, in one run\n\nRun the cells from top to bottom. **All the code of the runner is in this notebook** (cells 3 and 4); the statistical and plotting functions it calls are in `vcm_pseudobulk_pipeline.py` in the same folder. This notebook is generated from `run_snrnaseq_figures.py` (`python make_notebook.py`), so the script and the notebook always contain the same code.\n\n**Pushing to GitHub.** After every stage the results are committed and pushed (`push=True` in the settings), so partial results are already online if the server is stopped. When `Results_final/RUN_FINISHED.txt` appears in the repository on GitHub, the run is complete and the server can be stopped. A failing push never stops the run (it is logged in `run_log.txt`).\n\nWhat the runner does:\n\n```\n" + doc.split("Output folder")[0].strip() + "\n```"),
    md("## 1. Settings\nOnly change the paths if your files are somewhere else."),
    code('from pathlib import Path\nfrom types import SimpleNamespace\n\nsettings = SimpleNamespace(\n    h5ad="C:/Users/Eli.Brouwer/Section2_snRNAseq/ACM_DCM_snRNAseq.h5ad",   # the full atlas\n    bed=str(Path.cwd() / "v3_gene_lists" / "PPRE_sitecount_ranked.bed"),   # final score, ranked\n    clustered=str(Path.cwd() / "Results" / "vcm_clustered.h5ad"),          # reused if it exists, otherwise the clustering is run\n    out=str(Path.cwd() / "Results_final"),\n    genotype="RBM20",\n    random_draws=200,                  # random gene sets for the control (0 = skip)\n    robustness_nn="10,15,20,30,50",    # n_neighbors of the re-clustering runs\n    push=True,                         # commit and push the results to GitHub after every stage\n    push_attempts=5,                   # tries per push (waits 30 s, 60 s, ... between tries)\n    only=None,                         # e.g. "F06" to re-run only that atlas figure (F01-F09); None = everything\n    min_cells=None,                    # testing only\n)\nsettings'),
    md("## 2. Runner code (1/2): imports, constants and the list of figures\nRun this cell; it defines nothing that takes time."),
    code(head),
    md("## 2. Runner code (2/2): the `Runner` class\nEvery analysis step is a method or a call below; read `_run` for the order of the whole analysis (gene list, clustering, atlas figures, depth, cluster characterisation, pseudobulk statistics, sub-state analyses, controls)."),
    code(cls),
    md("## 3. Check that pushing works (about 30 seconds)\nRun this once before the long run. It pushes a tiny test file and says whether it worked. If it does not work, fix the git login first; the analysis would still run, but the results would not reach GitHub."),
    code("Runner(settings).push_test()"),
    md("## 4. Run everything\nThis takes a while (the clustering robustness and the 200 random gene sets are the slow parts). Progress is printed; a failing step is logged and the rest still runs."),
    code("runner = Runner(settings)\nrunner.run()"),
    md("## 5. Check the result\nFirst the log (every step should say OK), then the numbers for the manuscript, then the list of figures."),
    code('from IPython.display import Markdown, display\nout = Path(settings.out)\nprint((out / "run_log.txt").read_text(encoding="utf-8")[:6000])'),
    code('display(Markdown((out / "numbers_for_manuscript.md").read_text(encoding="utf-8")))'),
    code('display(Markdown((out / "README_figures.md").read_text(encoding="utf-8")))'),
    md("The figures are in `Results_final/figures/` as PDFs; the tables are in `Results_final/tables/`."),
]
nbf.validate(nb)
nbf.write(nb, HERE / "run_snrnaseq_figures.ipynb")
print("notebook written:", len(nb.cells), "cells,", sum(len(c.source.splitlines()) for c in nb.cells if c.cell_type == "code"), "lines of code")
