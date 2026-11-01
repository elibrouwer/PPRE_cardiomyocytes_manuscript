"""make_hypothesis_notebook_2.py -- builds run_ppre_hypothesis_tests_2.ipynb from run_ppre_hypothesis_tests_2.py, so the notebook shows ALL the code of tests 3 and 4 in its cells
and cannot drift from the script. Run after every change of the script:   python make_hypothesis_notebook_2.py"""
import re
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).resolve().parent
src = (HERE / "run_ppre_hypothesis_tests_2.py").read_text(encoding="utf8")
doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
body = src[src.index("import argparse"):src.index('if __name__ == "__main__":')].rstrip() + "\n"
body = body.replace("HERE = Path(__file__).resolve().parent", "HERE = Path.cwd()   # the folder of this notebook (the repository)")
assert "__file__" not in body, "a __file__ reference is left in the notebook code"
head, rest = body.split("# ------------------------------------------------------------------ statistics", 1)
head = head.rstrip() + "\n"; rest = "# ------------------------------------------------------------------ statistics" + rest

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
nb = nbf.v4.new_notebook()
nb.metadata["kernelspec"] = {"display_name": "Python [conda env:.conda-section2_3.11]", "language": "python", "name": "conda-env-.conda-section2_3.11-py"}
nb.cells = [
    md("# Tests 3 and 4 of the final PPRE gene list: between-donor variability and co-expression coherence\n\nRun the cells from top to bottom. **All the code of these two tests is in this notebook** (cells 3 and 4). It uses the helper functions `ols_t`, `random_sets` and `set_test` of `run_ppre_hypothesis_tests.py` and the pipeline functions of `vcm_pseudobulk_pipeline.py`, both in the same folder. This notebook is generated from `run_ppre_hypothesis_tests_2.py` (`python make_hypothesis_notebook_2.py`), so the script and the notebook always contain the same code.\n\n**Do not run this at the same time as another run that pushes to GitHub** (the snRNA-seq runner or the first hypothesis notebook): they share one repository.\n\nThe design, fixed before any result was looked at:\n\n```\n" + doc + "\n```"),
    md("## 1. Settings\nOnly change the paths if your files are somewhere else. The output folder is `Results_hypothesis_tests_2`."),
    code('from pathlib import Path\nfrom types import SimpleNamespace\n\nsettings = SimpleNamespace(\n    bed=str(Path.cwd() / "PPRE_sitecount_ranked_R_dedup.bed"),          # final score, one row per Ensembl ID; the top 2,000 genes are tested\n    clustered=str(Path.cwd() / "Results" / "vcm_clustered.h5ad"),        # clustered cardiomyocytes (must exist; no clustering is run here)\n    covariates=str(Path.cwd() / "PPRE_promoter_covariates.csv"),         # promoter GC and length, for the GC-matched sensitivity analysis (skipped if missing)\n    out=str(Path.cwd() / "Results_hypothesis_tests_2"),\n    draws=10000,                       # random gene sets per test\n    min_cells=100,                     # minimum nuclei per donor\n    push=True,                         # commit and push the output folder at the end\n    push_attempts=5,                   # tries per push (waits 30 s, 60 s, ... between tries)\n)\nsettings'),
    md("## 2. Code (1/2): imports and constants\nRun this cell; it defines nothing that takes time."),
    code(head),
    md("## 2. Code (2/2): statistics, the two tests and the push\nRun this cell; it only defines functions (`residuals`, `excess_variability`, `standardise`, `coherence`, `empirical`, `run`, `publish`)."),
    code(rest),
    md("## 3. Run the tests\nThis loads the clustered cardiomyocytes (a few minutes), sums the counts per donor and draws the random gene sets. Test 4 needs a correlation for every random set and takes a few extra minutes. The result is reported whatever it is."),
    code("out = run(settings)"),
    md("## 4. Push to GitHub\nSkip this cell if `push=False`. If the push fails, run `git pull --rebase --autostash` and `git push` in a terminal later; the commit stays local."),
    code("if settings.push:\n    publish(out, settings)"),
    md("## 5. Check the result"),
    code('from IPython.display import Markdown, display\nout = Path(settings.out)\nprint((out / "run_log.txt").read_text(encoding="utf-8")[:6000])'),
    code('display(Markdown((out / "numbers_hypothesis_tests_2.md").read_text(encoding="utf-8")))'),
    md("The figure is `Results_hypothesis_tests_2/figures/H3_H4_random_sets.pdf` and the tables are in `Results_hypothesis_tests_2/tables/`."),
]
nbf.validate(nb)
nbf.write(nb, HERE / "run_ppre_hypothesis_tests_2.ipynb")
print("notebook written:", len(nb.cells), "cells,", sum(len(c.source.splitlines()) for c in nb.cells if c.cell_type == "code"), "lines of code")
