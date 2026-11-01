"""make_hypothesis_notebook.py -- builds run_ppre_hypothesis_tests.ipynb from run_ppre_hypothesis_tests.py, so the notebook shows ALL the code of the tests in its cells
and cannot drift from the script. Run after every change of run_ppre_hypothesis_tests.py:   python make_hypothesis_notebook.py"""
import re
from pathlib import Path
import nbformat as nbf

HERE = Path(__file__).resolve().parent
src = (HERE / "run_ppre_hypothesis_tests.py").read_text(encoding="utf8")
doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
body = src[src.index("import argparse"):src.index('if __name__ == "__main__":')].rstrip() + "\n"
body = body.replace("HERE = Path(__file__).resolve().parent", "HERE = Path.cwd()   # the folder of this notebook (the repository)")
assert "__file__" not in body, "a __file__ reference is left in the notebook code"
stats_part, rest = body.split("# ------------------------------------------------------------------ statistics", 1)
stats_part = stats_part.rstrip() + "\n"
code_stats = "# ------------------------------------------------------------------ statistics" + rest

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
nb = nbf.v4.new_notebook()
nb.metadata["kernelspec"] = {"display_name": "Python [conda env:.conda-section2_3.11]", "language": "python", "name": "conda-env-.conda-section2_3.11-py"}
nb.cells = [
    md("# Two pre-specified donor-level tests of the final PPRE gene list\n\nRun the cells from top to bottom. **All the code of the tests is in this notebook** (cells 3 and 4); the helper functions of the snRNA-seq pipeline are in `vcm_pseudobulk_pipeline.py` in the same folder. This notebook is generated from `run_ppre_hypothesis_tests.py` (`python make_hypothesis_notebook.py`), so the script and the notebook always contain the same code.\n\n**Do not run this at the same time as the snRNA-seq runner**: both commit and push to the same repository. Wait until `RUN_FINISHED.txt` of the runner is on GitHub.\n\n**Pushing to GitHub.** At the end the output folder is committed and pushed (`push=True` in the settings). Set `push=False` to keep everything local.\n\nThe design, fixed before any result was looked at:\n\n```\n" + doc + "\n```"),
    md("## 1. Settings\nOnly change the paths if your files are somewhere else. The output folder is `Results_hypothesis_tests` (check the spelling: it must contain *hypothesis*)."),
    code('from pathlib import Path\nfrom types import SimpleNamespace\n\nsettings = SimpleNamespace(\n    bed=str(Path.cwd() / "PPRE_sitecount_ranked_R_dedup.bed"),     # final score, one row per Ensembl ID; the top 2,000 genes are tested\n    clustered=str(Path.cwd() / "Results" / "vcm_clustered.h5ad"),   # clustered cardiomyocytes (must exist; no clustering is run here)\n    out=str(Path.cwd() / "Results_hypothesis_tests"),\n    draws=10000,                       # random gene sets per test\n    min_cells=100,                     # minimum nuclei per donor\n    push=True,                         # commit and push the output folder at the end\n    push_attempts=5,                   # tries per push (waits 30 s, 60 s, ... between tries)\n)\nsettings'),
    md("## 2. Code (1/2): imports and constants\nRun this cell; it defines nothing that takes time."),
    code(stats_part),
    md("## 2. Code (2/2): statistics, the two tests and the push\nRun this cell; it only defines functions (`ols_t`, `partial_rho`, `random_sets`, `set_test`, `run`, `publish`)."),
    code(code_stats),
    md("## 3. Run the tests\nThis loads the clustered cardiomyocytes (a few minutes), sums the counts per donor, fits the two tests and draws the random gene sets. Progress is printed. The result is reported whatever it is."),
    code("out = run(settings)"),
    md("## 4. Push to GitHub\nSkip this cell if `push=False`. If the push fails, run `git pull --rebase --autostash` and `git push` in a terminal later; the commit stays local."),
    code("if settings.push:\n    publish(out, settings)"),
    md("## 5. Check the result\nThe numbers first, then the figure."),
    code('from IPython.display import Markdown, display\nout = Path(settings.out)\nprint((out / "run_log.txt").read_text(encoding="utf-8")[:6000])'),
    code('display(Markdown((out / "numbers_hypothesis_tests.md").read_text(encoding="utf-8")))'),
    md("The figure is `Results_hypothesis_tests/figures/H1_H2_random_sets.pdf` and the tables are in `Results_hypothesis_tests/tables/`."),
]
nbf.validate(nb)
nbf.write(nb, HERE / "run_ppre_hypothesis_tests.ipynb")
print("notebook written:", len(nb.cells), "cells,", sum(len(c.source.splitlines()) for c in nb.cells if c.cell_type == "code"), "lines of code")
