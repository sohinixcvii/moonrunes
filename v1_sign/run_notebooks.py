"""Execute notebooks of the scratch copy with the v1-sign kernel.  v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER.

Each notebook runs in its own folder of the copy, with a first check cell (removed before saving) that asserts the
patch is active in the kernel and that moonrunes is imported from the copy.  The executed notebook is saved back into
the copy and as <name>_v1sign.ipynb in notebooks_v1sign/.  For 10_paper_plots the last line of cell 25 is not run (it
writes a figure the paper does not use); its source is kept in the saved notebook.
"""
import copy
import sys
import time
import traceback
from pathlib import Path

import nbformat
from nbclient import NotebookClient

V = Path(__file__).resolve().parent
OUT = V / "notebooks_v1sign"
OUT.mkdir(exist_ok=True)
CHECK = ("import sys as _s\n_s.path.insert(0, {!r})\n".format(str(V / "repo" / "src")) +
         "import pygdsm.mckay25 as _m, moonrunes.config as _c\n"
         "assert _m.offset_coeffs[4] == 7492.34793, _m.offset_coeffs[4]\n"
         "assert str(_c.REPO_ROOT).startswith({!r}), _c.REPO_ROOT\n"
         "print('v1-sign patch active; REPO_ROOT', _c.REPO_ROOT)").format(str(V / "repo"))

failed = []
for rel in sys.argv[1:]:
    path = V / "repo" / rel
    nb = nbformat.read(path, as_version=4)
    run = copy.deepcopy(nb)
    is_pp = path.name == "10_paper_plots.ipynb"
    if is_pp:
        lines = run.cells[25].source.rstrip().split("\n")
        assert lines[-1].startswith('rhino_tods_figure("tris_beam"'), lines[-1]
        run.cells[25].source = "\n".join(lines[:-1])
    run.cells.insert(0, nbformat.v4.new_code_cell(CHECK))
    t0 = time.time()
    print("== running", rel, flush=True)
    try:
        NotebookClient(run, timeout=None, kernel_name="limtod-v1sign",
                       resources={"metadata": {"path": str(path.parent)}}).execute()
        status = "ok"
    except Exception:
        traceback.print_exc()
        status = "FAILED"
        failed.append(rel)
    out0 = "".join(o.get("text", "") for o in run.cells[0].get("outputs", [])).strip()
    print("   check cell:", out0, flush=True)
    run.cells.pop(0)
    if is_pp:
        run.cells[25].source = nb.cells[25].source
    nbformat.write(run, path)
    nbformat.write(run, OUT / (path.stem + "_v1sign.ipynb"))
    print("   {} in {:.0f} s".format(status, time.time() - t0), flush=True)
print("FAILED:", failed if failed else "none")
