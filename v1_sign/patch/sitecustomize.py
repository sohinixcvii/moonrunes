"""v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER.

Loaded at interpreter start-up only when this folder is on PYTHONPATH and V1SIGN_PATCH=1.  Sets the x^4
coefficient of pygdsm's McKay et al. (2025) offset polynomial to the arXiv v1 value (+7492.34793; v4 and
pygdsm 1.7.1 have -7492.34793).  Nothing in site-packages is edited: the module's list is changed in memory,
and generate_mckay25_correction reads that list at call time.
"""
import os

if os.environ.get("V1SIGN_PATCH") == "1":
    import pygdsm.mckay25 as _m
    if _m.offset_coeffs[4] != -7492.34793:
        raise RuntimeError("v1-sign patch: unexpected offset_coeffs[4] = {!r}".format(_m.offset_coeffs[4]))
    _m.offset_coeffs[4] = +7492.34793
    _log = os.environ.get("V1SIGN_LOG")
    if _log:
        with open(_log, "a") as fh:
            fh.write("pid {} patched offset_coeffs[4] -> +7492.34793\n".format(os.getpid()))
