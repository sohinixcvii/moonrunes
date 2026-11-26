"""After the v1-sign step 2: the data TODs (read by steps 3-5, which are not rerun) must equal the committed ones;
list which sky-model arrays changed (expected: GINAN only).  v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER."""
import json
import sys

import numpy as np

A = "/Users/user/Documents/Codes/project3/moonrunes/paper_outputs/pipeline/step2_ring_tods/"
B = ("/private/tmp/claude-502/-Users-user-Documents-Codes-project3-moonrunes/3248f05b-fe24-42c1-9c34-ccb06f632db3/"
     "scratchpad/v1_sign_run/repo/paper_outputs/pipeline/step2_ring_tods/")


def eq(x, y):
    return x.shape == y.shape and np.array_equal(x, y, equal_nan=x.dtype.kind == "f")


bad = False
for f in ("ring_tods.npz", "beam_matched_tods.npz", "sky_tods.npz"):
    a, b = np.load(A + f, allow_pickle=True), np.load(B + f, allow_pickle=True)
    if set(a.files) != set(b.files):
        print(f, "KEY SETS DIFFER", set(a.files) ^ set(b.files))
        bad = True
    diff = [k for k in a.files if k in b.files and not eq(a[k], b[k])]
    if f == "sky_tods.npz":
        names = [str(n) for n in a["names"]]
        diff = [(k, names[int(k.split("_")[1])]) for k in diff]
    print(f, "differing arrays:", diff)
    if f == "ring_tods.npz" and diff:
        bad = True
for f in ("beam_matched_tods_key.json", "sky_tods_key.json"):
    try:
        print(f, "identical" if json.load(open(A + f)) == json.load(open(B + f)) else "differs")
    except FileNotFoundError as e:
        print(f, "missing:", e)
sys.exit(1 if bad else 0)
