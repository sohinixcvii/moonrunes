# v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER

McKay et al. (2025) offset polynomial with the arXiv v1 sign of the x⁴ term (+7492.34793) instead of the v4 /
pygdsm 1.7.1 sign (−7492.34793). Everything here was run on an isolated copy of the repo, with the coefficient
patched in memory only. v4 = the committed products in the repo (commit f186bd1). v1 = this run.

## Summary

- **The v1 sign makes the GINAN-corrected GSM2016 negative everywhere above 350 MHz.** At 350 MHz T_off becomes
  336.51 K instead of 15.09 K (F stays 1.534). The corrected model along the ring is −314 K (median) at 408 MHz,
  −147 K at 600 MHz and −86 K at 820 MHz, against +33, +15 and +8 K with v4.
- **In the RHINO band it moves towards our prediction.** T_off grows from 184 to 507 K at 60 MHz and from 145 to
  211 K at 80 MHz. The GINAN model drops from 13–18 % warmer than our prediction (TRIS beam) to 2–7 % warmer, and
  through the RHINO beam from 14–16 % to 2–9 %.
- **Nothing else changes.** Our prediction, the Haslam correction (s, o), every other model and the model selection
  are bit-identical to v4 (checked column by column).

## What was run

- **Copy of the repo:** without `.git`. `configs/run_pipeline.yaml` has every external and output path made
  absolute: limTOD, the TRIS archive, rhino-beams, `run.outputs_dir`, `pipeline.output_dir`,
  `pipeline.model_comparison_config`. `res/` and `external/` were copied, not symlinked, so nothing can write back
  to the repo.
- **The patch:** `patch/sitecustomize.py`, active only with `PYTHONPATH=<this folder>/patch` and `V1SIGN_PATCH=1`,
  sets `pygdsm.mckay25.offset_coeffs[4] = +7492.34793` at interpreter start-up. site-packages was not edited.
  - Sanity check before running: the patched function gives 507.07, 401.67, 323.74, 262.00, 211.18, 133.30, 79.95,
    10.01 and 336.51 K at 60, 65, 70, 75, 80, 90, 100, 145 and 350 MHz (all within 0.006 K of the expected v1
    values).
  - Every notebook kernel ran a check cell first, confirming the patch and that `REPO_ROOT` was the copy.
  - `logs/patch_events.log` records 65 patched interpreter starts.
- **Steps re-run:** which steps use the polynomials was checked in the code, not assumed.
  - **Step 2 `ring_tods`:** `_sky_model_maps_408` and `_sky_model_maps_tris` evaluate GINAN at 350 MHz.
  - **Step 6 `predict_408`:** reads step 2's `sky_tods.npz`.
  - **Step 7 `rhino`:** `ginan(f)` at 60–80 MHz. Its sky-model cache key does not include the coefficients, so the
    copied v4 cache was moved to `stale_v4_cache/` first.
  - **Report:** rewritten.
- **Steps not re-run:**
  - **Steps 0, 1, 3, 4, 5:** they do not use GINAN. Steps 3–5 read only the data TODs, and after the v1 step 2
    `ring_tods.npz` is identical to the committed one (`check_step2.py`).
  - **What step 2 changed:** only `model408::GSM2016, GINAN correction`, the two `modeltris::…GINAN…` TODs and
    `sky_tods` entry 5 (GINAN). Steps 6–7: only GINAN columns and rows changed.
- **Notebooks**, run in the copy with `run_notebooks.py`: Parts A, B, E, F, G and `10_paper_plots`. The last line
  of cell 25 (the unused TRIS-beam RHINO figure) was not run. Figures went to `figures_v1sign/`.
  - **Part E failed on the first pass,** in its T–T index cell. The v1 GINAN 408 MHz TOD has no positive samples,
    and the York fit requires T > 0.
  - **Guard added, in the copy only:** `york_beta` and `ols_beta` (cell 34) return NaN when fewer than 3 points
    pass. The un-guarded version is in `logs/Part_E_before_guard_patch.ipynb`. Part E and `10_paper_plots` were
    then re-run.

| Run | Time |
|---|---|
| Step 2 | 1193 s |
| Step 6 | 2 s |
| Step 7 | 563 s |
| Notebooks, first pass | ~240 s (A 4, B 5, E 90 failed, F 4, G 4, paper plots 130) |
| Re-run of E and paper plots | 91 + 125 s |
| **Total** | **≈ 37 min**, plus a first attempt killed externally after 21 s (`logs/run_all.attempt1_killed.log`) |

## Comparison

The full tables are in `compare_tables_v1sign.md` (made by `compare.py`). The key rows:

### GINAN-corrected GSM2016 at 408 MHz (step 6; power law, baseline selection with TRIS excluded)

| | v4 | v1 sign |
|---|---|---|
| GINAN ring mean | 31.33 K | −316.95 K |
| GINAN − prediction, median (range) | +0.50 K (−7.35 to +12.44) | −346.73 K (−360.27 to −333.71) |
| tab:408-residuals row: median, rms, χ²/N | +0.50 K (+1.6 %), 5.67 K (21.8 %), 1082 | −346.7 K (−1078 %), 348.7 K (1322 %), 4.25×10⁶ |
| Rank (of 7) | 6 | 7 (swaps with Irfan) |
| tab:scale-offset, all samples: a, b | 1.496 ± 0.041, −16.12 ± 1.18 K | 1.566 ± 0.240, −366.5 ± 8.4 K |
| tab:scale-offset, without Cygnus: a, b | 1.618 ± 0.056, −19.04 ± 1.49 K | 1.945 ± 0.433, −376.7 ± 12.9 K |
| Part G line through GINAN: s, o, scatter | 1.438, −9.50 K, 1.16 K | 1.596, −362.26 K, 2.26 K |
| **Haslam correction (s, o), all samples** | **0.983, +3.80 K** | **0.983, +3.80 K (unchanged)** |
| **Haslam correction (s, o), without Cygnus** | **0.948, +4.55 K** | **0.948, +4.55 K (unchanged)** |

The ranking of the other six models is unchanged.

### RHINO band, median (GINAN − this work) / this work

| ν (MHz) | TRIS beam, v4 | TRIS beam, v1 | RHINO beam, v4 | RHINO beam, v1 |
|---|---|---|---|---|
| 60 | +17.8 % | +2.4 % | +14.4 % | +2.4 % |
| 65 | +18.0 % | +5.1 % | +16.1 % | +5.8 % |
| 70 | +16.3 % | +6.0 % | +15.8 % | +7.3 % |
| 75 | +14.2 % | +6.3 % | +15.0 % | +8.1 % |
| 80 | +12.6 % | +6.7 % | +14.3 % | +9.2 % |

Ranking by |median %|, closest first (the other models are unchanged; per-frequency orderings are in
`compare_tables_v1sign.md`):
- **TRIS beam:** GINAN moves from 4th–5th to 2nd at 60 MHz, 3rd at 65 MHz and 4th at 70–80 MHz. It is now always
  ahead of LFSM.
- **RHINO beam:** GINAN moves from 4th–5th to 2nd at 60 MHz and 4th at 65–80 MHz. It is now always ahead of LFSM.

### tab:step1, GSM2016 + GINAN (Part E; TRIS = a·model + b, weighted least squares, y errors only)

| Band | rms before cal. | a | b | rms after cal. |
|---|---|---|---|---|
| 600.5 MHz, v4 | 3.20 K | 0.654 ± 0.008 | +2.85 ± 0.13 K | 0.63 K |
| 600.5 MHz, v1 | 165.39 K | 0.216 ± 0.009 | +45.06 ± 1.35 K | 1.84 K |
| 817.8 MHz, v4 | 3.36 K | 0.582 ± 0.011 | +0.33 ± 0.10 K | 0.32 K |
| 817.8 MHz, v1 | 98.46 K | 0.100 ± 0.005 | +14.26 ± 0.47 K | 0.96 K |

Other numbers at the TRIS frequencies:

| | v4 | v1 |
|---|---|---|
| Median GINAN − TRIS | +2.40 K (600), +3.19 K (820) | −159.0 K (600), −91.0 K (820) |
| Correlation of GINAN − GSM2016 with GSM2016 | 0.994 (600), 0.975 (820) | 0.896 (600), 0.858 (820) |
| T–T β of the 408 MHz GINAN TOD vs TRIS | −3.40, −3.06 | undefined (no positive samples) |

## Paper numbers that would change

Line numbers are from `main.tex` as of 2026-11-25. Every GINAN number above 350 MHz changes; the RHINO-band ones
shrink.

| Line | Now (v4) | With the v1 sign |
|---|---|---|
| 339, 356 | T_off = 15.09 K (F = 1.534) | T_off = 336.51 K (F unchanged) |
| 364 | GINAN makes GSM2016 warmer by +2.40 K, largest scatter (rms 3.2 K) | −159 K colder, rms 165 K |
| 399 (tab:step1) | GINAN row | see the table above |
| 452 | β = −3.40, −3.06 | undefined |
| 537 | smallest median offset (+0.50 K), largest scatter (rms 5.67 K), rank 6 | −346.7 K, rms 348.7 K, last |
| 539 | swings from −7.3 K (RA ≈ 150°) to +12.4 K | −360 to −334 K, always below the prediction |
| 564 (tab:408-residuals) | +0.50, +1.6 %, 5.67, 21.8 % | −346.7, −1078 %, 348.7, 1322 % |
| 575 | GINAN the farthest point, (1.50, −16.1 K) | (1.57, −366.5 K) |
| 594 (tab:scale-offset) | GINAN rows | see the table above |
| 606 | s = 1.438, o = −9.50 K, scatter 1.16 K | 1.596, −362.3 K, 2.26 K |
| 640 (TRIS beam) | GINAN 13–18 % warmer | 2–7 % warmer |
| 656, 666, 687, 713 (RHINO beam) | GINAN 14–16 % warmer; "LFSM and GINAN 14–19 %" | GINAN 2–9 % warmer; LFSM 15–19 % unchanged |
| 668 | correlation 0.994 / 0.975; "an outlier … because of its scale rather than its offset" | 0.896 / 0.858; the offset would dominate |
| 290 | 0.41 K for GINAN (Part A, beam-matched vs native TOD) | not re-derivable: Part A compares against cached "old" TODs made with v4 coefficients, so its v1 GINAN row (−347 K) is a v1-vs-v4 mismatch, not a beam effect |

**Unchanged:** our prediction, all Haslam numbers, every other model's numbers, the model selection, and lines 126
and 356 apart from T_off.

## Where everything is

All paths are under
`/private/tmp/claude-502/-Users-user-Documents-Codes-project3-moonrunes/3248f05b-fe24-42c1-9c34-ccb06f632db3/scratchpad/v1_sign_run/`.

| Path | What it is |
|---|---|
| `REPORT_v1sign.md` | this report |
| `compare_tables_v1sign.md`, `compare.py` | the full comparison |
| `figures_v1sign/` | figs 1–10, PDF and PNG, each also as `*_v1sign.*` |
| `notebooks_v1sign/*_v1sign.ipynb` | the executed notebooks |
| `repo/paper_outputs/pipeline/` | the v1 pipeline products (steps 2, 6, 7 and the report re-run; 0, 1, 3–5 copies of v4) |
| `repo/paper_outputs/phil_plots/`, `repo/test_outputs/` | the v1 notebook outputs |
| `patch/sitecustomize.py`, `run_all.sh`, `run_notebooks.py`, `check_step2.py`, `jupyter/` | how it was run |
| `logs/` | run logs and patch events |
| `stale_v4_cache/` | step 7's v4 sky-model cache, moved out of the copy |
