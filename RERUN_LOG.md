# RERUN_LOG: all 120 ring samples as the baseline (no Cygnus A mask)

Started 2026-12-08, runs finished 2026-12-10. Nothing in `main.tex` or the paper repo was changed, and nothing was committed.
No branch was created: CLAUDE.md hard rule 1 forbids `git branch`/`checkout`. Instead, the pre-edit notebooks were copied to
`../moonrunes_backup_2026-12-08/notebooks/` first.

**No existing output was overwritten.** Each run executed a *copy* of the edited notebook, with its output folder
redirected into `paper_outputs/allsamples/`. The executed copies are in `paper_outputs/allsamples/notebooks/`. In the original
notebooks only the cell sources listed below were edited; their stored outputs were left as they were, so those outputs are now **stale**: they still show the 103-sample results.

Marks: **▲** = changes by more than 1 % (relative) or more than 0.1 K.

## 13-point evidence (every run)

- Every run reads step 5's products in `paper_outputs/pipeline/step5_fit/`, made with `configs/run_pipeline.yaml`.
  `pipeline.fit_data_sets()` returns 13 data sets: LWA1 35, 38, 40, 45, 50, 60, 70, 74, 80, Maipu 45, TRIS 600, TRIS 820, Stockert 1420.
- Part H: N = 1560 = 13 × 120 (old check run: N = 1339 = 13 × 103).
- Part I: the baseline row shows "number of surveys 13". Part L: its cell 3 prints the 13 data sets.
- Figure 9: cell 22 prints "13 data sets" and reads the switch `pipeline.predict_408.exclude_cygnus: false`.
- Figure 9's all-survey fit (g = 1.0169, z = −3.866 K) equals step 6's all-sample row in `scale_offset_408.csv` (below).

## Runs

| Notebook | Cells changed (in the original) | Cells run | Output folder |
|---|---|---|---|
| Part H (zero-level offsets) | 1, 2, 4, 7, 13, 15, 19, 21, 24 | all | `allsamples/part_H/zero_level_offsets/` |
| Part H, *unchanged* 103-sample check | none (backup copy) | all | `allsamples/check_mask103/zero_level_offsets/` |
| Part I (robustness) | 1, 3, 5, 11, 12 | all | `allsamples/part_I/robustness_check/` (reads `part_H`) |
| Part L (Fisher) | 0, 1, 3, 5, 7, 11, 13 | all | `allsamples/part_L/fisher_share/` |
| 10_paper_plots (Fig 9) | 21 (md), 22 | 1, 22, 23 | `allsamples/fig9/fig9_skymodel_tris_anchor_gz_ALLSAMPLES.pdf/.png` |
| Part K2 (beam variants) | 63, 64, 68, 70, 71, 73, 74, 75, 76, 77 | 1, 64, 66, 68, 70, 72, 74, 76 | `allsamples/k2_beam_variants/` (cache copied from `test_outputs/beam_variants/cache`, key unchanged) |

Changes made only in the executed copies (the original notebooks are unchanged here):
- The output paths, as above.
- Part H cell 2: `AUDIT_MD` points to `../moonrunes_archive_2026-11-20/docs/inputs_audit/inputs_audit.md`. The file had
  been archived, so Part H stopped at cell 12. Part H uses it only for a reference check: it asserts that the archived
  ẑ = 1.737 ± 0.043 / 0.516 ± 0.027 K matches. *Fixed 2026-12-11:* the original notebook now reads ẑ from step 0's `outputs/stage1/stage1_manifest.json` instead (QUICKSTART item 20).
- nb10 cell 23: saves under the `_ALLSAMPLES` name and prints the β scan.

Part H took 15 h (54 021 s), dominated by the profile scans. The others took seconds.

**Why the old Part H numbers come from a fresh run:** Part H's stored CSVs were six-point (N = 618 = 6 × 103), so they
could not serve as the old values. The unchanged notebook was therefore re-run on 103 samples with 13 points, and it reproduces
every Part H number in the paper exactly (below). So the 103 → 120 differences are due to the samples alone.

**Reproduction checks kept on 103 samples:** Part I and Part L each check against notebook 08's six-survey values,
which were made on 103 samples. Those checks now run on the ±25° sensitivity set (103 samples) and still pass
("REPRODUCED"). The baseline itself is asserted to be 120 samples.

**Part I table: 45 → 47 rows.** ±25° is now a labelled sensitivity set (2 extra rows: power law and curved). Without those 2 rows there are 45.

## Results: old (103) vs new (120)

### Part H (13 points)
| Quantity | Paper / old (103) | New (120) | |
|---|---|---|---|
| χ²/dof, (1) power law, offsets on all | 11.38 | 12.56 | ▲ |
| χ²/dof, (4) baseline power law | 0.646 | 0.669 | ▲ |
| χ²/dof, reference power law, o = 0 | 188.9 | 174.1 | ▲ |
| χ²/dof, (3) curved, offsets on all | 0.694 | 0.660 | ▲ |
| Maipu offset, (3) | −213.2 ± 31.7 K | −212.3 ± 31.5 K | ▲ (0.9 K; < 0.03σ) |
| median C, (3) | −0.157 | −0.157 | |
| median C, curved without offsets | −0.132 | −0.126 | ▲ (4.4 %) |
| (g, z), (1) | (1.029, −5.41 K) | (0.990, −4.33 K) | ▲ both |
| (g, z), (3) | (0.999, −7.12 K) | (0.960, −6.12 K) | ▲ both |
| curved better (Δχ² > 2), baseline | 92 of 103 | 106 of 120 | |

The (g, z) fits are `Haslam = g P + z` (York, both errors; s = 1/g, o = −z/g). The Part H Summary text (59 of 103 etc.) is from the six-point run and was already stale.

### Part I (13 points)
The paper's Part I numbers are from an older code version. The stored 103-sample table has 29 rows and gives
"without TRIS 600" = (1.112, −3.53), not the paper's (1.130, −4.27), so the "old" column below quotes the paper. Status: **unverified**.

| Quantity | Paper (103) | New (120) | |
|---|---|---|---|
| baseline | (1.055, −4.80) | (1.017, −3.87) = step 6 | ▲ |
| other single-survey / LWA1 / best-three subsets | Δg < 0.01, Δz < 0.7 K | Δg < 0.006, Δz < 0.31 K (largest: without Maipu) | |
| without TRIS 600 | (1.130 ± 0.065, −4.27 ± 1.65) | (1.086 ± 0.045, −3.32 ± 1.25) | ▲ |
| TRIS only | (0.987, −7.63) | (0.932, −5.88) | ▲ |
| Cygnus ±25° (sensitivity) | (now the baseline) | (1.055 ± 0.054, −4.80 ± 1.47) | |
| ±15° / ±35° vs ±25° | Δz < 0.2 K | (1.048, −4.65) / (1.056, −4.78); vs **all-sample** baseline Δz = −0.78 / −0.91 K | ▲ |
| halves RA < / ≥ 200° | 67: (1.045, −4.22); 36: (1.118, −7.17) | 67: (1.045, −4.22); 53: (1.026, −4.75) | ▲ second half |
| curved PL, every subset | g 0.96–1.07, z −4.7 to −8.5 K | g 0.925–0.994, z −3.84 to −6.21 K | ▲ |
| all combinations | 45: g 0.96–1.13, z −4.2 to −8.5 K | 47: g 0.925–1.086, z −3.32 to −6.21 K (45 without ±25°: z to −6.14) | ▲ |

The statement "scale consistent with unity, offset negative in every case" still holds.

### Part L (13 points)
| Quantity | Paper | Old stored (103) | New (120) | |
|---|---|---|---|---|
| TRIS 600 median share | 88 % | 0.879 | 0.904 | ▲ |
| TRIS 600 share range | 78–95 % | 0.777–0.947 | 0.777–0.970 | ▲ max |
| Maipu 45 median share | 11 % | 0.107 | 0.086 | ▲ |
| σ(ln A), all | 0.006 | 0.00588 | 0.00530 | ▲ |
| σ(ln A), without TRIS 600 | 0.065 | 0.0648 | 0.0553 | ▲ |
| σ(ln A), without both TRIS | 0.23 | 0.233 | 0.205 | ▲ |
| largest other leave-one-out change | < 2×10⁻⁵ | 1.1×10⁻⁵ (6-pt) | 8.9×10⁻⁶ (TRIS 820) | |

### Figure 9 (nb10 cell 22; config switch `exclude_cygnus: false`)
| Quantity | Old (103) | New (120) | |
|---|---|---|---|
| (a) TRIS only | 0.987 ± 0.072, −7.63 ± 2.40 | 0.932 ± 0.046, −5.88 ± 1.67 | ▲ |
| (b) without TRIS | 1.437 ± 0.179, −15.02 ± 4.95 | 1.362 ± 0.110, −13.11 ± 3.31 | ▲ |
| (c) all surveys | 1.055 ± 0.054, −4.80 ± 1.47 | 1.017 ± 0.038, −3.87 ± 1.14 | ▲ |
| ratio σ(b)/σ(c) ("more than three times") | 3.3 / 3.4 | 2.9 / 2.9 | ▲ wording |
| fixed-β scan, β = −2.2 → −3.0 | g 1.161 → 0.851 | g 1.109 → 0.813 | ▲ |
| β where g = 1 | −2.58 | ≈ −2.47 (interpolated in ln g) | ▲ |
| Δβ that moves g by σ_g | 0.13 | ≈ 0.10 | ▲ |
| z along the scan | −4.23 K | −3.09 K | ▲ |
| g at TRIS pair median β | 0.866 (β −2.956) | 0.841 (β −2.913) | ▲ |
| g at TRIS T–T β −2.643 | 0.977 | 0.934 | ▲ |
| g at all-survey median β | 1.038 (β −2.487) | 0.992 (β −2.487) | ▲ |

The previous version marked the six-survey median β (−2.484 → 1.039) from notebook 08. That value exists only on 103 samples, so
the cell now marks the all-survey median β of the samples it uses. The nb08 assert is skipped on 120 samples.

**Colour-vision check** (Figure 9's ellipse colours #E69F00 / #56B4E9 / #009E73, ink #1F2A44; CAM02-UCS ΔE, simulated as in `check_figures_cvd.ipynb`):

| View | Closest pair | ΔE |
|---|---|---|
| normal | sky blue / green | 31.5 |
| protan | orange / green | 20.7 |
| deutan | orange / green | 30.5 |
| tritan | sky blue / green | 13.7 |
| **grayscale** | **orange ("TRIS only") / sky blue ("without TRIS")** | **0.8** (flagged) |

This was already true before (colours not changed by this task): in grayscale, (a) and (b) can only be told apart by the legend labels.

### Part K2 beam variants, cell 64: THE OPEN QUESTION from the last audit round
This is the question flagged at `main.tex` 305–307 ("confirm whether it should now use all 120 samples"). The answer
changes the sentences at main.tex ~309. GSM2016 at 600.5 MHz (TRIS σ ≈ 0.067 K):

| Variant | Old (103): rms K / σ / n > σ / max | New (120): rms K / σ / n > σ / max | |
|---|---|---|---|
| V1 E plane rolled west | 0.026 / 0.38 / **4** (RA 69–78) / 0.077 | 0.046 / 0.69 / **12** (4 near RA 75 + 8 at RA 300–321) / 0.193 | ▲ |
| V2 E plane on meridian | 0.014 / 0.21 / 0 / 0.041 | 0.024 / 0.35 / **5** (RA 306–318) / 0.093 | ▲ |
| V3 planes swapped | 0.124 / 1.85 / **51 ("about half")** / 0.324 | 0.161 / 2.39 / **66 of 120** / 0.558 | ▲ |
| V4a elliptical | 0.018 / 0.27 / 0 / 0.055 | 0.025 / 0.36 / **3** (RA 303–309) / 0.071 | |
| V4b linear in power | 0.006 / 0.09 / 0 / 0.016 | 0.010 / 0.14 / 0 / 0.035 | |
| V4c FWHM linear in angle | 0.017 / 0.26 / 0 / 0.041 | 0.024 / 0.36 / **4** (RA 303–312) / 0.096 | |

| Other quantity | Old (103) | New (120) | |
|---|---|---|---|
| 600.5 MHz rms range, "all but two" | 0.006–0.018 K | 0.010–0.025 K | ▲ (%) |
| 817.8 MHz: any variant ≥ 0.43 K? | no (max 0.165, V3) | no (max 0.239, V3) | ▲ (0.07 K) |
| Haslam 408: rms range / swapped | 0.016–0.069 K / 0.350 K | 0.029–0.124 K / 0.467 K | ▲ |
| Table 4 score 600.5 / 817.8 | 31.4–32.6 / 7.37–7.39 | 29.9–30.7 / 7.23–7.28 | ▲ |
| mean model − TRIS, 600.5 / 817.8 | +2.09 / +3.17 K | +1.89 / +3.10 K | ▲ |

What changes in the wording at ~309: "every variant but two changes the TOD by less than the uncertainty at every sample"
is **no longer true** with 120 samples. V2, V4a and V4c each exceed σ at 3–5 samples, all inside the Cygnus A
window (RA 303–318°), and only V4b stays below σ everywhere. "Four samples near RA = 75°" becomes 12 samples (the same 4, plus 8
around Cygnus A). "About half the samples" (51/103) becomes 66/120 (55 %). "0.12 K rms (1.9σ)" becomes 0.16 K (2.4σ). At 817.8 MHz,
"no variant reaches 0.43 K" still holds. Outside the window the per-sample counts are unchanged. The extra
exceedances come from the beam shape on the bright compact Cygnus A region, which the mask was hiding.

### Step 6 `scale_offset_408.csv`, all-sample row (not re-run; read only)
a = 1.016924 ± 0.038262, b = −3.865317 ± 1.137661 K → **g = 1.017, z = −3.87 confirmed**. Fit: `Haslam = a P + b`, York, both errors.
Part I's baseline and Figure 9 (c) reproduce it to 4 decimals.

## Repo-wide search (cygnus / CYG / MASK_HALF / 103 / exclude_cygnus / ANC_EXCLUDE_CYG)
**(a) deliberate sensitivity test or display only. All remaining hits are of this kind:**
- `src/moonrunes/pipeline.py:900–926` (step 6 writes the all-sample row and a labelled Cygnus-excluded row)
- `configs/run_pipeline.yaml:286–291` (switch false; window used for that row and for shading)
- nb10 cells 1, 10, 18, 28 (Cygnus A line on plots) and cell 22 (switch, off)
- diagnostics Part E (asserts the switch is off)
- Parts A, B, E (vertical line only)
- Part C cells 47–59 (all samples vs ±15/±25° masks, side by side)
- Part D cells 6, 21, 25 (three sample sets)
- Part F cells 6, 12 (both step 6 rows; shading)
- Part G cells 4–16 (`calibrate(exclude_cyg=False)` default; excluded row as comparison)
- Parts H, I, K2, L (as edited: shading, sensitivity sets, the 103-sample reproduction checks)

**(b) missed baseline exclusions:** none found. Notebook markdown in Parts F and G still quotes 2026-10-27
results ("103 without Cygnus A"); there they are a comparison, not the baseline.

## To swap in after confirmation (nothing swapped yet)
| New file | Replaces |
|---|---|
| `paper_outputs/allsamples/part_H/zero_level_offsets/*` | `paper_outputs/zero_level_offsets/*` (stored six-point) |
| `paper_outputs/allsamples/part_I/robustness_check/*` | `paper_outputs/robustness_check/*` |
| `paper_outputs/allsamples/part_L/fisher_share/*` | `paper_outputs/fisher_share/*` |
| `paper_outputs/allsamples/k2_beam_variants/{figA,figB,table3,table4}*` | `test_outputs/beam_variants/` same names |
| `paper_outputs/allsamples/fig9/fig9_skymodel_tris_anchor_gz_ALLSAMPLES.pdf/.png` | paper `figures/fig9_skymodel_tris_anchor_gz.pdf/.png`: **already the same**. The paper's PNG is pixel-identical to the new one. It was written at 2026-12-08 15:13:41 by a run of the original `10_paper_plots` outside this session (the original notebook was saved 15:13:43 with execution counts 11–15 in cells 20–26; `fig8_*` was rewritten at the same time) and is committed in the paper repo. This session wrote nothing to the paper repo. |
| executed copies in `paper_outputs/allsamples/notebooks/` | stored outputs of the original notebooks (now stale) |

The executed copies and the `check_mask103/` folder print absolute paths in some outputs (e.g. "saved /Users/…"). Keep them local
(CLAUDE.md rule 7) or clear those outputs before sharing.
