<!-- v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER -->
## 1. GINAN-corrected GSM2016 at 408 MHz (step 6)

| version | prediction ring mean (K) | GINAN ring mean (K) | GINAN min (K) | GINAN max (K) | GINAN − pred median (K) | min (K) | RA of min | max (K) | RA of max |
|---|---|---|---|---|---|---|---|---|---|
| v4 | 31.69 | 31.33 | 10.11 | 73.50 | 0.50 | -7.35 | 152.75 | 12.44 | 317.75 |
| v1 | 31.69 | -316.95 | -342.80 | -272.56 | -346.73 | -360.27 | 152.75 | -333.71 | 317.75 |

### tab:408-residuals (step 6 `residuals_408.csv`; the power law, baseline model selection)

**v4**

| rank | sky model | median of residual [K] | median (%) | rms of residual [K] | rms (%) | chi2 / N |
|---|---|---|---|---|---|---|
| 1 | GSM2016 | -0.84 | -3.99 | 2.21 | 5.87 | 133.56 |
| 2 | Haslam, Carter correction | -1.84 | -5.41 | 2.00 | 7.87 | 139.91 |
| 3 | LFSM | -3.00 | -12.07 | 3.36 | 12.16 | 387.20 |
| 4 | Haslam (uncorrected) | -3.25 | -10.68 | 3.49 | 13.18 | 419.28 |
| 5 | GSM2008 | -3.26 | -10.70 | 3.50 | 13.21 | 420.87 |
| 6 | GSM2016, GINAN correction | 0.50 | 1.61 | 5.67 | 21.85 | 1082.33 |
| 7 | Haslam, Irfan correction | -9.43 | -29.56 | 9.56 | 36.06 | 3169.59 |

**v1**

| rank | sky model | median of residual [K] | median (%) | rms of residual [K] | rms (%) | chi2 / N |
|---|---|---|---|---|---|---|
| 1 | GSM2016 | -0.84 | -3.99 | 2.21 | 5.87 | 133.56 |
| 2 | Haslam, Carter correction | -1.84 | -5.41 | 2.00 | 7.87 | 139.91 |
| 3 | LFSM | -3.00 | -12.07 | 3.36 | 12.16 | 387.20 |
| 4 | Haslam (uncorrected) | -3.25 | -10.68 | 3.49 | 13.18 | 419.28 |
| 5 | GSM2008 | -3.26 | -10.70 | 3.50 | 13.21 | 420.87 |
| 6 | Haslam, Irfan correction | -9.43 | -29.56 | 9.56 | 36.06 | 3169.59 |
| 7 | GSM2016, GINAN correction | -346.73 | -1077.68 | 348.73 | 1322.25 | 4252318.91 |

### tab:scale-offset (step 6 `scale_offset_408.csv`, York fit model = a·prediction + b)

| version | samples | model | a | b (K) | Haslam correction s = 1/a | o = −b/a (K) |
|---|---|---|---|---|---|---|
| v4 | all | Haslam (uncorrected) | 1.017 ± 0.038 | -3.87 ± 1.14 | 0.983 | +3.80 |
| v4 | all | GSM2016, GINAN correction | 1.496 ± 0.041 | -16.12 ± 1.18 |  |  |
| v4 | excluding Cygnus A ± 25° | Haslam (uncorrected) | 1.055 ± 0.054 | -4.80 ± 1.47 | 0.948 | +4.55 |
| v4 | excluding Cygnus A ± 25° | GSM2016, GINAN correction | 1.618 ± 0.056 | -19.04 ± 1.49 |  |  |
| v1 | all | Haslam (uncorrected) | 1.017 ± 0.038 | -3.87 ± 1.14 | 0.983 | +3.80 |
| v1 | all | GSM2016, GINAN correction | 1.566 ± 0.240 | -366.48 ± 8.44 |  |  |
| v1 | excluding Cygnus A ± 25° | Haslam (uncorrected) | 1.055 ± 0.054 | -4.80 ± 1.47 | 0.948 | +4.55 |
| v1 | excluding Cygnus A ± 25° | GSM2016, GINAN correction | 1.945 ± 0.433 | -376.73 ± 12.88 |  |  |

### Part G: the best straight line through the GINAN correction on the 408 MHz map (`haslam_calibration.csv`)

| version | row | samples | s | o (K) | scatter (K) |
|---|---|---|---|---|---|
| v4 | published: GINAN | all (coverage ≥ 0.5) | 1.438 | -9.496 | 1.156 |
| v1 | published: GINAN | all (coverage ≥ 0.5) | 1.596 | -362.256 | 2.257 |

## 2. RHINO band, 60–80 MHz (step 7 `rhino_summary.csv`): median (model − this work) / this work

**TRIS beam**

| version | ν (MHz) | this work (K) | GINAN (%) | GINAN − this work (K) | GINAN rank by |%| | ranking by |%| (closest first) |
|---|---|---|---|---|---|---|
| v4 | 60 | 3703.8 | 17.8 | 452.3 | 5 | G08, Carter +2.4 < G08 -4.0 < G16 +7.4 < LFSM +16.7 < G16, GINAN +17.8 < G08, Irfan -28.9 |
| v4 | 65 | 3030.3 | 18.0 | 404.7 | 5 | G08, Carter +2.8 < G08 -3.6 < G16 +5.6 < LFSM +16.8 < G16, GINAN +18.0 < G08, Irfan -28.3 |
| v4 | 70 | 2522.6 | 16.3 | 313.5 | 4 | G08, Carter +3.2 < G08 -3.2 < G16 +4.0 < G16, GINAN +16.3 < LFSM +16.7 < G08, Irfan -27.8 |
| v4 | 75 | 2129.2 | 14.2 | 238.9 | 4 | G16 +2.7 < G08 -3.0 < G08, Carter +3.4 < G16, GINAN +14.2 < LFSM +17.9 < G08, Irfan -27.3 |
| v4 | 80 | 1816.8 | 12.6 | 186.9 | 4 | G16 +1.8 < G08 -2.8 < G08, Carter +3.6 < G16, GINAN +12.6 < LFSM +19.2 < G08, Irfan -27.0 |
| v1 | 60 | 3703.8 | 2.4 | 73.4 | 2 | G08, Carter +2.4 < G16, GINAN +2.4 < G08 -4.0 < G16 +7.4 < LFSM +16.7 < G08, Irfan -28.9 |
| v1 | 65 | 3030.3 | 5.1 | 135.7 | 3 | G08, Carter +2.8 < G08 -3.6 < G16, GINAN +5.1 < G16 +5.6 < LFSM +16.8 < G08, Irfan -28.3 |
| v1 | 70 | 2522.6 | 6.0 | 127.1 | 4 | G08, Carter +3.2 < G08 -3.2 < G16 +4.0 < G16, GINAN +6.0 < LFSM +16.7 < G08, Irfan -27.8 |
| v1 | 75 | 2129.2 | 6.3 | 112.4 | 4 | G16 +2.7 < G08 -3.0 < G08, Carter +3.4 < G16, GINAN +6.3 < LFSM +17.9 < G08, Irfan -27.3 |
| v1 | 80 | 1816.8 | 6.7 | 102.8 | 4 | G16 +1.8 < G08 -2.8 < G08, Carter +3.6 < G16, GINAN +6.7 < LFSM +19.2 < G08, Irfan -27.0 |

**RHINO beam**

| version | ν (MHz) | this work (K) | GINAN (%) | GINAN − this work (K) | GINAN rank by |%| | ranking by |%| (closest first) |
|---|---|---|---|---|---|---|
| v4 | 60 | 3945.3 | 14.4 | 465.9 | 4 | G08, Carter +0.8 < G16 +4.0 < G08 -5.5 < G16, GINAN +14.4 < LFSM +14.8 < G08, Irfan -26.6 |
| v4 | 65 | 3204.1 | 16.1 | 437.8 | 5 | G08, Carter +2.0 < G16 +3.1 < G08 -4.1 < LFSM +15.4 < G16, GINAN +16.1 < G08, Irfan -25.8 |
| v4 | 70 | 2659.0 | 15.8 | 359.5 | 5 | G16 +2.1 < G08, Carter +3.0 < G08 -3.2 < LFSM +15.7 < G16, GINAN +15.8 < G08, Irfan -24.9 |
| v4 | 75 | 2216.2 | 15.0 | 290.0 | 4 | G16 +1.4 < G08 -2.4 < G08, Carter +3.9 < G16, GINAN +15.0 < LFSM +17.0 < G08, Irfan -24.6 |
| v4 | 80 | 1937.6 | 14.3 | 252.3 | 4 | G16 +0.7 < G08 -1.6 < G08, Carter +4.5 < G16, GINAN +14.3 < LFSM +19.0 < G08, Irfan -21.9 |
| v1 | 60 | 3945.3 | 2.4 | 87.0 | 2 | G08, Carter +0.8 < G16, GINAN +2.4 < G16 +4.0 < G08 -5.5 < LFSM +14.8 < G08, Irfan -26.6 |
| v1 | 65 | 3204.1 | 5.8 | 168.8 | 4 | G08, Carter +2.0 < G16 +3.1 < G08 -4.1 < G16, GINAN +5.8 < LFSM +15.4 < G08, Irfan -25.8 |
| v1 | 70 | 2659.0 | 7.3 | 173.1 | 4 | G16 +2.1 < G08, Carter +3.0 < G08 -3.2 < G16, GINAN +7.3 < LFSM +15.7 < G08, Irfan -24.9 |
| v1 | 75 | 2216.2 | 8.1 | 163.5 | 4 | G16 +1.4 < G08 -2.4 < G08, Carter +3.9 < G16, GINAN +8.1 < LFSM +17.0 < G08, Irfan -24.6 |
| v1 | 80 | 1937.6 | 9.2 | 168.3 | 4 | G16 +0.7 < G08 -1.6 < G08, Carter +4.5 < G16, GINAN +9.2 < LFSM +19.0 < G08, Irfan -21.9 |

## 3. GSM2016 + GINAN against TRIS (tab:step1, Part E `plot6a_models_fitted_to_tris.csv`; TRIS = a·model + b)

| version | band | rms before (K) | a | b (K) | rms_cal (K) | χ²/ν |
|---|---|---|---|---|---|---|
| v4 | 600.5 MHz | 3.20 | 0.654 ± 0.008 | +2.85 ± 0.13 | 0.63 | 87.28 |
| v4 | 817.8 MHz | 3.36 | 0.582 ± 0.011 | +0.33 ± 0.10 | 0.32 | 0.58 |
| v1 | 600.5 MHz | 165.39 | 0.216 ± 0.009 | +45.06 ± 1.35 | 1.84 | 752.65 |
| v1 | 817.8 MHz | 98.46 | 0.100 ± 0.005 | +14.26 ± 0.47 | 0.96 | 5.00 |

### From step 2 directly: GINAN at the TRIS frequencies (main.tex:364 and :668)

| version | band | median GINAN − TRIS (K) | rms GINAN − TRIS (K) | median GINAN (K) | median GINAN − GSM2016 (K) | corr(GINAN − GSM2016, GSM2016) |
|---|---|---|---|---|---|---|
| v4 | 600 | 2.404 | 3.196 | 14.869 | 0.560 | 0.994 |
| v4 | 820 | 3.188 | 3.358 | 8.430 | 0.254 | 0.975 |
| v4 | 408 (model408) | nan | nan | 32.797 | 1.464 | 1.000 |
| v1 | 600 | -159.006 | 165.393 | -146.528 | -160.986 | 0.896 |
| v1 | 820 | -90.999 | 98.460 | -85.854 | -94.161 | 0.858 |
| v1 | 408 (model408) | nan | nan | -314.322 | -345.666 | 0.987 |

### T–T indices of the GINAN 408 MHz TOD against TRIS (Part E `plot5_model_implied_betas.csv`; main.tex:452)

| version | pair | β | slope a | b (K) |
|---|---|---|---|---|
| v4 | 408 model → TRIS 600 data | -3.402 ± 0.035 | 0.269 | 3.725 |
| v4 | 408 model → TRIS 820 data | -3.064 ± 0.028 | 0.119 | 1.287 |
| v1 | 408 model → TRIS 600 data | nan ± nan | nan | nan |
| v1 | 408 model → TRIS 820 data | nan ± nan | nan | nan |

