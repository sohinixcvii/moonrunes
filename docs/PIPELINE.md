# The moonrunes pipeline

*Part I describes the end-to-end pipeline that `run_pipeline.py` runs: what each step does and why, what it reads
and writes, how it is configured, and which paper figures and tables come from it. Part II is the detailed reference
for the methods: the TRIS maps (step 0), the beam matching, the conventions, and the tests behind them (Appendices
A–E). `README.md` is the overview, `QUICKSTART.md` (the handover) maps every paper item to its source, `CHANGELOG.md`
lists the decisions in force, and `paper_outputs/pipeline/PIPELINE_REPORT.md` summarises what the last run found.*

---

# Part I — The pipeline

## P1. What it does

The aim is to test the **Haslam 408 MHz** map against an independent prediction of the 408 MHz sky along the TRIS
ring (Dec +42.4°, 120 samples), and to predict the sky at other frequencies (the RHINO band, 60–80 MHz). The
prediction is a spectral model fitted, at every ring sample, to every allowed survey **and** to TRIS, the absolutely
calibrated radiometer; Haslam is never a fit point. Every survey is first seen through the **same beam** (the
measured TRIS beam), so that a ring sample's SED compares like with like.

1. Beam-match every allowed map to the TRIS beam.
2. Make the ring TODs (120 samples) of every allowed map and of TRIS, with their error bars.
3. Fit every spectral model at every ring sample to the allowed surveys, **TRIS excluded**, and compare the models
   (UltraNest evidence by default).
4. Pick the best model.
5. Fit the best model at every ring sample to every allowed data set, **TRIS included**: this is our spectral model.
6. Predict the Haslam ring TOD at 408 MHz through the TRIS beam, and compare it with Haslam and the 408 MHz sky models.
7. Predict the RHINO drift scans (60–80 MHz): through the TRIS beam, deconvolved, observed with the RHINO beam.

Step 0 makes the TRIS maps (stage 1); their sky band is used by every later step and their maps by Figure 3.

## P2. Flowchart

```mermaid
flowchart TD
    subgraph inputs["Inputs"]
        RINGS["TRIS archive rings + beam cuts<br/>(../limTOD/downloads/TRIS)"]
        RES["survey maps in res/<br/>minus sed.exclude_maps"]
        HAS["Haslam 408 MHz<br/>(target, never fitted)"]
        PYG["pygdsm sky models<br/>GSM2008, GSM2016, LFSM<br/>+ Carter / Irfan / GINAN"]
        MC["configs/model_comp_config.yaml<br/>models, priors, sampler, error bars"]
        RB["RHINO beam + horizon<br/>(../rhino-beams)"]
    end
    S0["Step 0 · tris_maps<br/>stage 1 Wiener maps, band mask<br/>→ outputs/stage1/"]
    S1["Step 1 · beam_match<br/>allowed maps → TRIS beam, nside 16<br/>→ step1_beam_matched_maps/"]
    S2["Step 2 · ring_tods<br/>120-sample TODs + σ of every data set;<br/>sky models at 408 MHz and TRIS freqs<br/>→ step2_ring_tods/"]
    S3["Step 3 · compare<br/>every model, every sample, TRIS excluded<br/>UltraNest ln Z → step3_model_comparison/"]
    S4["Step 4 · select<br/>best model (summed ln Z, Occam tie rule)<br/>→ step4_model_selection/"]
    S5["Step 5 · fit<br/>best model, TRIS included, UltraNest posterior<br/>= our spectral model → step5_fit/"]
    S6["Step 6 · predict_408<br/>prediction vs Haslam and 408 MHz models;<br/>residuals, York scale-offset → step6_predict_408/"]
    S7["Step 7 · rhino<br/>60–80 MHz: TRIS beam → Wiener deconvolution<br/>→ RHINO beam → step7_rhino/"]
    REP["report → PIPELINE_REPORT.md"]
    PP["notebooks/10_paper_plots.ipynb<br/>→ paper figures"]
    TR["notebooks/tests_analysis/<br/>checks and diagnostics"]
    RINGS --> S0
    S0 -- band mask --> S1
    RES --> S1
    HAS --> S1
    S1 -- same Inputs object --> S2
    RINGS --> S2
    PYG --> S2
    MC --> S2
    S2 --> S3
    MC --> S3
    S3 --> S4
    S4 --> S5
    S2 --> S5
    S5 --> S6
    S2 --> S6
    S5 --> S7
    S2 --> S7
    PYG --> S7
    RB --> S7
    S3 & S4 & S5 & S6 & S7 --> REP
    S0 & S2 & S5 & S7 --> PP
    S0 & S2 & S3 & S5 & S6 --> TR
```

## P3. Running it

```bash
conda activate limtod
python run_pipeline.py --step all            # steps 0-7, then PIPELINE_REPORT.md
python run_pipeline.py --step fit            # one step; it reads the products of the steps before it
python run_pipeline.py --from-step compare   # this step and every step after it
python run_pipeline.py --step report         # rewrite the report from the steps already run
python run_pipeline.py --step all --overwrite   # redo products that exist (including the step 5 fit cache)
```

* `--nside` and `--run-name` apply to step 0 only. `--stage 1` runs step 0; `--stage 2` beam-matches Haslam and
  ARCADE 2 on their own (§5; nothing downstream reads it).
* Each step writes `manifest.json` (settings and a summary) next to its products; `--step report` collects them.
* **Run time** (from the times in each `manifest.json` of a full run): step 0 about 12 s; step 2 about
  10–20 minutes (TOD-route inputs plus the pygdsm sky models; pygdsm downloads its
  data on first use); step 3 about 17 minutes of UltraNest (120 samples × 4 models, 11 points each); step 4 seconds;
  step 5 about 4 minutes (120 UltraNest fits, 13 points each); step 6 seconds; step 7 about 15 seconds with its
  sky-model cache reused (about 9 minutes when it is rebuilt).
* **Caches:** step 5 reuses a fit file when its prior key, TOD key and data points match (`--overwrite` redoes them);
  step 7 reuses `cache/rhino_sky_models.npz` when its key (frequencies, models, beams, TOD method, ring RA, nside, the Irfan settings)
  matches. Steps 1–4 and 6 always recompute. Step 0 rewrites its products when `run.overwrite` is true (it is) or
  with `--overwrite`, and otherwise stops if they exist.
* Other options: `--config` (another run config), `--no-report`, `--quiet`; `--archive-dir` (step 0 only) and
  `--output-dir` (`--stage 1` and `2` only).

## P4. Configuration

Two files, both in `configs/`, with **no setting in both**:

* **`configs/run_pipeline.yaml`**, the run config (`load_config()`, `run_pipeline.py --config`): the data (`res/`
  minus `sed.exclude_maps`, the Haslam target `pipeline.target_file`), the beam and ring (`tris:`, `beam:`,
  `beam_matching:`, `sed.tod_beam`), the corrections and every step's settings (`pipeline:`).
* **`configs/model_comp_config.yaml`**, the model-comparison config (`load_model_comp_config()`, named by
  `pipeline.model_comparison_config`): the models, priors, sampler, error bars (`configs/error_bars.csv`), the
  minimum points per sample, and what the comparison is decided on (`comparison.statistic`,
  `comparison.exclude_tris`). `scripts/model_comparison/run_comparison.py` reads the same two files.

| Setting | Value | Used by |
|---|---|---|
| `sed.exclude_maps` | ARCADE 2 ×2, Juno ×2 (the LWA1 38–74 MHz maps are in) | steps 1–2: which maps in `res/` are allowed |
| `pipeline.output_dir` | `paper_outputs/pipeline` | steps 1–7 and the report (step 0 writes to `run.outputs_dir`, `outputs/stage1`) |
| `pipeline.target_file` | `HASLAM_DESTRIPED_ONLY.fits` | steps 1–2, 6 |
| `pipeline.beam_match_kernel` | `tris_cuts` (measured E/H cuts, 19.155° × 23.366°) | step 1 |
| `sed.tod_beam` | `beam_matched` | step 2 (TODs: the `tris_cuts` kernel at the ring pointings) |
| `beam_matching.weight_floor` | 0.5 | step 1 (a map pixel is kept where at least this fraction of the beam weight was observed) and step 2's `beam_matched_tods.npz`. The SED points of `ring_tods.npz` and step 6's sky-model samples use `sed_prototype.MIN_COVERAGE` instead, a separate constant in the code, also 0.5 |
| `tris:`, `beam:` | stage 1's settings (§6) | step 0; step 7 reuses `tris.nside`, `tris.prior.*` (its deconvolution prior width) and `tris.beam_response_threshold` (its TRIS-coverage check) |
| `comparison.statistic` (model config) | `evidence` (UltraNest) | step 3 (`max_likelihood` = no Occam penalty) |
| `comparison.exclude_tris` (model config) | `true` | step 3 |
| `pipeline.select.tie_lnz` | 1.0 | step 4 |
| `pipeline.fit.seed`, `compare.seed` | 12345, 20260903 | steps 5, 3 (seed + ring sample index) |
| `pipeline.predict_408.exclude_cygnus` | `false` | the paper uses all ring samples; notebook 10's Figure 9 cell reads it |
| `pipeline.predict_408.cygnus_*` | 299.9°, ±25° | step 6 (the scale-offset fit is also made without Cygnus A, as a sensitivity check) |
| `pipeline.sky_models` | native beams, Carter, Irfan (8.9 K; `irfan_nu0_mhz` 45, `irfan_beta_map`, `irfan_cs_map`: Irfan & Puglisi's β_s and c_s maps), GINAN, LFSM extension, the GSM2016 Irfan refit (`gsm16_irfan_refit`: synchrotron free, \|b\| > 20°, nside 64) | steps 2, 7 |
| `pipeline.rhino` | 60–80 MHz, beam and horizon files, latitude, prior GSM2016, model list | step 7 |
| rest of `configs/model_comp_config.yaml` | power law, curved power law, moment expansion (orders 2, 3; β fixed at −2.7); priors; 400 live points, dlogz 0.5; `error_bars.csv`; `min_points: 4` | steps 2, 3, 5 |

## P5. The steps

Code: `src/moonrunes/pipeline.py` (`step_<name>`). Products: `paper_outputs/pipeline/<step folder>/`.

### Step 0 — `tris_maps` (stage 1)
* **Does:** a prior-regularised (Wiener) map of each TRIS ring at 600 and 820 MHz on nside 16, with a fitted zero
  level; details in §4 below.
* **Reads:** the TRIS archive (`paths.tris_archive_dir`), GSM2008 (prior), `tris:` and `beam:` in the config.
* **Writes:** `outputs/stage1/tris_maps_<run name>.npz`, `stage1_manifest.json`.
* **Read by:** steps 1 and 2, which build `sed_prototype.Inputs` from it (the band mask and the TRIS rings);
  `10_paper_plots` (cell 3 builds `Inputs`; cell 7 draws the maps, Figure 3); `tests_analysis` Part K2;
  `notebooks/diagnostics.ipynb`.

### Step 1 — `beam_match`
* **Does:** every allowed map (the usable fit maps in `res/` not in `sed.exclude_maps`, plus the Haslam target) is
  rotated to equatorial, smoothed to the TRIS beam with the map's own beam taken out (kernel
  `pipeline.beam_match_kernel`), masked where less than half the beam weight was observed, and regridded to nside 16
  (`sed_prototype.Inputs._to_grid` → `stage2_beam_matching.match_to_tris_beam`). The method is Appendix A.
* **Writes:** `step1_beam_matched_maps/beam_matched_maps.npz` (maps, names, files, frequencies, native beams, band
  mask), `beam_matched_maps_summary.csv` (pixels kept per map), `manifest.json` (the smoothing record per map).
* **Read by:** nothing downstream; the maps are a product in their own right (the ring TODs of step 2 use the same
  kernel evaluated at the ring pointings, which keeps the full resolution of the kernel instead of sampling nside 16
  pixels).

### Step 2 — `ring_tods`
* **Does:** for every allowed map and the Haslam target, the TOD along the TRIS ring: the `tris_cuts` kernel with
  the map's own beam taken out, evaluated at the 120 ring pointings (RA = LST 0–357° in 3° steps, Dec +42.433°),
  kept where the observed beam weight is ≥ 0.5; converted to Rayleigh–Jeans with the CMB removed. The TRIS data are
  the archive rings minus T_CMB,RJ, with σ = statistical ⊕ zero level. Survey σ from `error_bars.csv`; Haslam's σ is
  10% ⊕ 3 K. The same beam is applied to the comparison sky models: GSM2008, GSM2016, LFSM and Haslam with the
  Carter and Irfan corrections at 408 MHz, GINAN on GSM2016 (built at 350 MHz and carried to 408 MHz with GSM2016's
  spectrum), and the models carried to the TRIS frequencies (Carter with the base model's per-pixel spectrum; Irfan with
  Irfan & Puglisi's own β_s and c_s maps, ν₀ = 45 MHz, their eqs. 1, 2, 6 and 11, `pipeline.irfan_scaling`; LFSM with
  its own 300–408 MHz index). Step 7 carries GSM2008 + Irfan to 60–80 MHz the same way.
  **"GSM2016, Irfan refit"** (`gsm16_refit`, `pipeline.sky_models.gsm16_irfan_refit`): GSM2016 is distributed as
  six fixed component maps with weights tabulated at 29 anchor frequencies, without its input surveys, so it cannot
  be rebuilt from a corrected 408 MHz map. Instead, the synchrotron weight at the 408 MHz anchor is re-solved by least
  squares against the Irfan-corrected Haslam map (CMB-removed, −6.184 K) on |b| > 20° (nside 64); every other weight,
  anchor and map is kept, and the model at any frequency is pygdsm's PCHIP interpolation through the new anchor. The
  change is therefore confined to the 150–820 MHz anchors: it is exactly zero at and below 150 MHz (so in the RHINO
  band) and at 820 MHz, and follows the interpolation, not a physical spectrum, in between. Freeing HI, dust and
  free-free as well fits only slightly better at high latitude (2.7 against 3.3 K rms) and swings their weights by
  hundreds of per cent. A control fit
  to the uncorrected Haslam map (no offset) is made alongside: GSM2016 is not tied to Haslam at 408 MHz, so part of
  the refit's change is the refit itself; the correction's own effect is refit − control.
* **Writes:** `ring_tods.npz` / `.csv` (the SED table: keys, ν, T, σ per sample, Haslam T and σ, TOD key);
  `beam_matched_tods.npz` / `.csv` / `_meta.csv` (`survey::<file>`, `model408::<name>`, `modeltris::<name>::<TRIS
  band>`; also `modeltris::<GSM2008 | GSM2016>, Irfan spectrum only::<band>`, the base model's 408 MHz
  map carried with Irfan & Puglisi's spectrum and no offset); `sky_tods.npz` (the 408 MHz models with their coverage, in
  the order Haslam, Carter, Irfan, GSM2008, GSM2016, GINAN, LFSM, GSM2016 Irfan refit); `gsm16_irfan_refit.npz`
  (the refit's and the control's 408 MHz anchor columns and the settings key, read by step 7; the fit diagnostics
  are in the manifest); `irfan_split_tris.csv` (per base
  model and TRIS band: the Irfan correction along the ring split into total = Irfan-corrected − base, offset part =
  Irfan-corrected − spectrum only, spectrum part = spectrum only − base, `pipeline.irfan_split`: median, min, max and
  range in K, median in per cent of the base model, each part's share of the ring sum; checked that the parts add up
  and that the offset part is −(8.9 K − T_CMB,RJ(408)) × the beam-averaged `irfan_scaling`).
* **Read by:** steps 3, 5, 6, 7; `10_paper_plots` (Figures 4, 8, 9: `beam_matched_tods.npz`); `notebooks/tests_analysis/` Parts
  A–C, E–J and L (B, C, J and L take their SED points, Haslam and the TRIS rings from `ring_tods.npz` through
  `pipeline.load_ring_tods` and `pipeline.points`).

### Step 3 — `compare`
* **Does:** at every ring sample, the usable points (finite, T > 0, σ > 0) of the allowed **surveys only** (TRIS
  excluded) — currently 11: LWA1 35, the seven LWA1 38–74 maps, Maipu 45, LWA1 80 and Stockert 1420; CHIPASS and
  Rhodes/HartRAO never reach the ring — are fitted with every model of `configs/model_comp_config.yaml`. With `statistic: evidence`, UltraNest's ln Z
  per model (Gaussian likelihood with the published σ, priors as configured); with `max_likelihood`, the best fit in
  the prior box (24 starts). Samples with fewer than `min_points` (4) points are skipped.
* **Writes:** `evidence_per_unit_tod.csv` (ln Z ± error per sample and model) and `evidence_summary_tod.csv` (summed
  ln Z, wins), or the `maxlike_*` equivalents — the same format as `scripts/model_comparison/run_comparison.py`.
* **Read by:** step 4; the report; `notebooks/tests_analysis/` Parts C and D (Section 5's counts).

### Step 4 — `select`
* **Does:** sums ln Z over the ring samples per model; the highest wins, except that a model within `tie_lnz` of it
  with fewer parameters is preferred. (With `max_likelihood`, the summed BIC = χ² + k ln n is used.)
* **Writes:** `selection.json` (model, parameters, scores, Δ to the best, samples won).
* **Read by:** steps 5–7.

### Step 5 — `fit` (our spectral model)
* **Does:** the selected model fitted at every ring sample to every allowed data set **with TRIS** (currently 13
  points: TRIS 600.5 and 817.8 and step 3's 11 surveys) with UltraNest, keeping the posterior:
  the same likelihood, priors and sampler as step 3, seed `fit.seed` + sample.
* **Writes:** `fits/unit###__<model>.npz` (`maxpoint`, `samples`, `logz`, `names`, the points `keys`/`nu`/`t`/`s`,
  `prior_key`, `tod_key`), `ring_ra.npy`, `fit_summary.csv` (per sample: best-fit and posterior median ± std of
  every parameter, χ² at the best fit, ln Z).
* **Our spectral model:** at frequency ν and ring sample i, T_i(ν) = model(ν; θ_i,max) (UltraNest's maximum-likelihood
  point), with σ_i(ν) = the standard deviation of model(ν; θ) over the posterior samples
  (`moonrunes.pipeline.predict`). For the power law at 408 MHz this is exactly A and its posterior σ.
* **Read by:** steps 6–7; the report; `10_paper_plots` (Figures 8 and 9); `notebooks/tests_analysis/` Parts B, D–I,
  K2 and L (`pipeline.fit_data_sets` lists the data sets from the fit files; `pipeline.our_model` and `predict` give
  the model).

### Step 6 — `predict_408`
* **Does:** our model at 408 MHz along the ring (it already includes the TRIS beam, since every fitted point was a
  TRIS-beam TOD) against the Haslam TOD and the 408 MHz sky models of step 2: model − prediction (median, rms, χ²/N
  with σ = the prediction's σ), and the York fit model = a·P + b with errors on both axes (every model given Haslam's
  σ; `notebooks/tests_analysis/` Part F plots this table), over all samples and without Cygnus A ± 25°.
* **Writes:** `prediction_408.csv` (per sample: P, σ_P, Haslam, Haslam − P, every 408 MHz model),
  `residuals_408.csv` (`tab:408-residuals`), `scale_offset_408.csv` (`tab:scale-offset`).
* **Read by:** the paper tables (by hand); the report; `notebooks/tests_analysis/` Part B (the power law's rows of
  its χ² table are `residuals_408.csv`) and Part F (it plots `scale_offset_408.csv` and does not refit).

### Step 7 — `rhino`
* **Does:** our model at 60, 65, 70, 75, 80 MHz along the ring (through the TRIS beam), deconvolved from the TRIS
  beam with a Wiener filter (operator A = the TRIS cut beam at the ring pointings on nside 16; prior = a sky model,
  `deconvolution_prior`, with stage 1's prior width 10% ⊕ 0.3 K, floored at 1 mK), then observed with the RHINO `DryHornGround` beam
  at the Jodrell Bank zenith above its horizon, LST = ring RA. The sky models go through both beams the same way;
  GSM2008 + Irfan is carried from 408 MHz with Irfan & Puglisi's β_s and c_s (`irfan_scaling`), GSM2008 + Carter with
  GSM2008's own spectrum, GINAN is built at each frequency, and the GSM2016 Irfan refit is evaluated from step 2's
  anchor column (identical to GSM2016 at 60–80 MHz, by construction; kept as a check).
  Uncertainty through the RHINO beam: √diag(R Σ Rᵀ) with Σ the Wiener posterior covariance.
* **Writes:** `rhino_tods_tris_beam.csv`, `rhino_tods_rhino_beam.csv` (per LST: this work ± σ and every model, K;
  the models include the diagnostic "GSM2008, Irfan spectrum only", which the report's ranking leaves out),
  `rhino_summary.csv` (medians, model − this work), `rhino_checks.csv` (closure |A x − d|: maximum and median over the
  ring per frequency; RHINO beam on TRIS-covered sky, power below the horizon; checks of the uncertainty:
  median σ/T along the ring and through the RHINO beam, and σ/T through the RHINO beam if the ring errors or the prior
  errors were fully correlated instead of independent; the Irfan split per beam, as in step 2's
  `irfan_split_tris.csv`, with medians in K and in per cent of this work, the shares, and the two checks), `cache/rhino_sky_models.npz`.
* **Read by:** the report; `10_paper_plots` cells 25–26 (Figure 10 and `rhino_tods_tris_beam`).

### Report
`python run_pipeline.py --step report` (also run at the end of every pipeline run) writes
`paper_outputs/pipeline/PIPELINE_REPORT.md` from each step's `manifest.json`, with plain-text tables read from the
products (`pipeline.REPORT_TABLES`):

* **Step 3:** every model's Σ ln Z ± error, Δ ln Z against the best, parameters, and the samples where it has the
  highest ln Z (`evidence_summary_tod.csv`).
* **Step 4:** the selection criteria (statistic, highest score, models within `select.tie_lnz`, tie-break, chosen
  model) and each model's score against them (`selection.json`).
* **Step 6:** the top 3 sky models against our 408 MHz prediction, ranked by χ² with the prediction's σ, with χ²/N,
  median, mean and rms of model − prediction and the samples within 1σ (`residuals_408.csv`).
* **Step 7:** per beam (TRIS, RHINO), the top 3 sky models against our prediction, ranked by χ²/N with our σ over
  every sample and frequency, with the median model − prediction at each frequency and the overall rms
  (`rhino_tods_*.csv`).

`run_pipeline.py` prints the total run time when it finishes.

## P6. Data sets

| | TRIS 600 / 820 | LWA1 35, LWA1 38–74 (7 maps), Maipu 45, LWA1 80, Stockert 1420 | CHIPASS, Rhodes | ARCADE 2, Juno, WMAP | Haslam |
|---|---|---|---|---|---|
| step 1 maps | — (TRIS is the beam) | yes | yes (no ring coverage) | excluded / unusable | yes (target) |
| step 2 TODs | ring data | yes, 120 of 120 samples | 0 of 120 samples | — | yes (target) |
| step 3 comparison | **excluded** (`comparison.exclude_tris`) | yes | — | — | never |
| step 5 fit | yes | yes | — | — | never |

So the comparison uses 11 points per sample and the fit 13.

## P7. Products and who reads them

| Product | Step | Read by |
|---|---|---|
| `outputs/stage1/tris_maps_tris_haslam_v0.npz` | 0 | every `Inputs` (steps 1–2, `10_paper_plots` cell 3); `10_paper_plots` cell 7 (Figure 3); `tests_analysis` K2; diagnostics |
| `step1_beam_matched_maps/beam_matched_maps.npz` | 1 | nothing (a product in its own right) |
| `step2_ring_tods/beam_matched_tods.npz` | 2 | `10_paper_plots` cells 1, 3, 10, 22, 28; `tests_analysis` A, E, H, I |
| `step2_ring_tods/sky_tods.npz` | 2 | step 6; `tests_analysis` A, B, E–H |
| `step2_ring_tods/ring_tods.npz` | 2 | steps 3, 5, 6, 7; `tests_analysis` B, C, J, L |
| `step3_model_comparison/evidence_*.csv` | 3 | step 4; the report; `tests_analysis` C, D |
| `step4_model_selection/selection.json` | 4 | steps 5–7; the report |
| `step5_fit/fits/`, `ring_ra.npy` | 5 | steps 6–7; `10_paper_plots` cells 22, 28; `tests_analysis` B, D–I, K2, L |
| `step6_predict_408/*.csv` | 6 | paper tables `tab:408-residuals`, `tab:scale-offset` (by hand); the report; `tests_analysis` B (`residuals_408.csv`), F (`scale_offset_408.csv`) |
| `step7_rhino/rhino_tods_*.csv` | 7 | `10_paper_plots` cells 25–26; the report |

## P8. Conventions

Temperatures are Rayleigh–Jeans with the CMB removed (`sky_maps.rj_excess`, `cmb_rj_k`). The ring: 120 samples,
RA = LST 0–357° in 3° steps, Dec +42.433° (limTOD's `tris_zenith_geometry`). The beam: the measured TRIS cut beam,
19.155° (E) × 23.366° (H), E plane 7° east of the meridian, zero beyond 90°; a survey's own beam is taken out in
quadrature (`scaled_cuts` above ~1.2°); a sample is kept when ≥ 0.5 of the beam weight is observed. Survey errors:
the published scale, zero-level and noise terms in quadrature (`error_bars.csv`, the same numbers as
`sed_prototype.PUBLISHED_ERRORS`). Models: x = ln(ν / 408 MHz). Pivot 408 MHz, so the power law's A is the 408 MHz
temperature.

## P9. The notebooks and the pipeline

The `notebooks/tests_analysis/` Parts read the pipeline's products and do not rebuild them:

* **Part A:** step 2's TODs, against TODs observed at each map's native resolution.
* **Part B:** step 2's ring TODs and 408 MHz sky-model TODs, step 5's power-law fits and the power law's χ² rows of
  step 6; it fits only the curved power law, on step 2's points.
* **Part C:** step 3's evidence; its reruns (posteriors, prior sensitivity, convergence, maximum likelihood) use step
  2's points.
* **Part D:** step 3's evidence and step 5's fits, plus its own UltraNest runs at other error scales.
* **Parts E–I and K2:** step 2's TODs and step 5's fits (K2 also stage 1's maps).
* **Part F:** step 6's scale-offset table, plotted (no refit).
* **Part J:** step 2's points, with its own weighted-least-squares fits (Tests 1–5).
* **Part L:** step 2's ring TODs and step 5's fits (`pipeline.our_model`, `pipeline.york`).

Their own results go to `test_outputs/` unless the paper quotes them.
`scripts/model_comparison/run_comparison.py` is a standalone tool (the same two configs and data sets; it also runs
the map route); the pipeline uses its helper functions. `notebooks/10_paper_plots.ipynb` reads
`paper_outputs/pipeline/` and `outputs/stage1/`; its cell 3 also builds `sed_prototype.Inputs` itself, for the TRIS
rings and the ring RA.

## P10. Results

Each step's `manifest.json` records its settings and headline numbers; `paper_outputs/pipeline/PIPELINE_REPORT.md`
collects them (`--step report`). `QUICKSTART.md` §3–4 says which product each paper item comes from.

## P11. The TRIS-included variant, the curved sky model and GSM2016 refitted to it

`scripts/curved_sky_model/run_curved_sky_model.py` (code: `src/moonrunes/curved_sky_model.py`). Two stages:

```bash
python scripts/curved_sky_model/run_curved_sky_model.py --stage variant   # steps 3–5 with TRIS in the comparison
python scripts/curved_sky_model/run_curved_sky_model.py --stage model     # the sky model and the GSM2016 refit (~2.5 h)
python scripts/curved_sky_model/run_curved_sky_model.py --stage tables    # only the refit and its tables (seconds)
```

`model` spends almost all its time observing the six nside 1024 GSM2016 component maps through the TRIS beam; it
saves them (`gsm16_component_tods.npy`), and `tables` redoes the refit and the tables from that file.

**The variant (`paper_outputs/pipeline_tris_in/`).** Steps 3–5 run again with `comparison.exclude_tris: false`, i.e.
the model comparison on all 13 points (TRIS 600.5 and 817.8 MHz and the 11 surveys) instead of 11. The run config
and model-comparison config there are generated from the main ones (only `pipeline.output_dir`,
`pipeline.model_comparison_config` and `exclude_tris` differ) and are git-ignored; steps 1 and 2 are relative links
to the main run's (they do not depend on the comparison). With TRIS included the curved power law (eq. `cpl` of the
paper) is selected. The paper's main results keep the main run (TRIS excluded, power law).

**1. The curved sky model (`paper_outputs/curved_sky_model/`).** At each ring sample i,

    T_i(ν) = A_i exp(β_i x + C_i x²),   x = ln(ν / 408 MHz),

the variant's step 5 fit. `ring_model.csv` gives T_i(ν) at UltraNest's maximum-likelihood point and σ_i(ν) = the
standard deviation of T_i(ν) over the posterior samples (`pipeline.predict`, as step 7) on 25 log-spaced frequencies
from 35 to 1420 MHz, the span of the fitted data; `ring_params.csv` the posterior medians and standard deviations
of A, β, C. `wiener_maps.npz` deconvolves the ring at each frequency into an nside 16 equatorial map with step 7's
Wiener filter (`pipeline.wiener_deconvolve`):

    x̂ = μ + P Aᵀ (A P Aᵀ + N)⁻¹ (d − A μ),   Σ = P − P Aᵀ (A P Aᵀ + N)⁻¹ A P,

A = the TRIS beam at the ring pointings (`pipeline.tris_ring_operator`), N = diag σ_i², μ = GSM2016 at ν,
P = diag[max(√((0.1 μ)² + (0.3 K)²), 1 mK)]². It stores x̂, √diag Σ and `support` (the pixels where some ring sample's
beam exceeds `tris.beam_response_threshold` of its peak). Outside `support` the map is the prior.

**2. GSM2016 refitted along the ring.** GSM2016 is T(p, ν) = c(ν) s(ν) Σ_k w_k(ν) M_k(p), with six component maps M_k
and (s, w_k) tabulated at anchor frequencies and PCHIP-interpolated in ln ν (pygdsm). Through the TRIS beam the model
is linear in the weights: TOD_i(ν) = c s Σ_k w_k t_k,i, with t_k the ring TOD of M_k (`component_tods`, each map
observed once with `pipeline.observe_tris`, GSM2016's native 0.8°). At each anchor ν_a ∈ {45, 85, 150, 408, 820} MHz
the synchrotron weight is re-solved by weighted least squares against our ring TOD at ν_a:

    ŵ_s(ν_a) = Σ_i t_s,i r_i / σ̃_i²  /  Σ_i t_s,i² / σ̃_i²,   r_i = T_i(ν_a)/(c s) − Σ_{k≠s} w_k(ν_a) t_k,i,   σ̃_i = σ_i(ν_a)/(c s).

Every other weight and every component map is kept, and the refitted model at any frequency is pygdsm's
interpolation through the new anchor columns (`AnchorRefitGSM16`; along the ring, `model_ring_tod`, exact by
linearity, checked against step 7's GSM2016 TOD at 60 MHz in the manifest). Because PCHIP's slope at a node uses the
neighbouring intervals, refitting the 45–820 MHz anchors changes the model between the 10 and 1420 MHz anchors.
Products: `gsm16_component_tods.npy`, `gsm16_anchor_refit.csv` / `.npz` (the weight before and after at each anchor,
and the new spectra table), `gsm16_refit_vs_ours.csv` (GSM2016 and the refit minus our model along the ring at
45–1420 MHz), `models_vs_tris.csv` (our model, GSM2016 and the refit minus the TRIS ring TODs), `manifest.json`.
Every residual is a plain difference in K.

**Current numbers** (paper §`sec:skymodel:curved`, Table `tab:gsm16-refit`).

- Selection with TRIS in: curved power law; summed ln Z ahead of the power law by 34.0 (ME2 124.0, ME3 249.1);
  72 / 48 samples; median per-sample ΔlnZ +0.18 (16–84 %: −0.58 to +0.90), 18 samples > +1, 13 < −1.
- Model: median A(408) 35.49 K (20.1–71.7); posterior-median β −2.72, C −0.127 (C < 0 at every sample); median
  χ² 1.94 for 10 dof. Model − TRIS: −0.001 K (rms 0.002) at 600.5 MHz, +0.057 K (rms 0.083) at 817.8 MHz.
- Wiener maps: prior-dominated (posterior σ 10–15 % of the map in `support`); median |A x̂ − d| within the model's
  median σ only at 47.7–64.9 and 482–563 MHz, 1.1–6.6 × it elsewhere (1.22 K against 0.19 K at 1420 MHz).
- Synchrotron weight at 45, 85, 150, 408, 820 MHz: 3.955 → 3.791, 3.575 → 4.202, 3.555 → 4.575, 3.215 → 3.668,
  2.200 → 0.890. Median GSM2016 − ours before → after: +520 → +243, −241 → +23, −113 → −8.4, −4.12 → +0.01,
  +3.11 → −0.01 K; rms 947 → 948, 344 → 139, 127 → 30.4, 5.26 → 1.82, 3.06 → 1.00 K.
- 60 / 70 / 80 MHz, median refit − ours +78 / +46 / +29 K (GSM2016 −84 / −231 / −252 K).
- 600.5 MHz, refit − TRIS median −1.55 K, rms 2.25 K (GSM2016 +2.04 K, rms 2.00 K): no anchor between 408 and
  820 MHz, and the weight falls 3.67 → 0.89 across that interval. At 1420 MHz the refit equals GSM2016 (+2.79 K).
- At 820 MHz GSM2016's excess is nearly uniform along the ring (+2.28 to +3.50 K), offset-like; removing it with the
  synchrotron weight (×0.40) leaves −2.75 to +1.41 K of structure. That anchor's refit is not physical.

**Limits.** The model is constrained only along one declination, through a ~20° beam, and its σ are underestimated
(the ring samples are correlated and the survey errors are treated as independent; Section P8). The refit scales one
component by one number per anchor from 120 correlated samples; it corrects GSM2016's synchrotron amplitude along the
TRIS ring and assumes the same factor everywhere on the sky.

---

# Part II — Reference

The methods in detail. "Stage 1" (§4) is step 0. "Stage 2" (§5) is the beam matching of a map to the TRIS beam,
frame and grid, as `run_pipeline.py --stage 2` runs it for Haslam and ARCADE 2 on their own; step 1 applies the same
method to every allowed map, and the TOD route (step 2) evaluates it at the ring pointings. Section numbers start at 2.

## 2. Inputs

All local, except that `pygdsm` downloads its sky-model data on first use (GSM2008 for stage 1's prior; GSM2008,
GSM2016, LFSM and the GINAN correction in steps 2 and 7). The RHINO beam and horizon (step 7) are outside the repo
(`../rhino-beams`). `DATA_SOURCES.md` has the archive page for every file.

### Used by stages 1 and 2

| input | file(s) | format as found | frame | units | unobserved sky | used by |
|---|---|---|---|---|---|---|
| TRIS 600 / 820 MHz rings | `TRIS_absolute_600.txt`, `_820.txt` (`paths.tris_archive_dir`; copies in `res/`) | text: RA, T, statistical σ; 120 samples, every 3° in RA | equatorial (RA) | K, Rayleigh-Jeans, **CMB included** | — | stage 1 |
| TRIS beam | `TRIS_Beam_Profile.txt` | E- and H-plane cuts, dB vs angle to 176° | — | — | — | stage 1, stage 2 (target) |
| Haslam 408 MHz | `res/HASLAM.fits` (`paths.haslam_map_fits`) | HEALPix RING, nside 512 | Galactic (`COORDSYS`) | K, RJ, CMB included | none (full sky) | stage 2 |
| ARCADE 2 3.15 / 3.41 GHz | `res/ARCADE2_315.fits`, `_341.fits` | HEALPix **NESTED**, nside 16, with an `N_OBS` column | Galactic (stated as `SKYCOORD`, which healpy does not read) | **K thermodynamic**, CMB included, dipole removed | **exact 0.0** (~93% of the sky) | stage 2 |

Details that matter downstream:

* **TRIS 2.5 GHz** is a 6-point set, not a ring. Stage 1 refuses it.
* **Each TRIS ring has one row with σ = 0.000 K**, so a noise floor is mandatory
  (`tris.uncertainty_floor_k`; see §6 for its current value).
* **The TRIS zero level** is published as 0.066 K at 600 MHz, and as **+0.430 / −0.300 K**
  (asymmetric) at 820 MHz.
* **Beam widths.** TRIS is 19.155° (E) × 23.366° (H), measured from the cuts; the ring
  header's "18°" is 6% off. Haslam is 56′ (`BEAMSIZE`). ARCADE 2 is 11.6° (`BEAMSZ`,
  LAMBDA, Singal et al. 2011).

### The survey maps in `res/` (steps 1–7)

`moonrunes.sky_maps.discover` reads every map in `res/`. The pipeline uses the usable fit maps that `sed.exclude_maps`
leaves in, plus the Haslam target (`pipeline.target_file`). Values as `discover` reports them:

| map | ν (MHz) | frame | native FWHM | unit | CMB | in the pipeline |
|---|---|---|---|---|---|---|
| `LWA_35MHz.fits`, `LWA1_38/40/45/50/60/70/74.fits`, `LWA_80MHz.fits` (LWA1) | 35–80 | equatorial | 4.65° (35) to 2.04° (80) | K | included | fitted |
| `MAIPU_45mhZ.fits` | 45 | Galactic | 4.6° | K | included | fitted |
| `STOCKERT_VILLA_1400MHZ.fits` | 1420 | Galactic | 0.59° | mK | included | fitted |
| `CHIPASS_1400MHz.fits` | 1400 | Galactic | 0.24° | mK | included | allowed; no ring coverage |
| `RHODES_HARTRAO_2326MHz.fits` | 2326 | equatorial | 0.33° | K | removed | allowed; no ring coverage |
| `HASLAM_DESTRIPED_ONLY.fits` | 408 | Galactic | 0.933° | K | included | the target, never fitted |
| `HASLAM.fits` | 408 | Galactic | 0.933° | K | included | stage 2 only |
| `ARCADE2_315.fits`, `ARCADE2_341.fits` | 3150, 3410 | Galactic | 11.6° | K (thermodynamic) | included | excluded (`sed.exclude_maps`) |
| `Juno_600MHz.fits`, `Juno_1248MHz.fits` | 600, 1248 | — | — | — | — | unusable; excluded |
| `WMAP_K.fits`, `WMAP_Ka.fits` | — | Galactic | — | mK | included | unusable (no frequency) |

Their error bars are `configs/error_bars.csv`. Their varied formats (checked in `notebooks/diagnostics.ipynb` Part A, sections 05–06):

* CHIPASS is an HPX-projection image, converted 1:1 back to nside 1024;
* Rhodes/HartRAO is a table with no layout keywords: nside and pixel ordering are inferred
  from the data;
* LWA1 is equatorial but states no frame;
* Stockert is in mK; Rhodes has the CMB removed; CHIPASS includes it.

---

## 3. Conventions

| | convention | why |
|---|---|---|
| **Common frame** | **Equatorial** (healpy `C`, J2000) | the frame of the TRIS maps. Everything else is rotated into it; TRIS is never rotated |
| **Common grid** | **nside 16**, RING (3.66° pixels; `tris.nside` = `beam.nside_new`) | the grid stage 1 makes the TRIS maps on, so every other product is put on the TRIS grid |
| **Common beam** | **The measured TRIS beam** (`tris_cuts`, 19.155° × 23.366°, Appendix A.9) in the pipeline: `pipeline.beam_match_kernel` (step 1) and `sed.tod_beam: beam_matched` (step 2; step 7's operator). `beam_matching.kernel`, which stage 2 and the map route read, is still the **23.366° circular Gaussian** (`circular_gaussian`, the larger axis) | every other map is smoothed to the TRIS beam, never the reverse. Before 2026-10-13 only the circular kernel existed, because `hp.smoothing` cannot apply an elliptical one |
| **Unobserved pixels in products** | `hp.UNSEEN` in stage 2; NaN plus an explicit `band_mask` in stage 1 | — |
| **Temperatures** | stage 1 and stage 2 products keep their survey's own convention, recorded in the manifest; from step 2's ring TODs on, everything is Rayleigh–Jeans with the CMB removed (P8) | the CMB and RJ/thermodynamic conversions belong to the SED step |
| **Pixel ordering on read** | `hp.read_map` reorders NESTED → RING; every consumer reads through it | — |

The frames were confirmed against the sky, not only from headers (`notebooks/diagnostics.ipynb` Part B). After
rotation, Sgr A*, Cas A and Tau A sit within 0.08–0.15° of their literature positions, and
the unrotated control misses them by ~4.7°. The TRIS rings peak at RA 305.8°, 5° from the
predicted Cygnus plane crossing.

The coordinate epoch of the TRIS archive is not stated (RA = LST, epoch of date).
Precession of ~0.014°/yr is negligible against 3° samples.

---

## 4. Stage 1 — TRIS maps

`python run_pipeline.py --step tris_maps` (or `--stage 1`) → `stage1_tris_maps.run_stage1()`

### 4.1 Model

Each ring is a linear-Gaussian problem:

$$d = A\,x + n, \qquad A = [\,B \mid \mathbf{1}\,], \qquad n \sim \mathcal{N}(0, N),\; N = \mathrm{diag}(\sigma_i^2)$$

* **$d$:** the 120 archive temperatures, used exactly as published.
* **$x$:** the sky temperature in each selected pixel, plus one zero-level offset $z$.
* **$B_{tp}$:** the fraction of the beam on pixel $p$ at sample $t$. limTOD builds it as
  follows:
  * **geometry** (`tris_zenith_geometry`): boresight at RA = LST (the sample's RA),
    Dec = 42.43°, with the E plane rolled 7° east;
  * **beam:** drawn from the archive cuts (`tris_cut_beam_map`) **at the map's nside**,
    up-sampled to `tris.nside_hires`, rotated to each pointing, cut below the horizon
    (`beam.apply_horizon_mask`), and normalised to unit sum.
* **$\sigma_i$:** the published statistical error, floored at `tris.uncertainty_floor_k`
  (`null` means the ring's smallest positive σ, about 4 mK).

### 4.2 Pixel selection

The beam is first projected onto the whole sky. A pixel is kept if its beam response
exceeds `tris.beam_response_threshold` (0.01) of the peak **in at least one sample**. At
nside 16 that gives **1272 pixels** (41.4% of the sky, 99.6% of the beam power), shared by
both frequencies. Convergence over the threshold (0.003 / 0.01 / 0.03) moves the maps by
at most 0.40 σ. The fitted zero level moves by ~0.1 K.

### 4.3 Prior

There are 1273 unknowns against 120 samples, so a prior is required. **GSM2008** (`pygdsm`)
at the ring's effective frequency (600.5 / 817.8 MHz) is degraded to `tris.nside`, rotated
Galactic → equatorial, and has the RJ CMB monopole added. Its per-pixel width is
$\sigma_\mathrm{prior} = \sqrt{(0.10\,\mu)^2 + 0.3^2}$ K, floored at 1 mK
(`tris.prior.*`). The zero level has prior $0 \pm 0.5$ K (`tris.zero_level_sigma_k`).

GSM2008 is also stored as the reference "truth" (`truth_k`). That is circular, and the
manifest records it (`prior_equals_truth: true`): agreement with `truth_k` is not
evidence of anything.

### 4.4 Solve and verification

The posterior is exactly Gaussian, so one dense direct solve gives it
(`limTOD.wiener_filter_map`):

$$\Sigma = (A^\mathsf{T}N^{-1}A + P^{-1})^{-1}, \qquad \hat{x} = \Sigma(A^\mathsf{T}N^{-1}d + P^{-1}\mu)$$

with $\sigma_\mathrm{post} = \sqrt{\mathrm{diag}\,\Sigma}$. Nothing is sampled.

**Convergence cross-check: off** (`tris.solver.cross_check: false`).
When on, each solve is compared with an exact reference solve (the matrix inversion
lemma, which needs only a 120×120 inverse), and stage 1 refuses to write a product that
differs by more than `tris.solver.cross_check_max_sigma` (1e-4 posterior σ). That
robustness is not needed yet, so the reference is not computed and the manifest records
`null`. The last products made with it on agreed to ~1e-10 σ.

The residual is $r = d - A\hat{x}$ (zero level included), and $\chi^2 = r^\mathsf{T}N^{-1}r$.
`notebooks/diagnostics.ipynb` Part C derives the residual's expected scatter,
$\mathrm{Cov}(r) = N - A\Sigma A^\mathsf{T}$.

### 4.5 Output

`outputs/stage1/tris_maps_<run>.npz` + `stage1_manifest.json`; `load_stage1()` reads them.

| array | contents |
|---|---|
| `sky_k`, `sky_sigma_k` | posterior mean and σ per selected pixel, per frequency |
| `sky_full_k`, `sky_sigma_full_k` | the same on the full nside 16 sky, NaN outside the selection |
| `pixel_indices`, `band_mask` | the selected pixels (RING) |
| `prior_mean_k`, `prior_sigma_k`, `truth_k` | the GSM2008 prior (and the circular "truth") |
| `zero_level_k`, `zero_level_sigma_k` | the fitted offset and its σ |
| `data_k`, `residual_k`, `ra_deg`, `beam_coverage` | the ring, its residual, and per-sample coverage |
| `freq_mhz`, `effective_freq_mhz`, `nside` | bookkeeping |

The manifest records the full `tris`, `beam` and `run` config blocks, the per-frequency
diagnostics, the beam-grid comparison and the environment.

### 4.6 Current numbers

Product written 2026-11-16 (step 0 of the full run): nside 16, `nside_hires` 16, automatic noise floor.

| | 600 MHz | 820 MHz |
|---|---|---|
| reduced χ² | 16.1 | 5.9 |
| fitted zero level | +1.737 ± 0.043 K | +0.516 ± 0.027 K |
| pixels the data narrowed by >5% | 23 / 1272 | 7 / 1272 |

### 4.7 What these maps are, and are not

* **Prior-dominated.** 120 samples through a 19–23° beam carry roughly 15 independent
  numbers, so most pixels stay close to GSM2008.
* **The zero level is GSM2008's deficit, not an instrument offset.** It matches the
  template's measured deficit (1.92 K and 0.56 K cold, `notebooks/diagnostics.ipynb` Part A), and the sky
  monopole and $z$ are degenerate (≈ 1). Whether to add $\hat{z}$ back into the sky
  temperatures is open; the TOD route does not use the maps.
* **`nside_hires` = 16 has a measured cost.** With 64, the same run gives χ² 3.09 / 3.22
  and 388 / 201 narrowed pixels. Separately, the beam is always drawn at the map nside,
  never finer.
* **The maps are pixel-scale reconstructions.** Neighbouring pixels trade off by several
  σ, and a few pixels have unphysical (negative CMB-subtracted) values. This matters for
  any per-pixel comparison with the maps.
* **A residual bump at RA ≈ 260–340°** (the Cygnus crossing) is unexplained. Candidates are
  the beam's pixelisation, the prior width, or pixelisation of the sky.

---

## 5. Stage 2 — matching to TRIS

`python run_pipeline.py --stage 2` → `stage2_beam_matching.run_stage2()`

*Why beams must match, what the kernel is, how the smoothing is computed and why the 0.5
floor: Appendix A. The elliptical kernel: Appendix A.9. Pipeline step 1 applies the method below to every allowed
map with the `tris_cuts` kernel (`pipeline.beam_match_kernel`); `--stage 2` itself uses `beam_matching.kernel`
(`circular_gaussian`), and nothing downstream reads its product.*

### 5.1 Steps, per map (Haslam, ARCADE 2 3.15, ARCADE 2 3.41)

1. **Read and check the frame.** `frames.declared_frame()` reads `COORDSYS` or `SKYCOORD`
   from every HDU. Anything other than Galactic or equatorial stops the run.
2. **Rotate into equatorial.**
   * Haslam is full sky and band-limited at nside 512, so it is rotated in **harmonic
     space** (`rotate_map_alms`). Its G→C→G round trip is 0.08 K rms, against 0.53 K for
     pixel rotation.
   * ARCADE 2 is 93% masked, so it is rotated in **pixel space, mask-aware**
     (`frames.rotate_masked`). Data and mask are interpolated separately and divided, so
     the zero fill cannot leak into edge pixels (a plain rotation contaminates ~157 per
     band).
Steps 3–5 are one function, `match_to_tris_beam()`, which the map route (`moonrunes.sed_prototype`, hence pipeline
step 1) also calls. It applies the kernel it is given (`beam_matching.kernel` for stage 2, `pipeline.beam_match_kernel`
for step 1).

3. **Smooth to the TRIS beam.**
   * **`tris_cuts` and `elliptical_gaussian`** (`tris_cuts` is pipeline step 1's kernel): `elliptical_beam.smooth_elliptical`,
     a direct sum on the sphere with the beam oriented as TRIS saw the sky (Appendix A.9).
     The kernel is chosen per map by `elliptical_beam.kernel_for`:
     * Haslam (0.93°) gets the measured beam itself; it widens the E core by 0.12%.
     * ARCADE 2 (11.6°) gets the measured beam compressed to
       √(19.155² − 11.6²) = 15.24° × √(23.366² − 11.6²) = 20.28°.
     * Partial maps are smoothed **mask-aware**, by the same normalised convolution as below.
   * **`circular_gaussian`** (stage 2's `beam_matching.kernel`): `smooth_to_target`, kernel
     $\sqrt{23.366^2 - \mathrm{native}^2}$: 23.35° for Haslam and 20.28° for ARCADE 2.
     ARCADE 2 is smoothed **mask-aware**: the zero-filled map and the binary mask are both
     smoothed, the first is divided by the second, and a pixel with smoothed weight below
     `beam_matching.weight_floor` (0.5) becomes unobserved.
4. **Final mask.** Keep a pixel only if it was **observed before smoothing and** passed the
   floor. This removes pixels that clear the floor without ever having been observed.
   With the elliptical kernels both are tested on the output grid: every sub-pixel of an
   output pixel must have been observed, and the weight must reach the floor at every
   evaluation point inside it.
5. **Regrid onto `beam.nside_new` (16)** with `regrid_to_nside`, rule
   `beam_matching.coarse_pixel_rule = all_children`: a coarse pixel gets the mean of its
   sub-pixels only if **all** were observed, and a finer target grid raises. Haslam is
   averaged 512 → 16. ARCADE 2 is native nside 16, so it passes through. The elliptical
   kernels evaluate straight onto nside 16 (4 points per pixel, averaged), so for them this
   step only applies the rule to the observed mask.

**TRIS is not touched.** `beam.nside_new` must equal `tris.nside`, or stage 2 raises.

### 5.2 Output

`outputs/stage2/beam_matched_<run>.npz`: `names`, `maps` and `observed` (one row per map,
nside 16 RING, equatorial, `hp.UNSEEN` where unobserved), `nside`, `frame`,
`target_fwhm_deg`, `kernel` (the `beam_matching.kernel` used).

`stage2_manifest.json` holds, per map: input path, declared frame and keyword, rotation
method, native nside, native FWHM and its source, kernel, units, and the pixel counts at
every step. Under `smoothing` it records exactly what `match_to_tris_beam` did: the kernel,
and for the elliptical ones the kernel's own E/H widths, the cut compression factors, the
expected effective beam, the orientation, working grid and a one-line note of why that
kernel was chosen.

`load_stage2()` returns an object with `.map(name)` and `.observed(name)`. The same
overwrite guard as stage 1 applies (`run.overwrite` or `--overwrite`).

### 5.3 Current numbers

With the configured kernel, `beam_matching.kernel: circular_gaussian`:

| map | native → kernel | observed → after smoothing | extrapolated removed | on the nside 16 grid |
|---|---|---|---|---|
| Haslam 408 MHz | 0.933° → 23.35° | 3,145,728 → 3,145,728 | 0 | 3072 (full sky) |
| ARCADE 2 3.15 GHz | 11.6° → 20.28° | 220 → 170 | 4 | 170 |
| ARCADE 2 3.41 GHz | 11.6° → 20.28° | 234 → 192 | 5 | 192 |

Checks: Haslam's mean is preserved (34.405 K) and its peak sits on the Galactic centre.
ARCADE 2 correlates with Haslam at 0.98 on the common grid.

### 5.4 Known limitations

* In stage 2 the elliptical TRIS beam is represented by its larger axis
  (`beam_matching.kernel: circular_gaussian`). The pipeline (steps 1, 2 and 7) applies the measured, elliptical beam
  (`tris_cuts`, Appendix A.9).
  What remains approximate is the treatment of surveys whose own beam is too broad to
  neglect (LWA1, Maipu, ARCADE 2): there is no exact "subtract the native beam" for a
  non-Gaussian beam, so the measured beam is compressed to the quadrature widths.
  `notebooks/tests_analysis/` Part K2, section "The elliptical beam for the map route", plot 4, measures how close that gets.
* ARCADE 2's observed ring is narrower than the 20° kernel at its two junctions: the
  northern arc, and the southern tip where it crosses the Galactic plane. The 0.5 floor
  removes them, so the ring breaks into two arcs.
* Pixel rotation's interpolation costs ARCADE 2 a little resolution (~8 mK round-trip rms
  against an 85 mK signal), small next to the 23° smoothing.

---

## 6. Decisions recorded in the config

Stage 1, stage 2 and beam-matching keys; the pipeline's own settings are in P4.

| key | value | meaning |
|---|---|---|
| `tris.nside` / `beam.nside_new` | 16 / 16 | the TRIS map grid, and the common grid |
| `tris.nside_hires` | 16 | the grid the beam is rotated on (cost: §4.7) |
| `tris.beam_response_threshold` | 0.01 | pixel selection |
| `tris.prior.*` | GSM2008, 10% ⊕ 0.3 K, 1 mK floor | the stage 1 prior |
| `tris.zero_level_sigma_k` | 0.5 K | zero-level prior, wide enough for both rings |
| `tris.uncertainty_floor_k` | null | noise floor; `null` = the ring's smallest positive σ (~4 mK) |
| `tris.solver.cross_check` | false | exact-reference convergence cross-check; **off** |
| `tris.solver.cross_check_max_sigma` | 1e-4 | its tolerance, used only when it is on |
| `beam.apply_horizon_mask` | true | beam power below the horizon is cut |
| `beam_matching.kernel` | circular_gaussian | the kernel stage 2 and the map route use: `tris_cuts`, `elliptical_gaussian` or `circular_gaussian` (A.9). The pipeline uses `pipeline.beam_match_kernel` (`tris_cuts`) and `sed.tod_beam` instead |
| `beam_matching.target_fwhm_deg` | 23.366 | the circular kernel's FWHM (larger TRIS axis); used only by `circular_gaussian` |
| `beam_matching.elliptical.fwhm_e_deg` / `fwhm_h_deg` | 19.155 / 23.366 | the TRIS widths; must match the archive cuts to 0.001° |
| `beam_matching.elliptical.e_plane_east_of_meridian_deg` | 7.0 | E plane's position angle on the sky |
| `beam_matching.elliptical.horizon_deg` | 90 | kernel is zero beyond this (ground) |
| `beam_matching.elliptical.blend` | db | how E and H cuts are blended between the planes (limTOD's) |
| `beam_matching.elliptical.nside_work` | 64 | grid the direct sum runs over (0.92°) |
| `beam_matching.elliptical.eval_subdivision` | 2 | 2×2 evaluation points per output pixel, averaged |
| `beam_matching.elliptical.max_broadening_fraction` | 0.002 | a native beam is neglected if it widens the E core by ≤ 0.2% |
| `beam_matching.elliptical.broad_native_kernel` | scaled_cuts | kernel for broader native beams: `scaled_cuts` or `elliptical_gaussian` |
| `beam_matching.elliptical.chunk` | 128 | evaluation points per matrix product (memory) |
| `beam_matching.haslam_native_fwhm_deg` | 0.93333 | 56′ |
| `beam_matching.arcade2_native_fwhm_deg` | 11.6 | from the headers |
| `beam_matching.weight_floor` | 0.5 | masked-smoothing edge cut (stage 2, step 1, step 2's `beam_matched_tods.npz`) |
| `beam_matching.coarse_pixel_rule` | all_children | regrid rule |

A `null` in the config is an open decision. `config.require()` raises on it rather than
defaulting.

---

---

## Appendix A — Beam matching from first principles

### A.1 What a map is

A radio telescope pointed at direction $p$ does not measure the sky at $p$. It reports a
weighted average of the sky around $p$, with weights given by its beam $B$ (normalised so
$\sum B = 1$):

$$T_\mathrm{map}(p) = \sum_q B(p, q)\, T_\mathrm{sky}(q) \quad\Longleftrightarrow\quad \mathrm{map} = \mathrm{sky} \circledast B$$

Every map is the true sky **convolved** with its own beam. A narrow beam keeps fine
structure; a wide beam averages it away.

### A.2 Why the beams must match

A compact source of fixed flux appears with peak temperature ∝ flux / beam area. Cas A
peaks at ~4,800 K in Haslam's 0.93° beam and at ~150 K once smoothed to 23°: the same
emission spread over a beam about 600 times larger in area. A ratio of two surveys
measured through different beams therefore mixes the sky's spectrum with the beams'
difference. Wherever the sky has structure between the two beam scales (the plane, Cygnus,
the edges of loops), the "spectral index" is biased. **An SED is only meaningful if every
point in it was measured through the same beam.**

### A.3 Only blurring is possible

Turning a wide-beam map into a narrow-beam one would mean deconvolution. The structure the
wide beam averaged away is lost, and recovering it amplifies noise without limit. So the
common beam must be the **widest**, which is TRIS's. Every other map is blurred down to it,
and TRIS is left as it is.

### A.4 The kernel

Blurring a map once more with a kernel $K$ gives, because convolution is associative,

$$\mathrm{map} \circledast K = (\mathrm{sky} \circledast B_\mathrm{native}) \circledast K = \mathrm{sky} \circledast (B_\mathrm{native} \circledast K)$$

The result looks like the sky seen through the effective beam $B_\mathrm{native} \circledast K$.
The kernel is defined by requiring that effective beam to be the target:

$$B_\mathrm{native} \circledast K = B_\mathrm{target}$$

**The kernel is the extra blur that turns a survey's own beam into TRIS's beam.**

For Gaussian beams, $B \propto \exp(-\theta^2 / 2\sigma^2)$ with
$\sigma = \mathrm{FWHM}/\sqrt{8\ln 2} \approx \mathrm{FWHM}/2.355$, convolution adds
variances (blurs are independent random displacements):

$$\sigma_\mathrm{target}^2 = \sigma_\mathrm{native}^2 + \sigma_K^2
\quad\Longrightarrow\quad
\mathrm{FWHM}_K = \sqrt{\mathrm{FWHM}_\mathrm{target}^2 - \mathrm{FWHM}_\mathrm{native}^2}$$

| map | native | kernel | effective beam |
|---|---|---|---|
| Haslam | 0.933° | √(23.366² − 0.933²) = **23.35°** | 23.366° |
| ARCADE 2 | 11.6° | √(23.366² − 11.6²) = **20.28°** | 23.366° |

Two consequences:

* **Using the target itself as the kernel over-smooths.** ARCADE 2 would end up at
  √(11.6² + 23.366²) ≈ 26.1°.
* **A map coarser than the target cannot be matched.** `extra_fwhm_deg` raises rather than
  return the NaN that √(negative) would give.

### A.5 How the smoothing is computed

On the sphere, a circularly symmetric kernel acts multiplicatively in spherical-harmonic
space, through its **window function** $b_\ell$:

$$b_\ell^\mathrm{target} = b_\ell^\mathrm{native}\, b_\ell^K, \qquad b_\ell = \exp\!\left[-\tfrac{1}{2}\ell(\ell+1)\sigma^2\right]$$

This is the same variance rule as A.4, since exponents add. `hp.smoothing` therefore:

1. transforms the map into spherical harmonics, $a_{\ell m}$ (`map2alm`, 3 iterations);
2. multiplies by $b_\ell^K$;
3. transforms back (`alm2map`).

Large $\ell$ means small angular scales, which $b_\ell$ suppresses. A convolution
preserves the mean, so Haslam's mean is unchanged by stage 2 (34.405 K before and after).

### A.6 Smoothing a partial map: normalised convolution

ARCADE 2 marks unobserved sky as 0. Smoothing it directly would average ~3 K sky with those
zeros and drag every pixel near the edge toward 0. With a mask $M(q) = 1$ where observed and
$0$ where not:

$$T_s(p) = \frac{\sum_q K(p,q)\, M(q)\, T(q)}{\sum_q K(p,q)\, M(q)} = \frac{\mathrm{smooth}(M \cdot T)}{\mathrm{smooth}(M)}, \qquad w(p) \equiv \mathrm{smooth}(M)(p) \in [0, 1]$$

Both the numerator and $w$ are computed with the same `hp.smoothing` and the same kernel.
$w(p)$ is the **fraction of the kernel's weight at $p$ that falls on observed sky**, and
dividing by it averages over observed sky only. A constant sky comes back exactly
constant, with no sag at the mask edge (`test_masked_smoothing_does_not_drag_the_mask_into_the_data`).

### A.7 The weight floor: why 0.5 and not "anything above 0"

The goal is the sky **as the TRIS beam would see it at $p$**. That needs the beam around $p$
to fall on observed sky, and $w(p)$ is the fraction that does. When $w$ is small:

* **The effective beam is no longer the target.** The normalised average uses the kernel
  truncated to the observed region and re-weighted: a lopsided beam whose centre is shifted
  toward the observed side. At $w = 0.1$, 90% of what TRIS would see is missing, and the
  value is an average of a sliver of sky possibly 10–20° away. That is **extrapolation,
  not a measurement at $p$**.
* **Noise is amplified** by the division by a small $w$.

Accepting every $w > 0$ would give a value to any pixel within the 20° kernel's wings of a
single observed pixel, spreading ARCADE 2's thin ring into a broad halo. (Stage 2's second
rule, *observed before smoothing*, stops values appearing off the ring. It does not stop a
ring pixel from being dominated by distant sky; the floor does.)

**Why 0.5.** It is the majority rule: at least half of what the target beam sees is real sky
at that position. At a straight mask edge, $w = 0.5$ falls exactly on the boundary, so:

* a region wider than the kernel keeps its whole footprint
  (`test_a_mask_wider_than_the_kernel_is_not_eroded`);
* a strip narrower than the kernel is rejected
  (`test_a_feature_narrower_than_the_kernel_cannot_survive`).

That is why ARCADE 2 loses its ring's narrow junctions. Its weights peak at ~0.85
(median ~0.6), so every ARCADE 2 value is somewhat lopsided, and the floor bounds how much.
A lower floor keeps more pixels at the price of more bias. For a full-sky
map, $w = 1$ everywhere and the floor never acts.

### A.8 Approximations

* *(circular kernel only)* TRIS's beam is elliptical (19.2° × 23.4°) and a single
  `hp.smoothing` kernel is circular. The target is the larger axis, so nothing is left
  sharper than TRIS in any direction; along the narrow axis the matched maps are 22% too
  wide. The elliptical kernel (A.9), which the pipeline uses, removes this.
* Real beams are not exactly Gaussian. The TRIS cuts have shoulders and sidelobes to
  −49 dB, so "same FWHM" means close, not identical.
* The stage 1 TRIS **maps** are not simply sky ⊛ TRIS beam. The map-maker partly deconvolved
  the rings into 3.66° pixels, with GSM2008 supplying the detail. The other maps are
  matched to the TRIS **beam**; the TRIS pixel values carry finer, prior-driven structure


### A.9 The elliptical kernel (`tris_cuts`, the pipeline's kernel)

*The pipeline applies `tris_cuts` in steps 1, 2 and 7 (`pipeline.beam_match_kernel`, `sed.tod_beam: beam_matched`).
`beam_matching.kernel`, which stage 2 and the map route read, is still `circular_gaussian`.*

**Why A.5 cannot do it.** `hp.smoothing` multiplies each multipole by one number $b_\ell$.
That only describes a kernel that looks the same in every direction around its centre.
TRIS's beam is 19.155° wide in its E plane and 23.366° in its H plane, so it has no
$b_\ell$. Smoothing with the circular 23.366° kernel left every map 22% too wide along E.
The elliptical kernel is therefore applied as a **direct sum on the sphere**
(`src/moonrunes/elliptical_beam.py`).

**The kernel at one point.** For an output point $p$ and an input pixel $q$, let $\theta$
be their separation and $\psi$ the position angle of $q$ seen from $p$, measured north
through east:

$$K(p, q) = B(\theta,\ \psi - \psi_E)\quad\text{for } \theta \le 90°,\qquad K = 0 \text{ beyond}$$

* $B(\theta, \phi)$ is the beam in its own frame: E plane at $\phi = 0°, 180°$ and H plane
  at $\phi = 90°, 270°$.
  * **`tris_cuts`:** $B$ is limTOD's `tris_cut_beam_response`, the archive's E and H cuts
    interpolated in θ and blended as $10^{[\,\mathrm{dB}_E(\theta)\cos^2\phi + \mathrm{dB}_H(\theta)\sin^2\phi\,]/10}$.
    This is exactly the beam the TOD route and stage 1 use.
  * **`elliptical_gaussian`:** $B = \exp\{-\tfrac12[(\theta\cos\phi/\sigma_E)^2 + (\theta\sin\phi/\sigma_H)^2]\}$,
    with $\sigma = \mathrm{FWHM}/2.3548$.
* $\psi_E$ = 7°: **the orientation.** TRIS points at the zenith. Its E plane lies along the
  meridian, rolled 7° east (`TRIS_Beam_Profile.txt`, both ring headers, limTOD's
  `TRIS_E_PLANE_EAST_OF_MERIDIAN_DEG`). At the zenith the meridian is the hour circle, so
  on the equatorial sky the E plane runs north–south (position angle 7°) and the H plane
  east–west (97°). The same orientation is used at every declination: the beam as TRIS
  would see it pointing there. $B$ is symmetric in $\phi \to -\phi$, so only $\psi_E$
  matters, not the handedness of the beam's frame.
* The 90° cut is the horizon: at the zenith, everything more than 90° from boresight is
  ground (limTOD's `tris_horizon_mask`). It matters only for the measured beam, whose
  archive floor is about −60 dB out to 176°.

The geometry, per output point with RA $a$ and Dec $d$:

* east $= (-\sin a, \cos a, 0)$;
* north $= (-\sin d\cos a, -\sin d\sin a, \cos d)$;
* for each input vector $\hat q$:
  * $e = \hat q\cdot\mathrm{east}$, $n = \hat q\cdot\mathrm{north}$, $r = \hat q\cdot\hat p$;
  * $\theta = \operatorname{atan2}(\sqrt{e^2+n^2},\ r)$ and $\psi = \operatorname{atan2}(e, n)$.

**The sum.** It is the normalised convolution of A.6 with this kernel. With $M(q)$ the
observed fraction of input pixel $q$:

$$T_s(p) = \frac{\sum_q K(p,q)\,M(q)\,T(q)}{\sum_q K(p,q)\,M(q)},\qquad w(p) = \frac{\sum_q K(p,q)\,M(q)}{\sum_q K(p,q)}$$

* **The working grid.** Inputs are first put on `nside_work` = 64 (0.92° pixels, 20×
  finer than the beam). That is mask-aware averaging for finer maps, and replication for
  ARCADE 2's nside 16.
* **The evaluation points.** $T_s$ and $w$ are evaluated at the 4 sub-pixel centres
  (`eval_subdivision` = 2) of each nside 16 output pixel, and averaged. Each output value
  is then a pixel average, as with the circular path's `all_children` regrid.
* **The cost.** 3072 × 4 output points × 49,152 inputs ≈ 6×10⁸ kernel evaluations per
  full-sky map, done as blocked matrix products: about 40 s per map.
* **The masks.** A pixel is kept if (a) all its sub-pixels at the survey's own nside were
  observed and (b) $w \ge 0.5$ at all four evaluation points. These are the same two rules
  as A.6–A.7, applied on the output grid.

**The survey's own beam.** As in A.4, the kernel $K$ must satisfy
$B_\mathrm{native} \circledast K = B_\mathrm{TRIS}$.

* **Elliptical Gaussian.** This is exact per axis, by A.4's variance rule:
  $\mathrm{FWHM}_{K,E} = \sqrt{19.155^2 - \mathrm{native}^2}$ and likewise for H.
* **Measured beam.** It is not a Gaussian, and there is no exact $K$. `kernel_for` decides
  per survey:

| native beam | surveys | kernel | effective beam |
|---|---|---|---|
| widens E by ≤ 0.2% (≤ ~1.2°) | Haslam 0.93°, Stockert 0.59°, Rhodes 0.33°, CHIPASS 0.24° | the measured beam itself | the measured beam, core 0.01–0.12% wider |
| broader | LWA1 80 MHz 2.04°, Maipu 4.6°, LWA1 35 MHz 4.65°, ARCADE 2 11.6° | `scaled_cuts`: the measured beam read at $\theta \times s$, with $s_E = 19.155/\sqrt{19.155^2-n^2}$ and $s_H$ likewise | core 19.155° × 23.366° (exact for Gaussian cores); shoulders approximately the measured shape |
| broader, alternative | the same | `elliptical_gaussian` (`broad_native_kernel`) | exact Gaussian core, Gaussian shoulders |

`notebooks/tests_analysis/` Part K2, section "The elliptical beam for the map route", plot 4, puts a point source through both
routes for ARCADE 2 and LWA1 35 MHz and compares the effective beams with the target.

**Tests.** `scripts/tests/test_elliptical_beam.py` checks:
* the geometry: position angles at the equator and at Dec +42°, and that the evaluation
  points fall in their own pixel;
* that the cut response equals limTOD's exactly;
* the half-power widths on both planes, and the compressed widths;
* that a constant sky returns the same constant;
* that a half-sky mask does not sag at its edge;
* that a point source comes out 19.155° north–south and 23.366° east–west with E due north;
* that `match_to_tris_beam` keeps only observed pixels that pass the floor.

---

## Appendix B — Harmonic-space checks

Rotating or convolving in spherical-harmonic
space is safe only if the map's $a_{\ell m}$ fall to ~zero before $\ell_\mathrm{max}$
($= 3\,n_\mathrm{side} - 1$); otherwise truncation and aliasing produce ringing. Plot the
$C_\ell$ to check, since beam smoothing should supply the suppression.
`notebooks/tests_analysis/` Part K2, section "Harmonic-space checks", has every plot and
printout behind the numbers below.

### C.1 Where the pipeline uses harmonics

A search of `moonrunes/src` and `limTOD` for every rotation and convolution found four
harmonic operations:

| # | operation | code | ℓ_max |
|---|---|---|---|
| H-a | full-sky map G → C | `frames.rotate_full_sky` (`rotate_map_alms`): every full-sky Galactic map in pipeline steps 1, 2 and 7 (Haslam, the pygdsm models; `Inputs._rotated`, `step_rhino`), stage 2 and the map route | 1535 |
| H-b | circular smoothing | `smooth_to_target` (`hp.smoothing`), only with `kernel: circular_gaussian` | 3·nside − 1 |
| H-c | pointing the TRIS beam | limTOD `generate_TOD_sky`: `map2alm` → `rotate_alm` → `alm2map`; stage 1, and the TOD route only with `sed.tod_beam: native` | 47 at `nside_hires` 16 |
| H-d | pointing the horizon mask | limTOD, same path, thresholded at 0.5 | 47 |
| H-e | pointing the RHINO beam (added with step 7, after these checks) | `hp.map2alm` of the RHINO beam at nside 64, then limTOD `pointing_beam_in_eq_sys` with the Jodrell Bank horizon; step 7 | 191 (healpy's default at nside 64) for the `map2alm`; not checked further |

Everything else is in pixel space: the masked-map rotations (`frames.rotate_masked`), the
GSM2008 prior rotation, every degrade and regrid, and the elliptical kernels
(Appendix A.9), which make every TOD of the pipeline's steps 2 and 7. The checks below cover H-a to
H-d; H-e has not been checked.

### C.2 Results

| # | a_ℓm → 0 before ℓ_max? | effect on what the analysis uses |
|---|---|---|
| H-a | **no**: raw Haslam tail/peak 1.5×10⁻¹⁰, set by pixelisation, not the 56′ beam | round trip G→C→G: 0.08 K rms, but **+33 K ringing at Cas A** (4779 K pixel), 490 pixels off by > 1 K. On the nside 16 smoothed product: **5×10⁻⁵ %** against smooth-then-rotate. **A full-resolution product made by rotating the raw map this way would inherit the ringing**; the pipeline makes none |
| H-b | input no (pixelisation, mask edges); **output yes**: every smoothed map reaches tail/peak 10⁻¹¹–10⁻¹⁶ by ℓ ≈ 35 | against the same Gaussian computed exactly in real space: ARCADE 2 (masked ring, ℓ_max 47) ≤ 0.05%; Haslam ≤ 0.48% (0.08% rms), patterned like the known ~0.25% width difference between a Gaussian in ℓ and one in angle, not like ringing |
| H-c | **marginal**: the beam's C_ℓ(ℓ_max)/C₀ = 1.4×10⁻⁶ and turns up just below ℓ_max (aliasing); its map → a_ℓm → map round trip makes negative pixels down to −0.05% of peak | pointed beam within 0.6% of peak of the exact pixel-space beam; **TODs within 0.043%** of exact on the same sky (0.008% at nside 64) |
| H-d | **no** (a step) | 36 extra horizon pixels at nside 16 (1572 vs 1536); included in H-c's 0.043% |

**Larger than all of these:** the sky's own pixelisation at nside 16 moves the TODs by up
to 0.53% (0.17% rms) against an nside 128 reference, and by 0.026% at nside 64. **Also
verified on the way:** limTOD's pointed beam fixes the E plane's position angle at +7°
(0.6% of peak agreement, against 3.6% for −7°), as the elliptical kernel assumes.

### C.3 Consequences

* At the precision of the SED analysis (per-pixel changes of ~1%, an offset of 13–18%),
  the harmonic steps are negligible for every nside 16 product.
* The one real exposure is H-a at **full resolution**: rotating raw nside 512 Haslam to equatorial rings at bright
  compact sources (+33 K at Cas A). Nothing in the pipeline rotates a full-resolution map it then uses at full
  resolution; at nside 16 the effect is 5×10⁻⁵ %.
* `tris.nside_hires` = 64 (with the TOD sky on 64) removes both the beam aliasing (H-c) and
  the 0.5% pixelisation effect.
* With the circular kernel, stage 2's smoothing is H-b. The pipeline's elliptical kernel involves no harmonics.

---

## Appendix C — Convolve → deconvolve with limTOD

`notebooks/tests_analysis/` Part K2, section "Convolve → deconvolve with limTOD".

**Method.** All with limTOD's own functions, on the nside 16 grid.

* **Beams:** `approximate_tris_gaussian_beam_map`, circular (23.366°) and elliptical
  (19.155° × 23.366°).
* **The operator A:** the beam pointed at each of the 3072 pixel centres with
  `pointing_beam_in_eq_sys`. That is a zenith pointing at LST = RA and latitude = Dec,
  selfrot −7°, with the TRIS horizon. **A s** reproduces `generate_TOD_sky` to 4×10⁻¹⁶.
* **Convolved map:** c = A s.
* **Deconvolved map:** `wiener_filter_map(c + noise, A)`, with Gaussian noise at 10⁻²,
  10⁻⁴ (about the TRIS rings' relative error) and 10⁻⁶ of each value, and a weak prior
  (mean = the convolved map's mean, σ = the map's mean).
* **The maps:** Haslam, plus every SED map. Partial maps are filled outside their mask by a
  T–T fit to Haslam, and scored only on observed pixels.

**Results (Haslam unless stated).**

| | circular | elliptical |
|---|---|---|
| modes above 10⁻² / 10⁻⁴ / 10⁻⁶ of the largest singular value (of 3072) | 320 / 1855 / 2988 | 377 / 1959 / 3001 |
| convolved / input − 1, rms (TRIS stripe) | 17.7% (14.3%) | 16.8% (13.3%) |
| deconvolved / input − 1, rms, noise 10⁻² / 10⁻⁴ / 10⁻⁶ | 23.2 / 38.8 / 14.4% | 24.8 / 36.5 / 13.8% |
| highest ℓ with correlation ≥ 0.9, noise 10⁻² / 10⁻⁴ / 10⁻⁶ | 15 / 21 / 47 | 15 / 22 / 47 |
| deconvolved vs input after smoothing both to 10° (noise 10⁻⁴) | 3.8% | 2.8% |
| the same, every SED map | 2.1–5.3% | 1.7–3.4% |

* **Elliptical − circular,** as a percentage of the input:
  * convolved maps, 1.9% rms (max 11.5%);
  * deconvolved maps, 50% rms at the pixel level (noise) and 4.2% at 10°.

**Conclusions.**

* **Deconvolution does not return the maps pixel by pixel.** Structure the beam
  suppressed below the noise comes back as amplified noise.
* **Large scales return essentially exactly:** ≥ 0.9 correlation to ℓ ≈ 21 (~9°) at
  10⁻⁴ noise, and agreement to a few percent at 10°.
* **The elliptical beam passes more modes and recovers better** at every noise level and
  for every map.
* **Stage 1 is a deconvolution with far less data** (one ring), so its TRIS maps are
  reliable only on large scales. That limits the map route's per-pixel comparison

* **Beam matching** (stage 2, the TOD route) is a convolution, and is exact.

**Along the TRIS ring (LST), with the pipeline's own noise** (`sed_prototype.sigma_for`:
10% for LWA1, Maipu and Haslam; 2.8% for Stockert; ARCADE 2's 7.5 / 6.0 mK; CHIPASS and
Rhodes have no data on the ring):

* **Convolution changes the maps mainly at the Cygnus plane crossing** (LST 270–330°):
  −45 to −80% on the brightest pixels at LST ≈ 305°, and +15 to +55% beside them.
  Elsewhere it is within ±20%, and ARCADE 2 changes by < 1%.
* **The two beams give nearly the same convolved ring.** The ring runs along the H plane,
  where both beams are 23.366°.
* **Deconvolution scatters by 10–25% rms at every LST.** The scatter is noise, not
  concentrated at the plane. The elliptical beam is a little closer for most surveys.

---

## Appendix D — Two-step against one-step beam matching

`notebooks/tests_analysis/` Part K2, section "Two-step against one-step beam matching".

**The test.** With the pipeline's own beam matching (`match_to_tris_beam`), compare:
1. **Two-step:** Haslam (nside 64, equatorial) convolved with a survey beam, then matched
   to the TRIS target, with the pipeline told the survey beam's FWHM.
2. **One-step:** Haslam matched directly.

**The survey beams:**
* **control:** a Gaussian of 5°;
* **complicated:** an elliptical 5° × 3° main lobe at position angle 30°, a sidelobe ring
  at 7° (−15 dB) and a 20° error beam (−25 dB). 17.6% of its weight is outside the main
  lobe.

**The pipeline kernels:** all three.

| survey beam → kernel | rms of two-step / one-step − 1 | max \|Δ\| |
|---|---|---|
| Gaussian → circular / elliptical Gaussian | 0.02% | 0.05–0.07% |
| Gaussian → measured TRIS beam (default) | 0.14% | 0.44% |
| complicated → circular / elliptical Gaussian | 0.45% / 0.52% | 1.5% / 1.8% |
| complicated → measured TRIS beam (default) | 0.29% | 1.1% |

**Conclusions.**
* **The convolution composes correctly**, exactly so for Gaussian kernels.
* **The default kernel's compression for broad survey beams is approximate** (0.14% on a
  Gaussian survey beam).
* **A non-Gaussian survey beam described only by its FWHM is under-corrected by 0.3–0.5%
  rms**, up to ~1–2% at the bright plane. The two-step map is lower on the plane and
  higher beside it. This is small next to the assumed 10% survey error bars, and
  comparable to the kernel-shape effects.

**Rerun with four FWHM scalings.** `scripts/fwhm_scaling_test.py` repeats
this test for the complicated survey beam, with the FWHM given to the pipeline set to the
main lobe's measured major axis (5.010°, as above), minor axis (3.007°), arithmetic mean
(4.009°) or geometric mean (3.881°). The kernels, sky, grids and one-step reference are
the same.

| kernel | std of two-step / one-step − 1: minor → geometric → arithmetic → major | residual std [K], minor → major |
|---|---|---|
| circular Gaussian | 0.73 → 0.62 → 0.61 → 0.45% | 0.45 → 0.26 |
| elliptical Gaussian | 0.82 → 0.71 → 0.69 → 0.52% | 0.50 → 0.30 |
| measured TRIS beam | 0.60 → 0.48 → 0.46 → 0.29% | 0.37 → 0.17 |

* **The major axis is best for every kernel** and on every statistic. The larger the FWHM
  the pipeline is told, the less extra smoothing it adds, which partly makes up for the
  sidelobes and error beam. Even so, every median stays positive, so every scaling
  under-corrects.
* The major-axis rows reproduce the table above exactly.
* The mean residual is −0.002 to −0.004 K in every case.
* **Rerun:** `python scripts/fwhm_scaling_test.py` (~7.5 min, `limtod` env). Outputs go to
  `test_outputs/fwhm_scaling_test/`; `--replot-maps` redraws the residual maps from the saved
  `.npz`.

---

## Appendix E — Beam averaging with spectral-index blobs

`scripts/beam_averaging_blobs/` (script, CSVs, plots and a README with every parameter and caveat).

**The question.** If regions inside the TRIS beam have different spectral indices, does
beam averaging change the *shape* of T vs LST across frequencies, not just the
normalisation?

**Method.**
* **Sky:** Haslam 408 MHz (`HASLAM_DESTRIPED_ONLY.fits`), extrapolated pixel by pixel at
  nside 512 as T_ν = T₄₀₈ (ν/408)^β(pixel).
* **β map:** β₀ = −2.7, plus four 4° Gaussian blobs on the stripe (Dec 42.43°) at
  RA 30/120/210/300° with β = −2.5/−2.9/−2.6/−2.8. The values were fixed before the first
  run and not tuned.
* **Observation:** the TOD route's own `sed_prototype.Inputs._native_tod`, i.e. limTOD's
  measured TRIS cut beam at nside 16 and the 120 ring LSTs, at 408, 600 and 820 MHz.
* **Control:** β = −2.7 everywhere.
* **Metric:** shape change = S_blob / S_control − 1, with S = T / mean over the ring.

**Results.**

| | 600 MHz | 820 MHz |
|---|---|---|
| control: normalised shape vs 408 MHz, max deviation | 6×10⁻¹⁶ | 7×10⁻¹⁶ |
| largest shape change, with the beam | 0.27% (LST 297°) | 0.49% (LST 297°) |
| normalisation change | −0.044% | −0.077% |
| largest shape change, ring sampled without the beam | 8.07% | 15.07% |

**Conclusions.**
* **Beam averaging does change the shape, by a fraction of a percent here.** Each blob
  leaves a bump or dip about one beam wide, with its sign set by βᵢ − β₀. The normalisation
  barely moves.
* **The beam dilutes the blobs strongly.** At their centres they change the sky by 8–15%,
  but a 4° blob fills a small part of the 19° × 23° beam. The effect scales roughly with
  blob area and with βᵢ − β₀.
* **Point sources matter.** The blob at RA 300° covers Cygnus A, which the destriped map
  keeps, and its effect doubles (−0.49% against −0.23% on `HASLAM.fits`).
* **Assumed:** the same beam at every frequency, and the power law applied to the map as
  given (the CMB and sources included).
* **Rerun:** `python scripts/beam_averaging_blobs/beam_averaging_blobs.py` (seconds, `limtod` env);
  `python scripts/beam_averaging_blobs/replot_from_csv.py` redraws the summary plots from the CSVs.
