# REVIEW_CHECK: checking the AI-generated review of the TRIS paper

Written 2026-12-04. Read-only check: no code, notebook, output or paper file was changed, and no pipeline step or
notebook was re-run. Where I computed something I did it in a throw-away script outside the repo, reading the
stored outputs; the working is in the appendix so it can be repeated.

**Paper:** `../../Papers_and_reports/moonrunes_paper/main.tex` (26 Nov). Section and equation numbers are from its
`main.aux`. Note that `main.pdf` (23 Nov) is older than `main.tex`. Below, `tex:N` means main.tex line N.
**Outputs:** `paper_outputs/pipeline/` (power law, TRIS excluded from the selection) and
`paper_outputs/pipeline_tris_in/` (TRIS included). Survey set: the 13-point set (9 LWA1, Maipu, Stockert 1420,
TRIS 600.5, TRIS 817.8) unless stated otherwise.

**Provenance warning, relevant to items 13, 16 and 17.** The CSVs in `paper_outputs/zero_level_offsets/`,
`paper_outputs/robustness_check/` and `paper_outputs/model_choice/` (all 18 Nov) come from the **six-point** survey
set (e.g. `table2_chi2.csv` has N = 618 = 6 × 103, and `loo_standardised_errors.csv` has 6 surveys). The paper
quotes **13-point** values. These appear in the stored cell outputs of notebooks Part D (20 Nov) and Part I, but not
in any CSV. For Part H, they appear nowhere in the repo; I reproduced them by recomputation (item 13). Those CSVs
are **stale**, not wrong.

| # | claim | verdict | evidence | proposed fix (text only, not applied) |
|---|---|---|---|---|
| 1 | Abstract "needs an offset of −3.9 K" is ambiguous or reversed; the correction form is T_corr = 0.983 T_H + 3.80 K | **CONFIRMED** (abstract reads reversed; Eq. 14 itself is right) | Code: `src/moonrunes/pipeline.py:898–908`, `york(P, T_MOD)`, i.e. **T_Haslam = a·T_PL + b**, York fit with errors on both axes (σ_P = posterior std; σ_H = 10 % ⊕ 3 K). `step6_predict_408/scale_offset_408.csv` row 1: a = 1.0169 ± 0.0383, b = −3.865 ± 1.138 K. Then s = 1/a = 0.9834 and o = −b/a = +3.801 K, matching Eq. 14 (tex:600–605). The relation the review calls "Eq. 14" is Eq. 13 (tex:571–575). Abstract (tex:108): "it needs an offset of −3.9 K" reads as "add −3.9 K", but the map needs **+3.8 K added**. The −3.9 K is the intercept of the map against the prediction. §6.3 (tex:611) and §9 (tex:768) say this correctly. | Abstract: "Against this prediction the map's scale is consistent with unity, but it lies 3.9 K below it ($T_{\rm Haslam} = 1.017\,T_{\rm PL} - 3.87$ K, errors on both axes); as a correction it needs $+3.8$ K ($T_{\rm corr} = 0.983\,T_{\rm Haslam} + 3.80$ K), and this offset is positive in every variant of the analysis." State the regression direction wherever *a*, *b*, *g*, *z* appear (§3.5, Table 5, Fig. 9). |
| 2 | "None of the existing models agrees with TRIS within its uncertainty" | **CONFIRMED at 600.5 MHz, REFUTED at 817.8 MHz** | Computed from `step2_ring_tods/beam_matched_tods.csv` and `ring_tods.csv`; full table in §A below. At 600.5 MHz (σ_TRIS median 0.067 K) every model is far outside: the best, Carter-corrected GSM2008, has median −1.226 K, rms 1.373 K and 0/120 samples within 1σ. At 817.8 MHz (σ_TRIS 0.430 K) **Carter-corrected GSM2008 has median −0.247 K, rms 0.388 K, 90/120 samples within 1σ**; uncorrected GSM2008 has −0.473 K and 48/120. The unqualified claim is only in the abstract (tex:108). §3.4.3 (tex:366), §8.1 (tex:723) and §9 (tex:766) all say "at 600 MHz". The review's "Section 7" does not contain the claim. | Abstract: "At 600 MHz, where the TRIS uncertainty is 0.07 K, none of the existing models agrees with TRIS; at 820 MHz (0.43 K) only GSM2008 with the Carter correction does." |
| 3 | RHINO "extrapolation" wording | **CONFIRMED** | "Extrapolat-" appears at tex:108, 130, 616 and 622; only tex:108 is about RHINO. LWA1 60, 70, 74 and 80 MHz are all **fit points** (step 5 manifest `data_sets`; `PIPELINE_REPORT.md` step 5), so the RHINO-band prediction is an interpolation, as §7.1 says (tex:695). The things that *are* extrapolated to 60–80 MHz are the published 408 MHz corrections: Carter is carried with GSM2008's spectrum (Eq. 6) and Irfan with the Irfan & Puglisi spectrum (step 7). The "two orders of magnitude" (tex:108, tex:746: (408/70)^2.5 ≈ 82) is about that extrapolation. | Abstract: "Interpolated to the 60–80 MHz band of RHINO, which lies inside the fitted range, our prediction differs from the existing models by up to about 20 per cent on a common convention; how a 408 MHz correction is *extrapolated* down to that band changes its effect there by nearly two orders of magnitude." |
| 4 | Model selection is reported with and without TRIS everywhere; quoted values | **Values CONFIRMED; reporting REFUTED** (both outcomes appear only in §6.4) | Without TRIS (11 points): ΔΣlnZ(PL − CPL) = **36.27**, PL − ME2 = 140.72, PL − ME3 = 149.44, highest-Z counts 98 / 22 / 0 / 0 (`pipeline/step3_model_comparison/evidence_summary_tod.csv`, `step4_model_selection/selection.json`). With TRIS (13 points): CPL − PL = **33.96**, CPL − ME2 = 124.03, CPL − ME3 = 249.09, counts 72 / 48 (`pipeline_tris_in/step4_model_selection/selection.json`). Per sample with TRIS, from `pipeline_tris_in/step3_model_comparison/evidence_per_unit_tod.csv`: **18** samples with ΔlnZ > +1, 13 with < −1, median +0.18 (16–84 %: −0.58 to +0.90), all as tex:631. Where they are reported: abstract (tex:108), without TRIS only; §5.3 (tex:510–511), without only; §6.4 (tex:631), both; §8.2 (tex:730–731), without only; §8.5 (tex:751) says TRIS is "not [added] for the model comparison"; §9 (tex:768), without only. | Add one sentence to the abstract, §8.2 and §9: "Without TRIS the summed evidence prefers the power law (Δ ln Z = 36.3; no sample favours curvature by Δ ln Z > 1); with TRIS it prefers the curved power law (Δ ln Z = 34.0; 18 samples above +1, 13 below −1). Both sums overstate the preference because the ring samples are correlated." §8.5: "…not for the model selection of Section 5.3 (a selection with TRIS is in Section 6.4)." |
| 5 | §8.2 "wins no ring sample" contradicts §6.4 | **CONFIRMED** (true only without TRIS) | §8.2, tex:731: *"The evidence does not yet require it: with the published uncertainties, a curved power law wins no ring sample."* §6.4, tex:631: *"Repeated with TRIS included … it selects the curved power law. Its summed ln Z is ahead of the power law by 34.0 … with 18 samples above +1 and 13 below −1."* Without TRIS: 0 wins, 8 losses, 112 ties (22 borderline), computed from step 3; §5.3 (tex:511) has this right. | §8.2: "Without TRIS the curved power law wins no ring sample; with TRIS it wins 18 and loses 13, and its summed evidence is ahead by 34.0 (Section 6.4)." |
| 6 | Haslam–600 MHz T–T index: −2.44 or −2.47? | **Both numbers exist; they come from different fits.** −2.47 matches the method the paper states. | Both are at tex:452, in the same paragraph. **−2.44** (−2.435 ± 0.021) is the model's 408 MHz TOD with **zero x-error** against TRIS: a weighted fit with y errors only, χ²/ν = 36.0 (`paper_outputs/phil_plots/plot5_model_implied_betas.csv`, row "Haslam (uncorrected)"; Part E cell 34, `york_beta(T408, zero, …)`). **−2.47** (−2.466 ± 0.097) is the Haslam map with its 10 % ⊕ 3 K errors against TRIS, York fit with errors on both axes, χ²/ν = 0.043 (`plot4_tt_betas_data.csv`, "Haslam 408, TRIS 600"). §4.1 / Eq. 9 says T–T fits use errors on both axes and 10 % ⊕ 3 K for the 408 MHz map, so −2.47 is the Eq.-9 value; it is also what Fig. 5 shows. The two differ by 0.03, a third of σ. At 820 MHz both give −2.53 (−2.528, −2.532). All the model rows at tex:452 (Carter −2.51/−2.57, GSM2016, LFSM, GINAN) use the zero-x-error fit. | tex:452: "Treating each model's 408 MHz TOD as exact (weighted fit, TRIS errors only), the uncorrected map, GSM2008 and the Irfan-corrected map give −2.44 to 600 MHz …; with the map's own 10 % ⊕ 3 K errors, as in Fig. 5, the map gives −2.47 ± 0.10." |
| 7 | "4–7 %" RHINO-beam vs TRIS-beam increase; review says 6.5 % at 60 and 6.7 % at 80 MHz | **CONFIRMED** at 60 and 80 MHz; 74 MHz **CANNOT TELL** | Stated at tex:712. Medians from `step7_rhino/rhino_summary.csv`. The pipeline's RHINO frequencies are **60, 65, 70, 75, 80 MHz** (`configs/run_pipeline.yaml` `pipeline.rhino.freqs_mhz`), so there is no 74 MHz output. RHINO/TRIS − 1: 60 MHz 3945.26/3703.78 = **+6.52 %**; 65 MHz +5.74 %; 70 MHz 2658.97/2522.59 = **+5.41 %**; 75 MHz +4.09 %; 80 MHz 1937.63/1816.81 = **+6.65 %**. Range 4.1–6.7 %, not monotonic in frequency. Index between the median temperatures: −2.476 (TRIS beam), −2.472 (RHINO beam), as tex:697 and 712. | tex:712: "4.1–6.7 per cent warmer". Do not quote 74 MHz unless step 7 is re-run with it (needs `../rhino-beams`). |
| 8 | Fig. 1: text says five maps, caption says twelve | **Caption correct; text wrong** | `notebooks/10_paper_plots.ipynb` cell 5 loops over `SURVEY_FILES`. The stored output is "Figure … with 24 Axes", i.e. 12 maps plus 12 colour bars: 9 LWA1, Maipu, Stockert 1420 and Haslam. tex:142 says "shows five of them". tex:197 also says "We keep **twelve** maps for our fit", but the fits use **eleven** surveys plus TRIS (§5.3, step 3 manifest); the twelfth map is Haslam, which is never a fit point. Notebook 10 cell 0 still says "all five surveys" (stale note). | tex:142: "Fig. 1 shows the twelve maps with data on the ring." tex:197: "We keep eleven maps for the fits: … Fig. 1 shows them, with the 408 MHz map that is our target, over the part of the sky TRIS observed." |
| 9 | Leftover placeholders and odd numbering | **CONFIRMED** (list below) | tex:41 `\drafttrue` (red TODO marks print); tex:53 `\showeditstrue` (no `\edits{}` is used in the body, so this is harmless); tex:97 "Accepted XXX. Received YYY" (the MNRAS template; leave until acceptance); tex:725 "(to be confirmed)" on the lower-GINAN-anchor claim; tex:775 `\todo{Funding, facilities, people.}`; tex:779 `\todo{repo URL}`. No "TBC". **Numbering:** `\paragraph` at tex:633, 642 and 679 sit directly under subsection 6.4 with no subsubsection, and `mnras.cls:751` sets `secnumdepth` to 4, so they print as 6.4.0.1–6.4.0.3. `refs.bib`: 0 VERIFY entries. Other leftovers: tex:132 "we use the adopted spectral model to and use it to fit"; tex:142 "a few total-intensity radio map"; tex:195 and 197 "3.41,GHz", "1248,MHz", "1400,MHz", "2326,MHz", "80,MHz", "45,MHz", "1420,MHz" (missing `\`). | Funding and URL: fill in. Leave "(to be confirmed)" until confirmed (paper CLAUDE.md rule 6). Numbering: use `\paragraph*` or `\subsubsection` for the three headings. Fix the typos. Set `\draftfalse` for submission. |
| 10 | §2.2 says survey maps supply per-pixel uncertainties; check LWA1 | **REFUTED as worded** (the paper says the opposite); LAMBDA LWA1 error maps **CANNOT TELL** | tex:206: "**None** of the surveys provides per-pixel uncertainties." Pipeline: `sed_prototype.sigma_for` (`src/moonrunes/sed_prototype.py:177–187`) builds σ from `PUBLISHED_ERRORS` (`:45–`): LWA1 = 0.20·T, no zero-level or noise term; Maipu 1.7 % ⊕ 39 K; Stockert 5 % ⊕ 0.5 K ⊕ 0.017 K; Haslam 10 % ⊕ 3 K (checked: `haslam_sigma_K` in `prediction_408.csv` equals this exactly); TRIS statistical ⊕ zero level (`ring_sigma`, `:190`). The LWA1 files in `res/` each have a single column, `I_STOKES`, with no uncertainty column. Whether LAMBDA distributes separate LWA1 per-frequency uncertainty maps is not recorded in the repo and I did not look it up. Duplicated constants: `configs/error_bars.csv` and `PUBLISHED_ERRORS` hold the same values (Part H checks them against each other). | If LWA1 uncertainty maps exist on LAMBDA, tex:206 is wrong for LWA1: either use them or write "The files we use carry no per-pixel uncertainties; for LWA1 we adopt …". Otherwise no change. |
| 11 | 45 MHz beam: Table 1 uses 4.6°; review says LAMBDA lists 3.6 × 3.6° | **Code and Table agree (4.6°); review only partly right**; LAMBDA text **CANNOT TELL** | `src/moonrunes/sky_maps.py:52–54`: Maipu `fwhm_deg=4.6`, recorded as "4.6° × 2.4° (Maipu) / 3.6° (MU)", source "LAMBDA fg_maipu_info; Guzmán et al. 2011". `docs/DATA_SOURCES.md:47` says "4.6° used". Table 1 (tex:158) gives 4.6°. By the repo's own record, 3.6° is the **MU** beam and Maipu is 4.6° × 2.4°; using the major axis matches the test at tex:292 (quoting the major axis gives the smallest error). The LAMBDA page is not in the repo. LWA1 at 45 MHz (tex:157, 3.62°, read from the file) is a different survey at the same frequency, which may be the source of the review's number. | Table 1, Maipu row: "4.6° × 2.4° (Maipu), 3.6° (MU); 4.6° used", with a footnote pointing to tex:292. |
| 12 | Moment/curvature prior: ω₁ = δβ, ω₂ = 2C + δβ²; C_eff = (ω₂ − ω₁²)/2 | **CONFIRMED algebra; the paper's sentence is inaccurate** (the decision is unaffected) | e^{δβx + Cx²} = 1 + δβ x + (C + δβ²/2) x² + O(x³). Matching 1 + ω₁x + ½ω₂x² gives ω₁ = δβ and ω₂ = 2C + δβ², so C_eff = (ω₂ − ω₁²)/2 (checked numerically, §C). The code implements Eq. 12 exactly (`scripts/model_comparison/models.py:77–85`; priors in `configs/model_comp_config.yaml`). tex:480 says "ω₂/2 spans the same range as C, so neither model is given a wider prior on curvature" and "e^{Cx²} ≈ 1 + Cx²". Over the prior box ω₁, ω₂ ∈ [−1, 1], **C_eff ∈ [−1.0, +0.5]**; 2/3 of the prior volume has C_eff < 0 and 17 % has \|C_eff\| > 0.5. The implied β = −2.7 + ω₁ spans [−3.7, −1.7], against [−3.5, −1.5]. The data span x = −2.46 to +1.25 (x² up to 6.0), so second-order equivalence is poor: at 35 MHz, for the median curved fit, the exponential gives 0.480 and the matched polynomial 0.273. 34 % of the moment prior box gives a non-positive model at 35 MHz. | tex:480: "The coefficient of x² in the moment expansion, ω₂/2, has the same range as C; but the curvature it implies, (ω₂ − ω₁²)/2, spans −1 to +0.5 over the prior, and the two models agree only to second order in x, which is poor at the lowest frequencies (\|x\| ≈ 2.5)." |
| 13 | χ²/dof 0.65 → 11.4 when shared offsets are added (§3.5) | **Values CONFIRMED by recomputation; the interpretation needs fixing; provenance missing** | Likelihoods: baseline = pipeline step 5 (`pipeline.py:732–736`), Gaussian with full σ (zero-level term included), independent per point. With offsets: notebook Part H (cells 1, 7, 8), MAP of F(o) = Σᵢ min χ²ᵢ(o) + Σₖ(oₖ/σ_zl,k)², with the zero-level term **removed** from each point's σ for the four surveys that get an offset (TRIS 600 σ median 0.0666 → 0.0090 K; TRIS 820 0.430 → 0.010 K; Maipu 129.8 → 123.8 K; Stockert 0.502 → 0.049 K). LWA1 gets no offset and keeps 20 %. Offsets are bounded at ±10 prior widths. My recomputation on 103 samples (Cygnus ± 25° masked, 13 points): baseline χ² = 732.47, N = 1339, k = 206, dof = 1133 → **0.6465**. Config (1), power law plus 4 offsets: χ²_data = 12 852.6, prior term 150.2, k = 210, dof = 1129 → **11.38** (F/dof 11.52). TRIS 600 offset at the bound (−0.66 K = −10 widths); Maipu +260.9 K (+6.69 widths). Config (3), curved: **0.694**; Maipu **−213.2 K (−5.47 widths)**; median C −0.157. All match tex:410. The stored `paper_outputs/zero_level_offsets/table2_chi2.csv` is six-point (0.956 → 29.65; stale). Paragraph below. | tex:410: "…χ²/dof rises to 11.4 from 0.65, because the zero-level terms are moved out of the per-point errors and into shared offsets; with those reduced errors and the offsets fixed at zero, χ²/dof would be 189, so the offsets lower it, but a power law with common offsets still does not describe the data." Add that the TRIS 600 offset sits at the search bound, so 11.4 is not the unconstrained minimum. Save the 13-point Part H tables (a user decision). |
| 14 | Fig. 9: scaling P by k ⇒ g → g/k, z unchanged; horizontal locus expected | **CONFIRMED** | Algebra: H = gP + z = (g/k)(kP) + z. For any linear fit in which σ_P scales with P (York; `pipeline.york`), the solution is equivariant: g′ = g/k and z′ = z. Checked numerically with the pipeline's `york` on step 6 data for k = 0.8 and 1.25: a·k and b unchanged to 4 d.p. (§D). With β fixed, the TRIS-only prediction is P_i = A_i(β) with A_i ≈ T₆₀₀,i·(408/600.5)^β, a common factor k(β) at every sample, because TRIS 600 dominates the weight (σ 0.067 vs 0.43 K). It is exact only if one point carries all the weight. So z ≈ −4.23 K for every β (tex:616) follows from the form of the fit. It tests only a **uniform** multiplicative error in the extrapolation, not a spectral index that varies along the ring, and not curvature. Evidence that z does depend on per-sample spectra: TRIS-only with per-sample β gives z = −7.63 K (tex:615), against −4.23 K at fixed β, and curved-PL predictions give z between −4.7 and −8.5 K (tex:412). | tex:617, §8.3 (tex:737) and §9 (tex:768): replace "does not depend on the spectral index used to carry TRIS to 408 MHz" with "is unchanged by a uniform change of the extrapolation index, which by construction moves only the scale; it does change, between −4.2 and −8.5 K, when the index or curvature varies from sample to sample." |
| 15 | 408 MHz prediction: review 32.15 / 35.49 K vs earlier 31.69 / 35.13 K | **CONFIRMED: median vs mean of the same per-sample prediction** | `step6_predict_408/prediction_408.csv` `prediction_K` (power law, 120 samples): **median 32.1497, mean 31.6888**. `pipeline_tris_in/step5_fit/fit_summary.csv` `A_K maxlike` (curved): **median 35.4869, mean 35.1312**, identical to `curved_sky_model/ring_params.csv`. Same samples (all 120), beam, map version and pipeline stage. Not a mask, beam or convention difference. In the paper: 32.15 median (tex:530, 626); 31.69 ring **mean**, labelled as such in the Table 2 caption (tex:233, 241); 35.49/35.5 median (tex:626, 633, 673); 35.13 does not appear. Differences: 0.46 K (PL), 0.36 K (curved). | None needed. Optionally write "median" next to 32.15 at tex:530 (it already says "a median of"), and keep "mean" in the Table 2 caption. |
| 16 | Held-out MSE 33.5 → 6.2 with curvature; χ²/dof 11.4 for shared-offset PL | **CONFIRMED** (from notebook outputs and recomputation); the on-disk CSVs are **stale** | Part D stored cell outputs (cells 15 and 27; `notebooks/tests_analysis/Part_D_…ipynb`), 13 points: mean z² **33.48 (PL) vs 6.18 (CPL)**; TRIS 600 **342.00 vs 14.84**; Maipu 86.03 vs 62.24; ΔAIC < −2 at 62 samples vs 0. All match tex:513. But `paper_outputs/model_choice/loo_standardised_errors.csv` (6 surveys) gives 90.28 vs 22.63, and `decision_summary.csv` gives 26 AIC samples (six-point; stale). χ²/dof 11.4: see item 13 (my recomputation 11.38). | No text change. Rewriting the Part D / Part H CSVs with the 13-point set needs a notebook re-run, which is your call. Until then the tables Phil would open do not match the paper. |
| 17 | 3.9σ significance (§6.2): per-pointing or shared calibration errors? | **CONFIRMED that the errors are drawn per pointing; recomputed with shared errors: ~1.1–1.2σ** | Computed at `pipeline.py:908`: York fit with σ_H,i = √((0.1 T_i)² + 3²) at **every** sample, independent (diagonal). Haslam's 3 K zero level and 10 % scale are therefore treated as 120 independent draws, and that budget dominates σ_b (the fit has χ²/ν = 0.063, so the data scatter is far smaller than the assumed errors). o/σ_o = 3.801/0.984 = **3.86σ**. With ×2.6: **1.49σ**. With ×3.24 (item 19): 1.19σ. **Shared once** (§B): statistical part from the residual scatter about an OLS line (rms 1.135 K; o = +3.47 K), ×2.6, plus the Haslam zero level (3 K) and scale (10 %) once on b and a, plus TRIS 600's 0.066 K zero level carried to 408 MHz (0.17 K): **o = 3.47 ± 3.07 K, 1.13σ** (1.16σ formal, 1.11σ with ×3.24). Measurement error only, without Haslam's own budget: 12.7σ formal, **4.9σ ×2.6**, 3.9σ ×3.24. | Separate the two questions in tex:606: (i) is the measured offset non-zero? Use the measurement error (scatter-based, ×2.6): ≈ 5σ. (ii) Is it beyond Haslam's stated ±3 K zero level? ≈ 1.2σ, so it is consistent with the published uncertainty. Drop "3.9σ from zero", which uses Haslam's prior errors as if they were independent noise. The same applies to the Carter comparison (1.2σ, 2.9σ) and to Table 5. |
| 18 | Gain–offset correlation ≈ −0.93 | **CONFIRMED** (from the York covariance; there are no posterior samples for this fit) | York covariance cov(a,b) = −x̄_adj·σ_a², with x̄_adj = 28.15 K, gives ρ(a,b) = **−0.947**. Propagated to s = 1/a, o = −b/a: ρ(s,o) = **−0.931**; a Monte Carlo of 2×10⁵ draws gives −0.931. The paper says ρ ≈ −0.93 (tex:605). The value depends on the error model: with the shared treatment of item 17, ρ(s,o) ≈ −0.05. | None, but state that ρ comes from the fit covariance under independent per-sample errors. |
| 19 | Ring has ~11–12 FWHM lengths, not 18 | **CONFIRMED** | Great-circle length of the ring: 360° × cos 42.433° = 265.8°. Along-track FWHM is the H plane, 23.366° (the ring runs along the wider axis, tex:182), so 265.8/23.37 = **11.4** beams (13.9 with the E-plane width). tex:249 uses 360°/20° ≈ 18, which counts degrees of RA as if they were angle on the sky. Factor √(120/18) = 2.58 → "2.6"; with 11.4 it is **√(120/11.4) = 3.24**. The 2.6 is used at tex:249, 383, 408, 437, 446, 575, 579, 617, 622 and 751. | tex:249: "…the ring is 360° cos δ ≈ 266° long, ≈ 11–12 along-track beams, so uncertainties are underestimated by roughly √(120/11.4) ≈ 3.2." Update every "× 2.6" to match, and say this is a rough beam count, not a correlation-length estimate. |
| 20 | Availability of data and code (no analysis) | see §E | | |

## The paragraph for item 13: can adding offsets raise the minimum χ²?

No. At fixed per-point variances, adding free parameters can only lower (or keep) the minimum data χ², because
the old model is the new one with o = 0. Two other things changed between the two numbers. First, the variances:
in the offset fit the zero-level term is taken out of each point's σ and becomes a shared parameter. For TRIS 600
that shrinks σ by a factor 7.4 (0.0666 → 0.0090 K), so each TRIS 600 residual weighs 55 times more; TRIS 820
shrinks by 43. Residual structure that cost little at the old σ (TRIS 820 already contributes 209 of the 732.5 in the
baseline) now dominates. Second, the objective: a Gaussian prior penalty Σ(o/σ_zl)² is added (150 in config 1) and
the offsets are confined to ±10 prior widths; the TRIS 600 offset sits on that bound. With the reduced variances and
o fixed at 0 the 13-point χ²/dof is 188.9; the offsets bring it down to 11.4, as they must. So the jump from 0.65 to
11.4 measures the change of error model: the per-sample zero-level terms in the baseline absorb the misfit of a power
law, and once those terms are moved into one number per survey, a power law cannot fit TRIS 600, TRIS 820 and the
low-frequency points at the same time. (The data count is the same in both, N = 1339; k rises from 206 to 210.)

## Things that must be fixed in the paper

1. Abstract: the offset sign and wording (item 1); "none agrees within its uncertainty" holds only at 600 MHz (item 2); "Extrapolated" should be "interpolated", with extrapolation reserved for the corrections (item 3); add the with-TRIS evidence outcome (item 4).
2. §8.2, §9 and §8.5: report both evidence outcomes and qualify "wins no ring sample" (items 4, 5).
3. tex:452: −2.44 and −2.47 in the same paragraph without saying they are different fits (item 6).
4. tex:712: "4–7" → "4.1–6.7 per cent" (item 7).
5. tex:142 "five" → "twelve"; tex:197 "twelve maps for our fit" → eleven fit surveys plus the target (item 8).
6. Placeholders, the 6.4.0.x numbering and the `,MHz` typos (item 9).
7. Table 1 Maipu beam description (item 11).
8. tex:480: the moment/curvature prior sentence (item 12).
9. tex:410: explain the 0.65 → 11.4 jump as a change of error model, and note the TRIS 600 offset is at the search bound (item 13).
10. tex:617, 737, 768: the "independent of the spectral index" argument is true by construction (item 14).
11. tex:606: "3.9σ from zero" treats Haslam's shared 3 K / 10 % as independent per sample (item 17).
12. tex:249 and every "× 2.6": the independent-beam count is ≈ 11–12, so the factor is ≈ 3.2 (item 19). This changes the stated factor only, not any fitted value.

## Things that need new analysis (your decision; none run)

- Re-run Part D and Part H (and Part I) so that their CSVs hold the 13-point values the paper quotes. At present only the notebook cell outputs (D, I) or nothing (H) carry them. Part H config (1)+(3) took ~2.5 min in my scratch version; with profiles it will be longer.
- A significance for the offset with shared calibration errors, done properly (a joint fit with per-survey gain and offset nuisance parameters, as §8.6 proposes) rather than my quadrature estimate in item 17.
- 74 MHz in the RHINO comparison, if you want it quoted (step 7 re-run; needs `../rhino-beams`).
- If LAMBDA provides LWA1 uncertainty maps (item 10): decide whether to use them.
- Optionally, recompute the model-row T–T indices at tex:452 with the York errors of Eq. 9, so that all indices share one method (item 6).

## Things where the reviewer was wrong (or partly)

- Item 10: the paper says the surveys do **not** supply per-pixel uncertainties; the review reversed it.
- Item 11: code and Table 1 agree (4.6°). By the repo's record, 3.6° is the MU beam, not "3.6 × 3.6" for the 45 MHz map, and Maipu is 4.6° × 2.4°.
- Item 6: neither value is "wrong"; they come from two different fits. −2.47 is the one that matches Eq. 9.
- Item 15: no pipeline discrepancy; 0.46 K (PL) and 0.36 K (curved) are median vs mean of the same numbers.
- Item 1: Eq. 14 itself is correct; only the abstract wording is reversed. The review's "Eq. (14)" is Eq. 13.
- Item 2: the review places the claim in "Sections 3.4 and 7". §3.4.3, §8.1 and §9 already restrict it to 600 MHz; only the abstract is unqualified, and §7 does not contain it.
- Item 7: the pipeline has no 74 MHz RHINO output; the review's 60 and 80 MHz figures are right.

---

## Appendix: numbers and working

### A. Model − TRIS along the ring (item 2)

Medians and rms over 120 samples, K. "≤1σ" counts samples with \|model − TRIS\| ≤ σ_TRIS,i. Source: `step2_ring_tods/beam_matched_tods.csv` (columns `modeltris::<model>::TRIS_*`) minus `ring_tods.csv`. Median σ_TRIS: 0.0668 K (600.5), 0.4301 K (817.8).

| model | 600.5 median | 600.5 rms | ≤1σ | 817.8 median | 817.8 rms | ≤1σ |
|---|---|---|---|---|---|---|
| GSM2008 | −1.763 | 1.990 | 0 | −0.473 | 0.631 | 48 |
| GSM2008 + Carter | −1.226 | 1.373 | 0 | **−0.247** | **0.388** | **90** |
| GSM2008 + Irfan | −3.901 | 4.110 | 0 | −1.345 | 1.493 | 0 |
| GSM2016 | +2.042 | 2.001 | 0 | +3.174 | 3.114 | 0 |
| GSM2016 + Carter | +2.802 | 2.800 | 0 | +3.654 | 3.608 | 0 |
| GSM2016 + Irfan | −2.994 | 3.455 | 0 | −0.936 | 1.234 | 4 |
| GSM2016 + GINAN | +2.404 | 3.196 | 1 | +3.188 | 3.358 | 0 |
| LFSM, extended | −2.252 | 2.450 | 0 | −0.739 | 0.897 | 0 |

All match Table 3 and tex:364 (the paper's 820 MHz GSM2016 "+3.2 to +3.7 K" covers +3.17 to +3.65). Not in the paper but in the outputs: "GSM2016, Irfan refit" (median −0.18 K, rms 1.20 K, 10/120 within 1σ at 600.5 MHz) and the two "Irfan spectrum only" variants (GSM2008: −0.343 K, 68/120 at 817.8 MHz). These are pipeline-built variants, not published corrections.

### B. Significance with shared errors (item 17)

Inputs: `step6_predict_408/prediction_408.csv` (P, σ_P, Haslam, σ_H). Assumptions: (1) the statistical error of the
line comes from the residual scatter about an unweighted OLS line (rms 1.135 K), inflated by 2.6 (or 3.24) for
correlated samples; (2) Haslam's 3 K zero level and 10 % scale are each one draw for the whole ring, so they add
3 K to σ_b and 0.10·a to σ_a, with cov = 0.01·a·b; (3) TRIS 600's 0.066 K zero level is one draw, carried to 408 MHz
by the median P/T₆₀₀ = 2.6, giving 0.17 K on b; (4) linear propagation to o = −b/a. The OLS point estimate
(o = 3.47 K) differs from York's (3.80 K) because of the weighting.

| treatment | o (K) | σ_o (K) | o/σ_o |
|---|---|---|---|
| paper: York, 10 % ⊕ 3 K independent per sample | 3.801 | 0.984 | 3.86 |
| same, σ × 2.6 | 3.801 | 2.56 | 1.49 |
| same, σ × 3.24 | 3.801 | 3.19 | 1.19 |
| scatter only, formal | 3.469 | 0.273 | 12.7 |
| scatter only, × 2.6 | 3.469 | 0.710 | 4.9 |
| scatter × 2.6 + shared Haslam 3 K / 10 % + TRIS 0.17 K | 3.469 | 3.07 | 1.13 |

### C. Moment expansion (item 12)

sympy is not installed in the environment, so the expansion was done by hand and checked by finite differences:
for δβ = 0.21, C = −0.13 the numerical second Taylor coefficient of e^{δβx+Cx²} is −0.10795 = C + δβ²/2. Prior-box
scan on a 401 × 401 grid of (ω₁, ω₂) ∈ [−1, 1]². Maximum-likelihood values from
`step3_model_comparison/maxlike_per_unit_tod.csv`: ω₁ median 0.070, ω₂ median −0.098, implied C_eff median −0.052;
curved-PL C median −0.103, β median −2.653 (11 points, TRIS excluded).

### D. Fig. 9 invariance (item 14)

`moonrunes.pipeline.york(k·P, H, k·σ_P, σ_H)` for k = 0.8 and 1.25 gives a·k = 1.0169 and b = −3.8653, the same
as k = 1.

### E. Availability (item 20; nothing run)

| item | in the repo? | where / what is missing |
|---|---|---|
| Berkhuijsen 820 MHz map | **No** | `docs/DATA_SOURCES.md:90`: "not available in digital form"; no file in `res/`. |
| Monsalve et al. 2021 correction (1.076 T − 160 K) on Maipu | **Values recorded, not applied; no switch** | `src/moonrunes/sed_prototype.py:91–95` and `docs/DATA_SOURCES.md:122` use only the 1σ halves as error widths. No config option or code path applies the correction. |
| 150 MHz survey | **No** | No file in `res/`, no mention in `src/`, `configs/` or `docs/`. |
| GSM2008 and LFSM prior-mean RHINO runs | **Code yes, outputs no** | `pipeline.rhino.deconvolution_prior` (`configs/run_pipeline.yaml`; used at `pipeline.py:1121, 1137`) accepts any of the RHINO sky models. Only the GSM2016 run exists in `step7_rhino/`. A re-run needs `../rhino-beams` (outside the repo, not to be redistributed). |
| Per-ring-sector hold-out | **No** (only splits) | The RA = 200° split exists for T–T (`phil_plots/plot4b_tt_betas_ra_split.csv`) and for g, z (`robustness_check/robustness_table.csv`, six-point). The LOO in Part D leaves out points, not sectors. Nothing fits one sector and predicts another. |
| Spectral index that varies around the ring | **Partly** | Every fit already has its own β per ring sample (`step5_fit/fit_summary.csv`, `beta maxlike`). The beam-averaging test imposes a spatially varying index (`scripts/beam_averaging_blobs/`). There is no model with a smooth β(RA) fitted jointly along the ring. |

### F. Scripts

The recomputations (items 13, 17, 18, 12, 14) were run from throw-away scripts in the session scratchpad, reading
only the files named above. They are not in the repo; the formulas above are enough to repeat them.
