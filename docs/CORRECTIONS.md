# The Carter, Irfan and GINAN corrections

How the pipeline applies three published corrections to the sky models (GSM2008, GSM2016, and Haslam at 408 MHz),
and how each corrected model is carried to the frequencies we compare at: the TRIS bands (600.5 and 817.8 MHz,
step 2) and the RHINO band (60–80 MHz, step 7).

Written 2026-12-08 from the code at commit `e3288df`. Line numbers were re-checked the same day against the working
tree, which has uncommitted changes in `src/moonrunes/pipeline.py` (`york` also returns `cov_ab`),
`configs/run_pipeline.yaml` (`predict_408.exclude_cygnus`) and `notebooks/10_paper_plots.ipynb`; none of them touches
the corrections. **The code is the reference.** If this page and the code disagree, the code
is right and this page needs fixing.

- Code: `src/moonrunes/pipeline.py`: `_sky_model_maps_408` (line 335), `_sky_model_maps_tris` (line 369),
  `irfan_scaling` (line 253), `irfan_split` (line 279), and step 7's sky-model generators (lines 1069–1086).
- Settings: `configs/run_pipeline.yaml`, `pipeline.sky_models` (lines 292–314).
- Bibliography keys below are those in the paper's `refs.bib`.

---

## 0. Conventions

All maps are **Rayleigh–Jeans brightness temperatures in K with the CMB monopole removed** (`sky_maps.rj_excess`).
The CMB removed at frequency $\nu$ is the RJ temperature of a $T_0 = 2.72548$ K blackbody
(`sky_maps.cmb_rj_k`, `sky_maps.py:317–329`):

$$
T_{\rm CMB,RJ}(\nu) = T_0\,\frac{x}{e^{x}-1},\qquad x = \frac{h\nu}{k_B T_0},
\qquad T_{\rm CMB,RJ}(408\ {\rm MHz}) = 2.7157\ {\rm K}.
$$

Notation used below:

| Symbol | Meaning |
|---|---|
| $p$ | a HEALPix pixel (Galactic frame for the GSMs) |
| $T_{\rm base}(p,\nu)$ | the uncorrected model: GSM2008 or GSM2016 from `pygdsm`, `include_cmb=False`, RJ |
| $T_{\rm H}(p)$ | the Haslam 408 MHz map, CMB removed |
| $\nu_{408}$ | 408 MHz, where Carter and Irfan define their corrections |

**Why corrections need "carrying".** Carter and Irfan define their corrections at 408 MHz only. GINAN is defined
only for 60–350 MHz. The TRIS bands are outside both, so each corrected map has to be extrapolated in frequency
with some spectrum. The choice of spectrum is part of the method, and differs between the three corrections
(§4).

After the corrections are applied, every map goes through the same beam and ring sampling (step 2:
`tris_cuts` beam, 120 ring samples, coverage ≥ 0.5; step 7: also the RHINO beam). That part is described in
`docs/PIPELINE.md` and is not repeated here.

---

## 1. Carter correction (Carter et al. 2025, `carter2025`)

### In plain English
Carter et al. recalibrated the 408 MHz Haslam map against EDGES. They found that it needs a small gain
correction (×1.029, about 3% brighter) and a small positive zero-level offset (+0.91 K). We apply that one
whole-sky linear fix to the 408 MHz map of each model. To get to another frequency, we assume the corrected map
follows the **uncorrected base model's own spectrum**, pixel by pixel. In effect, the model's own frequency
dependence is kept and its 408 MHz level is rescaled.

### The maths
At 408 MHz (`pipeline.py:356` for Haslam, `:386, :388` for the GSMs):

$$
T^{\rm Carter}(p,\nu_{408}) = a\,T(p,\nu_{408}) + b,\qquad a = 1.029,\quad b = 0.91\ {\rm K},
$$

applied to the CMB-removed map $T = T_{\rm H}$ or $T_{\rm base}$.

The values are from Carter et al. 2025, Eq. 2 ($T_{\rm cal} = aT + b$, on CMB-subtracted maps) and Table 2
($a_{408} = 1.029 \pm 0.003$, $b_{408} = +0.91 \pm 0.05$ K). This attribution is the one written in
`notebooks/tests_analysis/Part_B_…ipynb` (the `HASLAM_CORRECTIONS` cell); I have not checked it against the
paper.

At any other frequency (`pipeline.py:402–407` for step 2, `:1081–1082` for step 7):

$$
T^{\rm Carter}(p,\nu) = T^{\rm Carter}(p,\nu_{408})\,\frac{T_{\rm base}(p,\nu)}{T_{\rm base}(p,\nu_{408})}
= a\,T_{\rm base}(p,\nu) + b\,\frac{T_{\rm base}(p,\nu)}{T_{\rm base}(p,\nu_{408})}.
$$

So the gain $a$ is the same at every frequency, and the offset $b$ is scaled by the base model's own per-pixel
spectral ratio. At 600–820 MHz that ratio is less than 1, so the offset shrinks. At 60–80 MHz it is much greater
than 1, so the offset grows.

### Where it is used
| Model name | Frequencies |
|---|---|
| `Haslam, Carter correction` | 408 MHz only (steps 2 and 6) |
| `GSM2008, Carter correction` | 408 MHz, the TRIS bands (step 2), 60–80 MHz (step 7) |
| `GSM2016, Carter correction` | 408 MHz and the TRIS bands (step 2); not in step 7 |

### Caveats
- The uncertainties on $a$ and $b$ are not propagated: the pipeline uses the central values only.
- Only the 408 MHz row of Carter's Table 2 is used. I have not checked whether Carter et al. give $a,b$ at other
  frequencies that could be used directly instead of carrying.

---

## 2. Irfan correction (Irfan & Puglisi 2025, `irfan2025`)

### In plain English
Irfan & Puglisi argue that the 408 MHz map contains a uniform 8.9 K that is not Galactic synchrotron: the CMB plus an
extragalactic radio background plus a 21 cm contribution (8.9 ± 1.3 K, as quoted in Part B). Their synchrotron
map is therefore Haslam minus 8.9 K. Our maps already have the CMB removed, so we subtract only what is left:
8.9 K minus the CMB, which is 6.184 K.

To get to other frequencies, we do **not** use the base model's spectrum. We use Irfan & Puglisi's own
synchrotron spectrum: a curved power law with a spectral index map $\beta_s$ and a curvature map $c_s$, both
pivoted at 45 MHz. This has been the method since 2026-11-17 (`CHANGELOG.md`). Before that, the correction was
carried with the base model's spectrum.

### The maths
At 408 MHz (`pipeline.py:357, :387, :389`):

$$
T^{\rm Irfan}(p,\nu_{408}) = T(p,\nu_{408}) - \big[T_{\rm mono} - T_{\rm CMB,RJ}(\nu_{408})\big],
\qquad T_{\rm mono} = 8.9\ {\rm K},
$$

so the offset subtracted from our CMB-removed maps is $8.9 - 2.7157 = 6.184$ K. This is Irfan & Puglisi's
$T_{\rm sync} = T_{\rm tot} - 8.9$ K (their eq. 6, as cited in `pipeline.py` and `DATA_SOURCES.md`), rewritten for
a map from which $T_{\rm CMB,RJ}$ has already been removed.

At any other frequency (`irfan_scaling`, `pipeline.py:253–269`), we use their synchrotron model (their eqs. 1, 2
and 11, as cited in the code):

$$
T(p,\nu) = T(p,\nu_0)\left(\frac{\nu}{\nu_0}\right)^{\beta_s(p) + c_s(p)\ln(\nu/\nu_0)},\qquad \nu_0 = 45\ {\rm MHz},
$$

so the per-pixel scaling from 408 MHz is

$$
S(p,\nu) \equiv \frac{T(p,\nu)}{T(p,\nu_{408})}
= \exp\!\Big\{\beta_s(p)\,[y(\nu) - y(\nu_{408})] + c_s(p)\,[y(\nu)^2 - y(\nu_{408})^2]\Big\},
\qquad y(\nu) = \ln(\nu/\nu_0),
$$

and

$$
T^{\rm Irfan}(p,\nu) = T^{\rm Irfan}(p,\nu_{408})\,S(p,\nu)
= T_{\rm base}(p,\nu_{408})\,S(p,\nu) - 6.184\ {\rm K}\times S(p,\nu).
$$

$\beta_s$ and $c_s$ come from Irfan & Puglisi's released maps, `external/irfan_puglisi_2025/final_beta_1deg.npy`
and `final_cs_1deg.npy` (HEALPix nside 256, 1°). They are regridded to the model's nside with `hp.ud_grade`.
The paper does not state the maps' frame and ordering; the repo determined them from the data as Galactic and RING
(`DATA_SOURCES.md`).

### Splitting the correction (diagnostic)
Off 408 MHz, the Irfan-corrected model differs from the base model in two ways: it subtracts the offset, and it
uses a different spectrum. `irfan_split` (`pipeline.py:279`) separates the two using a third model,
"`<base>, Irfan spectrum only`" $= T_{\rm base}(p,\nu_{408})\,S(p,\nu)$:

$$
\underbrace{T^{\rm Irfan} - T_{\rm base}}_{\rm total}
= \underbrace{T^{\rm Irfan} - T_{\rm base}(\nu_{408})S}_{\text{offset part} \;=\; -6.184\,{\rm K}\,\times\, S}
+ \underbrace{T_{\rm base}(\nu_{408})S - T_{\rm base}}_{\rm spectrum\ part}.
$$

Step 2 writes this split along the ring to `irfan_split_tris.csv`, and checks that the parts add up and that the
offset part equals $-6.184$ K × the beam-averaged $S$.

### Where it is used
| Model name | Frequencies |
|---|---|
| `Haslam, Irfan correction` | 408 MHz only |
| `GSM2008, Irfan correction` | 408 MHz, the TRIS bands, 60–80 MHz (step 7) |
| `GSM2016, Irfan correction` | 408 MHz and the TRIS bands; not in step 7 |
| `<base>, Irfan spectrum only` | diagnostic only, left out of the rankings |

**Related but different: "GSM2016, Irfan refit"** (`src/moonrunes/gsm16_refit.py`). This is not a correction to
the GSM2016 map. The synchrotron weight at GSM2016's 408 MHz anchor is re-solved by least squares against the
Irfan-corrected Haslam map on $|b| > 20^\circ$; everything else in GSM2016 is kept. It is identical to GSM2016 at
and below 150 MHz. See `docs/PIPELINE.md`, step 2.

### Caveats
- Irfan & Puglisi's full model also includes a free-free template. We add only the synchrotron spectrum
  (`QUICKSTART.md`, open item 9).
- We take the 8.9 K to include the CMB as the RJ value at 408 MHz. The repo does not record whether Irfan &
  Puglisi define it in RJ or thermodynamic units.
- The ±1.3 K uncertainty on the 8.9 K is not propagated.
- The maps' licence: see §6.

---

## 3. GINAN correction (McKay et al. 2025, `mckay2025`)

### In plain English
McKay et al. measured the absolute sky brightness with the GINAN receiver at 60–350 MHz. They found that GSM2016
needs two fixes that depend on frequency but are the same across the sky: subtract an offset (more than 100 K
below 100 MHz), then multiply by a gain (about 1.2 below 200 MHz, rising to about 1.5 at 350 MHz). `pygdsm`
implements this. We call that function at a chosen frequency and apply the result to GSM2016.

The correction is valid only from 60 to 350 MHz. **Step 2** (408 MHz and TRIS) therefore builds it at the top of
the valid range, 350 MHz, and carries it upward with GSM2016's own per-pixel spectrum. **Step 7** (RHINO,
60–80 MHz) is inside the valid range, so there it is built directly at each frequency.

### The maths
The correction polynomials (`pygdsm.mckay25.generate_mckay25_correction`, pygdsm 1.7.1), in $x = \log_{10}(\nu / 145\ {\rm MHz})$:

$$
T_{\rm off}(\nu) = \sum_{n=0}^{7} o_n\,x^n,\qquad F(\nu) = \sum_{n=0}^{5} s_n\,x^n,
$$

with

- $o_n$ = (10.0086158, −9.03925211, 1523.27697, −7270.93946, −7492.34793, 68896.0788, 8619.02374, −198752.637) K
- $s_n$ = (1.19851, −0.108045, 1.65211, 2.86844, −4.04712, 7.41508)

At 350 MHz these give $T_{\rm off} = 15.088$ K and $F = 1.53396$. At 60 MHz they give 183.90 K and 1.1725; at
80 MHz, 144.50 K and 1.2607.

pygdsm applies the correction to GSM2016 **with the CMB included**, in its `TCMB` data unit, and then removes a
CMB of 2.725 K (`pygdsm.gsm16.T`). The pipeline does the same (`pipeline.py:349–352, :361–362` and `:1072–1076`):

$$
T^{\rm GINAN}(p,\nu) = \big[T_{16}^{\rm TCMB,+CMB}(p,\nu) - T_{\rm off}(\nu)\big]\,F(\nu) - 2.725\ {\rm K},
\qquad 60 \le \nu \le 350\ {\rm MHz}.
$$

Since $T_{16}^{\rm TCMB,+CMB} \approx T_{16} + 2.725$ K, this is approximately $F\,T_{16} + [F\,(2.725 - T_{\rm off}) - 2.725]$.
At 350 MHz that is about $1.534\,T_{16} - 21.7$ K, so GINAN is mainly a **gain** of 1.53 on GSM2016.

**Step 2 (408 MHz and TRIS):** built at $\nu_G = 350$ MHz (`ginan_freq_mhz`), then carried with GSM2016's per-pixel
ratio (`pipeline.py:361–362`, `:390`, `:402–407`):

$$
T^{\rm GINAN}(p,\nu) = T^{\rm GINAN}(p,\nu_G)\,\frac{T_{16}(p,\nu)}{T_{16}(p,\nu_G)},\qquad \nu \in \{408, 600.5, 817.8\}\ {\rm MHz}.
$$

**Step 7 (RHINO, 60–80 MHz):** the step-7 model is evaluated directly at each $\nu$, with no carrying
(`pipeline.py:1072–1076`).

### Where it is used
| Model name | Frequencies |
|---|---|
| `GSM2016, GINAN correction` | 408 MHz and the TRIS bands (step 2, carried from 350 MHz); 60–80 MHz (step 7, built at each frequency) |

### Caveats
- **Coefficient version.** pygdsm's docstring cites arXiv:2509.11846**v3**. `v1_sign/REPORT_v1sign.md` says that
  the sign of $o_4$ ($-7492.35$) matches arXiv v4 and pygdsm 1.7.1, and that v1 had $+7492.35$, which makes the
  corrected model negative above 350 MHz. I have not checked the coefficients against the published *Nature
  Astronomy* version.
- **CMB constant: why 2.725 K and not $T_{\rm CMB,RJ}(350\ {\rm MHz}) = 2.7171$ K.** Inside pygdsm the subtraction is
  self-consistent. `GlobalSkyModel16.generate` (pygdsm 1.7.1) with `include_cmb=True` adds the CMB in MJy sr$^{-1}$
  as `K_CMB2MJysr(2.725, ν)`, i.e. $2.725\ {\rm K} \times dB_\nu/dT$ (a linearised CMB, `pygdsm.gsm16.T = 2.725`).
  With `data_unit="TCMB"` it then divides by `K_CMB2MJysr(1, ν)`, so the added CMB is **exactly 2.725 K at every
  frequency** in that unit. Subtracting 2.725 K removes exactly what was added; subtracting 2.7171 K would leave
  7.9 mK of it in the map. The 2.7171 K is a different quantity: the RJ brightness of a full Planck blackbody,
  $T_0\,x/(e^x-1)$ with $T_0 = 2.72548$ K (`sky_maps.cmb_rj_k`), the convention used everywhere else in the
  pipeline. The two definitions of "the CMB", both expressed in RJ:

  | ν | pygdsm's CMB in RJ, $2.725\ {\rm K} \times x^2e^x/(e^x-1)^2$ | blackbody RJ, $T_0\,x/(e^x-1)$ | difference |
  |---|---|---|---|
  | 60 MHz | 2.72500 K | 2.72404 K | +1.0 mK |
  | 80 MHz | 2.72500 K | 2.72356 K | +1.4 mK |
  | 350 MHz | 2.72499 K | 2.71709 K | +7.9 mK |

  Three effects remain, in increasing size (computed 2026-12-08 with pygdsm 1.7.1's own conversion functions):
  1. **Unit of the result.** The GINAN map is in pygdsm's `TCMB` unit (differential thermodynamic), but the pipeline
     uses it as RJ (step 2 also multiplies it by the RJ ratio $T_{16}(\nu)/T_{16}(\nu_G)$). The conversion factor
     $x^2e^x/(e^x-1)^2$ differs from 1 by $9\times10^{-8}$ at 60 MHz and $3.2\times10^{-6}$ at 350 MHz: about 0.1 mK
     on a ~50 K sky. Negligible.
  2. **CMB definition.** The difference in the table: at most 7.9 mK (350 MHz). That is ~12 % of TRIS's 0.067 K
     uncertainty at 600.5 MHz, against a GINAN disagreement with TRIS and with the 408 MHz prediction of ~16 K
     (paper Table `tab:scale-offset`, $b = -16.1$ K). It changes no conclusion.
  3. **CMB left in by the correction itself.** The correction multiplies the sky *including* the CMB by $F$ and then
     removes the CMB once, so $(F-1)\times 2.725$ K of CMB-derived brightness stays in the map: 0.470 K at 60 MHz,
     0.710 K at 80 MHz and 1.455 K at 350 MHz (then carried to 408 MHz and the TRIS bands with GSM2016's spectrum in
     step 2). This is what pygdsm implements; its code says the correction "must be applied with CMB included". The
     repo does not record McKay et al.'s own CMB convention, and this has not been checked against their paper, so
     whether this term is intended is open.
- **Anchor frequency (to be confirmed).** 350 MHz is the top of the valid range, where $F$ is largest. Anchoring at
  300 MHz ($F = 1.40$) would reduce the bumps where the ring crosses the Galactic plane by about a quarter
  (multiplicative term only; offset not recomputed). This is open item 10 in `QUICKSTART.md` and "(to be
  confirmed)" in the paper.
- The two steps build GINAN differently (carried in step 2, built directly in step 7). This follows from the
  validity range, but no document records it as a decision.

---

## 4. Summary

| | Carter | Irfan | GINAN |
|---|---|---|---|
| Source | Carter et al. 2025 (B-GSM) | Irfan & Puglisi 2025 | McKay et al. 2025 |
| Defined at | 408 MHz | 408 MHz | 60–350 MHz (every frequency) |
| Applied to | Haslam, GSM2008, GSM2016 | Haslam, GSM2008, GSM2016 | GSM2016 only |
| Form | $1.029\,T + 0.91$ K | $T - 6.184$ K (8.9 K incl. CMB) | $[T^{+\rm CMB} - T_{\rm off}]F - 2.725$ K |
| Carried to TRIS with | the base model's spectrum | Irfan & Puglisi's $\beta_s, c_s$ | GSM2016's spectrum, from 350 MHz |
| At 60–80 MHz (step 7) | GSM2008 only, the base model's spectrum | GSM2008 only, Irfan & Puglisi's $\beta_s, c_s$ | built at each frequency |
| Config keys | `carter.scale`, `carter.offset_k` | `irfan_monopole_k`, `irfan_nu0_mhz`, `irfan_beta_map`, `irfan_cs_map` | `ginan_freq_mhz` |
| Uncertainty propagated | no | no | no |

## 5. Products and paper items that depend on these

- Step 2: `beam_matched_tods.npz` (`model408::…`, `modeltris::…`), `sky_tods.npz`, `irfan_split_tris.csv`,
  `gsm16_irfan_refit.npz`. Step 6 reads `sky_tods.npz`. Step 7: `rhino_tods_*.csv`, `rhino_summary.csv`,
  `rhino_checks.csv`, `cache/rhino_sky_models.npz`. The cache key includes the Carter and Irfan settings but not
  the GINAN coefficients.
- Paper figures (`main.tex`): `fig4_method_models_vs_tris_tods`, `fig8_skymodel_models_vs_prediction_408`,
  `fig10_rhino_tods_rhino_beam`. Not a paper figure: `fig1_haslam_vs_power_law_tt` (Haslam + Carter/Irfan), a
  tests_analysis Part F / Part G output in `test_outputs/` (`docs/PLOT_INDEX.md:110, 118`). I
  have not mapped which quoted numbers and tables in the paper depend on them.

## 6. Open points (not resolved here)

1. **Licence of Irfan & Puglisi's maps.** `DATA_SOURCES.md` says "not cleared with the authors; do not
   redistribute". The Part J notebook (markdown cell on Irfan & Puglisi's β) says "Zenodo record 19153811,
   CC-BY 4.0". These contradict each other, and I have not checked which is right.
2. **Equation numbers** (Carter Eq. 2 and Table 2; Irfan & Puglisi eqs. 1, 2, 6, 11) are copied from the
   repo's code and notebooks. I have not checked them against the papers.
3. **GINAN anchor frequency** (§3): to be confirmed.
4. **Duplicated constants** (not merged):
   - 1.029, 0.91 and 8.9 appear in `configs/run_pipeline.yaml:294–295` and again in Part B's notebook cell
     (`HASLAM_CORRECTIONS`, `IRFAN_MONOPOLE_K`).
   - The CMB temperature is $T_0 = 2.72548$ K in `sky_maps.py:317` and 2.725 K in pygdsm (used only for GINAN). The
     two are also different *definitions* (blackbody RJ vs pygdsm's linearised `TCMB`); see §3, Caveats, "CMB
     constant". Not merged: GINAN must subtract pygdsm's own 2.725 K.

## References

Entries as in the paper's `refs.bib`:

- **carter2025**: Carter G., Handley W., Ashdown M., Razavi-Ghods N., 2025, *The Bayesian Global Sky Model (B-GSM):
  A Calibrated Low Frequency Sky Model for EoR Applications*, arXiv:2504.04503, doi:10.48550/arXiv.2504.04503.
- **irfan2025**: Irfan M. O., Puglisi G., 2026, *Measuring the diffuse Galactic synchrotron spectral index and
  curvature between 45 and 2300 MHz*, MNRAS 548(1), stag517, doi:10.1093/mnras/stag517 (arXiv:2512.08522).
- **mckay2025**: McKay L., Subrahmanyan R., Chippendale A. P., Bolli P., Kyriakou G., Dunning A., Ekers R., 2026,
  *Precise measurement of the absolute sky brightness at 60–350 MHz*, Nature Astronomy 10(9), 1398–1410,
  doi:10.1038/s41550-026-02888-5 (arXiv:2509.11846).
- Base models: GSM2008, de Oliveira-Costa et al. 2008, MNRAS 388, 247 (`deoliveiracosta2008`); GSM2016, Zheng et
  al. 2017, MNRAS 464, 3486 (`zheng2017`); both through `pygdsm` 1.7.1.
