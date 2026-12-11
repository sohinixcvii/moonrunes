# OPTIONS_605: how to state the significance of the 408 MHz offset

Written 2026-12-08, to decide with collaborators. It sets out the options and does not recommend one.
Read-only: `main.tex` was not edited, nothing was committed, and nothing was re-run. Numbers are quoted from
`main.tex`, from `paper_outputs/pipeline/step6_predict_408/scale_offset_408.csv`, from the stored output of notebook
Part I, and from REVIEW_CHECK.md (item 17, appendix §B) and FACTOR_AUDIT.md (§3, §5). Where I did arithmetic on
those numbers it is marked **(arithmetic)**. `tex:N` is a line of the current
`../../Papers_and_reports/moonrunes_paper/main.tex`.

## 1. The current text (tex:599–605, verbatim)

> tex:599 Written as a correction to the 408\,MHz map, $T_{\mathrm{corrected}} = s\,T_{\mathrm{Haslam}} + o$ with $s = 1/a$ and $o = -b/a$, the same fit gives
> tex:601 `s = 0.983 \pm 0.037, \qquad o = +3.80 \pm 0.98\K,` (equation `eq:haslam-correction`)
> tex:604 with $s$ and $o$ anti-correlated at $\rho \approx -0.93$.
> tex:605 This fit is equivalent, to first order, to a joint fit of $s$, $o$ and every $(A, \beta)$ with the 408\,MHz map as an additional point at each ring sample. **The scale is $0.4\sigma$ from unity and the offset $3.9\sigma$ from zero.** After the correction, the 408\,MHz map minus the prediction lies between $-1.8$ and $+1.5\K$ outside $\mathrm{RA} = 255$--$345^{\circ}$, and between $-2.9$ and $+2.1\K$ inside it. **The published scale corrections are consistent with ours, but the offsets are not. The Carter scale, $1.029$, is $1.2\sigma$ above our $s$, but its offset, $+0.91\K$, is $2.9\sigma$ below our $o$.** The Irfan correction, with $s = 1$ and an offset of $-6.18\K$, removes physical sky components, whereas $o$ is a zero-level correction on the total sky, so the two are not directly comparable until placed on the same convention (Section~\ref{sec:method:conventions}, Table~\ref{tab:monopole}). The best straight line through the GINAN correction on the 408\,MHz map, $s = 1.438$ and $o = -9.50\K$, with $1.16\K$ of scatter about it, is farther still. Excluding Cygnus~A moves the fit along its error ellipse, to $s = 0.948 \pm 0.048$ and $o = +4.55 \pm 1.17\K$.

The sentences in bold are the ones in question.

**Sign convention.** The fit is $T_{\rm Haslam} = a\,T_{\rm PL} + b$ (York fit, errors on both axes; σ_H = 10 % ⊕ 3 K
per sample, σ_P = posterior std; `pipeline.py:898–908`). Equation `eq:scale-offset`, tex:572. The correction form is
$s = 1/a$, $o = -b/a$. A **negative** b (or z, as Fig. `fig:tris-anchor` and tex:412 write it) is the same thing as a
**positive** correction o.

## 2. The offset's significance under each treatment

| | treatment (exact definition) | offset (K) | σ (K) | significance | source | kind |
|---|---|---|---|---|---|---|
| a | **Formal, correction form.** York fit of Haslam on the power-law prediction, 120 samples, σ_H = √((0.1 T)² + 3²) at every sample, independent (diagonal); o = −b/a with σ_o propagated using the York cov(a, b) = −x̄_adj σ_a² (x̄_adj = 28.15 K) | o = +3.801 | 0.984 | **3.86σ** (printed "3.9σ", tex:605) | a, b, σ_a, σ_b from `step6_predict_408/scale_offset_408.csv` row 1 (pipeline); propagation as REVIEW_CHECK item 17 / item 18, reproduced (arithmetic) | pipeline + arithmetic |
| a′ | **Formal, intercept form.** Same fit, the intercept b itself | b = −3.865 | 1.138 | **3.40σ** (arithmetic) | same CSV row, directly | pipeline |
| a″ | Formal, Cygnus A ± 25° excluded (103 samples), correction form | o = +4.55 | 1.17 | 3.89σ (arithmetic) | tex:605 | paper text |
| b1 | (a) ÷ 2.6, the old correlated-sample factor | +3.801 | 2.56 | 1.49σ | REVIEW_CHECK §B row 2 | rescaling |
| b2 | (a) ÷ 3.24, √(120/11.4), FACTOR_AUDIT §1 | +3.801 | 3.19 | **1.19σ** | REVIEW_CHECK §B row 3; FACTOR_AUDIT §3 | rescaling |
| b3 | (a′) ÷ 3.24 | −3.865 | — | 1.05σ (arithmetic) | — | rescaling |
| c1 | **Shared calibration errors.** Statistical part from the residual scatter about an *unweighted OLS* line (rms 1.135 K) ×2.6; Haslam 3 K zero level and 10 % scale counted **once** for the ring (3 K on σ_b, 0.10·a on σ_a, cov 0.01·a·b); TRIS 600's 0.066 K zero level once, carried to 408 MHz (0.17 K on b); linear propagation to o | +3.469 | 3.07 | **1.13σ** | REVIEW_CHECK item 17 and §B row 6 (throw-away script, not in repo) | estimate, not pipeline |
| c2 | as c1, statistical part not scaled | +3.469 | — | 1.16σ | REVIEW_CHECK item 17 text only (σ not given) | estimate |
| c3 | as c1, statistical part ×3.24 | +3.469 | — | 1.11σ | REVIEW_CHECK item 17 text only (σ not given) | estimate |
| d1 | **Measurement scatter only**, no Haslam calibration budget: OLS line, σ from residual scatter | +3.469 | 0.273 | 12.7σ | REVIEW_CHECK §B row 4 | estimate |
| d2 | d1 ×2.6 | +3.469 | 0.710 | 4.9σ | REVIEW_CHECK §B row 5 | estimate + rescaling |
| d3 | d1 ×3.24 | +3.469 | — | 3.9σ | REVIEW_CHECK item 17 text only | estimate + rescaling |

**What comes from the pipeline and what does not.** Only (a′) is read directly from a pipeline output. (a) is
that output plus a standard propagation; the paper prints it as Eq. `eq:haslam-correction`. (a″) is printed in the
paper. (b) is division by a rough beam-count factor. (c) and (d) are quadrature estimates from a throw-away script
described in REVIEW_CHECK; they are **not in any notebook or output in the repo**. Under the project's provenance
rule, any of them printed in the paper would first need a notebook cell. REVIEW_CHECK itself says a proper answer is
a joint fit with per-survey gain and offset nuisance parameters (its "needs new analysis" list; also paper §8.6,
tex:754).

**Inconsistencies to be aware of:**

1. **o versus b.** In the same fit, o is 3.86σ from zero and b is 3.40σ. They differ because propagating to
   o = −b/a uses the strong a–b anti-correlation (ρ(a, b) = −0.947, REVIEW_CHECK item 18). The paper quotes o. Both
   are "the offset" in plain words.
2. **The point estimate.** (a) and (b) use the York estimate o = 3.80 K. (c) and (d) use an OLS estimate, o = 3.47 K.
   The difference comes from the weighting (REVIEW_CHECK §B).
3. **"3.9σ" means two things.** (a), the formal value with Haslam's errors treated as independent, and (d3), the
   scatter-only value after the ×3.24 factor, both round to 3.9σ. They answer different questions.
4. **Why (a) and (d) differ so much.** The York fit has χ²/ν = 0.063 (CSV), so its σ is set almost entirely by the
   assumed Haslam errors (10 % ⊕ 3 K per sample), not by the scatter of the data. The √(χ²/ν) inflation in `york`
   is not triggered.
5. **(b) and (c) agree** (1.19σ and 1.11–1.16σ), but by different routes. (b) rescales treatment (a) and keeps
   Haslam's 3 K per sample. (c) counts Haslam's errors once. That they agree is a coincidence of these inputs, not
   a check of one against the other.

**Carter comparison under the same treatments** (our σ only; the paper's comparison does not include an
uncertainty on Carter's numbers):

| | scale: (1.029 − s)/σ_s | offset: (o − 0.91)/σ_o |
|---|---|---|
| formal (a), as printed | 1.2σ (1.23, arithmetic) | 2.9σ (2.94, arithmetic) |
| ÷ 3.24 | 0.38σ | **0.91σ** |
| shared (c) | not given in REVIEW_CHECK | not given in REVIEW_CHECK |

With the factor, the Carter offset is 0.9σ from ours, so "the offsets are not [consistent]" cannot stay for Carter.
Separately from the significance question: of the three published corrections only Carter's has a scale near unity
(Irfan s = 1 by construction; GINAN's best line has s = 1.438, "farther still"). So "the published scale corrections
are consistent with ours" in practice refers to Carter's alone.

## 3. What can still be defended

1. **The sign of the offset is the same in every variant run.**
   - In the 45 combinations of Part I's robustness table (stored output of
     `notebooks/tests_analysis/Part_I_…ipynb` cell 9, 13-point set), z ranges from −4.22 to −8.50 K: power-law rows
     −4.22 to −7.63 K, curved rows −4.74 to −8.50 K.
   - The paper states this at tex:412 ("$z$ between $-4.2$ and $-8.5\K$ … the offset is negative in every case") and
     at tex:734. The whole-ring baseline is b = −3.87 K.
   - In the correction convention these are all positive o.
   - The shared-error estimate (c) also gives a positive o (+3.47 K).
   - *Limits:* the variants change the survey subset, the mask, the half of the ring and the spectral model. They all
     use the same 408 MHz map, the same TRIS anchor and the same beam, so they are not independent trials. They show
     the sign is robust to analysis choices, not to an error in the map's own zero level.
   - tex:412 says the 45 include "two with the zero levels fitted". The two zero-level-fitted values quoted at tex:410
     (−5.41 and −7.12 K) are inside the range. I did not check that they are among Part I's 45 rows.
2. **The offset is not significant once correlated samples are counted.** It is about 1.2σ under the rough
   beam-count rescaling (b2) and about 1.1–1.2σ under the shared-error estimate (c).
   - *Limits:* both are approximate. (b) is a rough beam count, not a correlation length (FACTOR_AUDIT §1). (c) is a
     quadrature estimate, not a joint fit. Neither shows that the offset is zero. They show that, with these error
     models, the data do not exclude zero.
3. **The offset's size, about 3.8 K, is comparable to the 408 MHz map's published 3 K zero-level uncertainty.** This
   uses the same 3 K the fit assumes (tex:206; `PUBLISHED_ERRORS`). It is close to, not within, ±3 K.
4. **The map is offset from the prediction by more than the measurement scatter.** This holds only under treatment
   (d): 3.9–4.9σ after the correlated-sample factor. These are REVIEW_CHECK estimates with no notebook provenance,
   and they leave out the map's own calibration budget. They answer "is the map displaced from our prediction?",
   not "is the displacement beyond the map's stated uncertainty?".
5. **The Carter correction moves the map in the same direction as ours, by about a quarter of the amount.** This
   compares magnitudes: 0.91/3.80 = 0.24 (arithmetic), and tex:610 already says it. It makes no significance claim.

**Not defensible as written:**

- "the offset $3.9\sigma$ from zero" with no qualification, because it treats the map's shared 3 K / 10 % as
  independent at each sample and ignores the correlated samples;
- "the offsets are not [consistent]" for Carter (0.9σ with the factor).

## 4. Alternative replacements for the bold sentences at tex:605

The other sentences of tex:605 are unchanged in every option. Each option replaces both bold passages.

### Option A: most conservative

```latex
The scale is $0.4\sigma$ from unity and the offset $3.9\sigma$ from zero with the formal errors, which treat the
408\,MHz map's 10 per cent and $3\K$ calibration errors as independent at every sample; with the correlated-sample
factor of $\sim 3.2$ (Section~\ref{sec:method:conventions}) the offset is $\approx 1.2\sigma$ from zero, so it is not
significant, and its size is comparable to the map's published $3\K$ zero-level uncertainty.
```
…(After the correction … unchanged)…
```latex
Our correction is consistent with that of \citet{carter2025}: the Carter scale, $1.029$, and offset, $+0.91\K$, are
$1.2\sigma$ and $2.9\sigma$ from our $s$ and $o$ with the formal errors, and $\approx 0.4\sigma$ and $0.9\sigma$ with
the correlated-sample factor.
```
- **Claims:** the offset is not significant; its size is comparable to the published zero-level uncertainty; Carter
  is consistent with ours.
- **Avoids:** any claim that an offset is detected; the shared-error and scatter-only estimates (no repo provenance
  needed); "the published scale corrections" in the plural.
- **Uses only:** (a), (b2) and printed values.

### Option B: middle

```latex
The scale is $0.4\sigma$ from unity and the offset $3.9\sigma$ from zero with the formal errors, or $\approx 1.2\sigma$
once the correlated-sample factor of $\sim 3.2$ is applied (Section~\ref{sec:method:conventions}); on its own the
offset is therefore not significant, although it has the same sign in every variant of the fit
(Section~\ref{sec:method:tests}).
```
…(After the correction … unchanged)…
```latex
The Carter scale, $1.029$, and offset, $+0.91\K$, are $1.2\sigma$ and $2.9\sigma$ from our $s$ and $o$ with the formal
errors, and $\approx 0.4\sigma$ and $0.9\sigma$ with the factor: the Carter correction moves the map in the same
direction as ours, by about a quarter of the amount.
```
- **Claims:** not significant on its own; the sign is robust across analysis variants; Carter goes the same way and is
  smaller.
- **Avoids:** "consistent" or "inconsistent" for Carter, leaving the reader to read 0.9σ; the shared-error and
  scatter-only estimates.
- **Risk:** "the same sign in every variant" can read as extra evidence. The variants are not independent (§3, item 1).
- **Uses only:** (a), (b2), tex:412, and printed values.

### Option C: strongest wording the numbers support

```latex
The scale is $0.4\sigma$ from unity. Measured against the scatter of the map about the prediction alone, the offset
is $\approx 4\sigma$ from zero after the correlated-sample factor of $\sim 3.2$
(Section~\ref{sec:method:conventions}): the map is displaced from the prediction by more than the measurement noise.
Whether that displacement exceeds the map's own calibration uncertainty is a different question: counting the map's
10 per cent and $3\K$ calibration errors once for the whole ring, or applying the same factor to the formal
$3.9\sigma$, gives $\approx 1.1$--$1.2\sigma$, so the offset is comparable to the published $3\K$ zero level.
```
…(After the correction … unchanged)…
```latex
The Carter offset, $+0.91\K$, is in the same direction as ours but about a quarter of its size; with the
correlated-sample factor it is $\approx 0.9\sigma$ from our $o$, and the Carter scale $\approx 0.4\sigma$ from our
$s$ ($2.9\sigma$ and $1.2\sigma$ with the formal errors).
```
- **Claims:** the map is displaced from the prediction beyond measurement noise; that displacement is not beyond the
  map's published calibration uncertainty; Carter goes the same way and is smaller.
- **Avoids:** claiming the map's zero level is wrong beyond its quoted error.
- **Needs before it can be printed:**
  - The "≈ 4σ" (d3) and "1.1–1.2σ" (c) come only from REVIEW_CHECK's throw-away script. They would need a notebook
    cell, i.e. a re-run, which is your decision.
  - (c) and (d) use the OLS point estimate (3.47 K), not the 3.80 K in Eq. `eq:haslam-correction`. That would need
    saying.
  - "≈ 4σ" here is d3 (3.9σ) and must not be confused with the formal 3.9σ of (a).

## 5. Other places that rely on the offset being real or significant

None of these states a σ, but each presents the offset as a result. If Option A is chosen, most would need softer
wording, and some would need it under B.

| tex | where | text (short) | what it relies on |
|---|---|---|---|
| 87 | title | "A recalibration of the Haslam map along the TRIS ring" | that a correction is warranted |
| 108 | abstract | "…to recalibrate the 408\,MHz map"; "lies 3.9\,K below it …; as a correction it needs $+3.8$\,K …, and this offset is positive in every variant of the analysis" | offset presented as a finding; sign robustness |
| 410 | §3.5 | "The offset of the 408\,MHz map stays negative, and becomes larger, when the zero levels are fitted." | sign |
| 412 | §3.5 | "…the scale is consistent with unity and the offset is negative in every case." | sign (defensible, §3 item 1) |
| 574 | §6.2 | "a scale consistent with unity, and an offset $3.9\K$ below zero" | size |
| 610 | §6.3 | "The 408\,MHz map disagrees with the spectral prediction mainly through its offset … Read as a correction, the map needs $\sim 4\K$ added … Carter's moves the map in the right direction but by a quarter of the amount" | that the offset is the main disagreement |
| 616 | §6.3 | "Its negative offset is found with or without TRIS…" | sign |
| 731 | §8.3 heading | "The calibration of the 408\,MHz map" | — |
| 734 | §8.3 | "differs from the spectral prediction mainly by an offset … As a correction, the map needs $s = 0.983 \pm 0.037$ and $o = +3.80 \pm 0.98\K$." | offset as the result |
| 735 | §8.3 | "Carter's moves the map in the right direction by about a quarter of this" | size |
| 737 | §8.3 | "a whole-sky offset of $+3.8\K$ is an average along this ring rather than a property of the map" | already a caveat |
| 744 | §8.4 | "stays $\sim 4\K$ at 70\,MHz … grows … to $\sim 300\K$" | uses the offset's size for RHINO |
| 766 | §9 | "an offset of $-3.9\K$, negative in every test we made; as a correction it needs $o = +3.80 \pm 0.98\K$" | offset as the result |
| 770 | §9 | "The calibration of the 408\,MHz map that these results imply is an offset, not a scale" | that a calibration is implied |

The grep for "significant", "detect" and "requires a correction" found no other uses in the abstract, discussion or
conclusions.
