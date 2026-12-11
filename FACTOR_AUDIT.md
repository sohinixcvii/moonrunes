# FACTOR_AUDIT: the correlated-sample factor (2.6 → 3.2)

Written 2026-12-07, for REVIEW_CHECK item 19 (and the spectral-index point, item 14).
**Paper:** `../../Papers_and_reports/moonrunes_paper/main.tex`. Line numbers below (`tex:N`) are for the current,
edited file. They are one lower than the 26 Nov numbers in REVIEW_CHECK.md, e.g. tex:250 → 249, 752 → 749.
Nothing was committed, no notebook or pipeline step was re-run, and no file in this repo other than this one was
changed.

## 1. Derivation

Inputs, all as stated in the paper:

| quantity | value | where in the paper |
|---|---|---|
| ring declination δ | +42.43° (config: 42.433°) | tex:178, tex:279 |
| number of ring samples N | 120, 3° apart in RA | tex:249 |
| beam FWHM, E plane / H plane | 19.155° / 23.366° | tex:165–166, tex:182 |
| beam orientation | E plane rolled 7° east of the meridian, so the H plane runs along the ring | tex:182 |

Arithmetic:

- Ring length on the sky: L = 360° × cos 42.433° = 360° × 0.73806 = **265.7°**. REVIEW_CHECK gives 265.8°, which
  is a rounding difference. The old text used 360°, i.e. degrees of RA, not angle on the sky.
- Along-track width: H plane, 23.366°. With the 7° roll the width along the ring is
  (cos²7°/23.366² + sin²7°/19.155²)^(−1/2) = 23.282°.
- Number of beams around the ring: N_b = 265.7 / 23.366 = **11.37**. With the 7° roll it is 265.7 / 23.282 = 11.41.
- Factor: √(N / N_b) = √(120 / 11.37) = **3.249**. With the 7° roll it is √(120 / 11.41) = 3.243.
- For comparison: E-plane width gives 13.9 beams and ×2.94; "~20°" gives 13.3 beams and ×3.00; the old
  360°/20° = 18 beams gives √(120/18) = 2.58 ≈ 2.6.
- With the 103 samples outside the Cygnus A mask, the beam count scales the same way (9.76 beams), so the factor is
  the same, 3.249.

**Result: 3.25 (3.24 with the roll). This is within 0.05 of REVIEW_CHECK's 3.24, so it is confirmed.** The paper
quotes the old factor to two significant figures ("≈ 2.6"), so the new one is written as **3.2**, with
√(120/11.4) in the derivation. It remains a rough beam count, not a measured correlation length, and tex:249 now
says so.

## 2. Every occurrence in main.tex

The search covered `2.6`, `2.60`, `$2.6$`, `\times 2.6`, `×2.6`, `\sim 2.6`, `120/18` and `18` used as the beam
count.

| tex | context | kind | old text | new text |
|---|---|---|---|---|
| 249 | Conventions, ring samples | beam count (derivation) | `the ring holds only $\sim 360^{\circ}/20^{\circ} \approx 18$ independent beams.` | `the ring, $360^{\circ}\cos\delta \approx 266^{\circ}$ long on the sky, holds only $\sim 11$ beams of the $23.4^{\circ}$ along-track (H-plane) width; this is a rough beam count, not a measured correlation length.` |
| 249 | same paragraph | **factor** | `by roughly $\sqrt{120/18} \approx 2.6$;` | `by roughly $\sqrt{120/11.4} \approx 3.2$;` |
| 249 | same paragraph, evidence overcounting | derived text (beam count) | `contain only $\sim18$ independent beams` | `contain only $\sim11$ independent beams` |
| 383 | Table `tab:step1` caption | **factor** | `underestimated by roughly $\times 2.6$` | `underestimated by roughly $\times 3.2$` |
| 408 | §3.5, zero-level tests | **factor** | `underestimated by roughly $\times 2.6$` | `… $\times 3.2$` |
| 437 | Fig. `T–T matrix` caption | **factor** | `underestimated by roughly $\times 2.6$.` | `… $\times 3.2$.` |
| 441 | §4.1, "$-2.3$ to $-2.6$" | unrelated (a T–T spectral index) | `$-2.3$ to $-2.6$` | unchanged |
| 446 | Fig. `fig:beta-vs-freq` caption | **factor** | `underestimated by roughly $\times 2.6$, because …` | `… $\times 3.2$, because …` |
| 574 | §6.2, Cygnus-excluded fit | **factor** | `The uncertainties are underestimated by roughly $\times 2.6$, and $a$ …` | `… $\times 3.2$, …` |
| 578 | Table `tab:scale-offset` caption | **factor** | `underestimated by roughly $\times 2.6$;` | `… $\times 3.2$;` |
| 616 | §6.3, TRIS-anchor paragraph | **factor** | `All these uncertainties are formal and underestimated by roughly $\times 2.6$.` | `… $\times 3.2$.` |
| 621 | Fig. `fig:tris-anchor` caption | **factor** | `underestimated by roughly $\times 2.6$.` | `… $\times 3.2$.` |
| 749 | §8.5 Limitations | **factor** | `underestimated by a factor of $\sim 2.6$.` | `… $\sim 3.2$.` |

There are no other occurrences: no "2.60", no "×2.6" in Unicode, and no "inflated by a factor of 2.6".

## 3. Derived quantities

**No number printed in the paper has the factor applied.** The paper quotes formal uncertainties throughout
(tex:249: "we quote the formal values and state this where it matters"), and every 2.6 above is a caveat, not a
multiplier. So no printed value changes, and no notebook had to be re-run for the paper.

What the factor does change is how the **formal significances** quoted in the paper should be read. Dividing a
significance by the factor is arithmetic that follows from the factor's definition (σ → kσ). It is not a re-run,
and none of these values is printed in the paper.

| tex | quantity | formal (as printed) | ÷ 2.6 (old) | ÷ 3.24 (new) |
|---|---|---|---|---|
| 605 | 408 MHz map scale from unity | 0.4σ | 0.18σ | 0.14σ |
| 605 | 408 MHz map offset from zero (o/σ_o = 3.801/0.984) | 3.9σ (3.86) | 1.49σ | **1.19σ** |
| 605 | Carter scale above our s | 1.2σ | 0.48σ | 0.38σ |
| 605 | Carter offset below our o | 2.9σ | 1.13σ | **0.91σ** |
| 450 | LWA1 35 MHz RA-split differences | 1.4–1.5σ | 0.54–0.58σ | 0.43–0.46σ |
| 450 | Maipu vs TRIS RA-split differences | 3.3σ and 2.7σ | 1.27σ and 1.04σ | **1.02σ and 0.83σ** |
| 615 | Δβ that moves g by its own σ | 0.13 | 0.34 | 0.42 |

For tex:605 these are the same numbers as REVIEW_CHECK §B (3.86 → 1.49 → 1.19σ). Item 17's shared-error treatment
is a separate issue and is not done here.

Summed evidence, for scale only (not in the paper, and a crude rescaling): ΣΔln Z × N_b/N gives 36.27 → 5.4 (18
beams) → **3.4** (11.4 beams) without TRIS, and 33.96 → 5.1 → **3.2** with TRIS. Both stay above the paper's |Δln Z|
= 1 line.

## 4. Needs re-run

**None for the paper.** No printed value uses the factor.

These are in this repo, not quoted in the paper, and now disagree with the paper's 3.2. I left them unchanged:
CLAUDE.md rule 3 (no re-runs) and the instruction to edit main.tex only.

| file | what | action needed |
|---|---|---|
| `notebooks/tests_analysis/Part_H_…ipynb` cell 2 | `N_INDEP = 18  # independent beams on the ring, 360 deg / ~20 deg` → `CORR_FACTOR = √(N/18)` (cell 12) | **needs re-run** to change the "σ × 2.6" column of `table1_offsets.csv`. The stored cell 12 output is also not the 13-point run the paper quotes (Maipu −74.3 K there; −213 K at tex:410; see REVIEW_CHECK provenance warning). |
| Part H markdown, cells 1, 11, 23, 24 | "√(120/18) ≈ 2.6" | text update |
| Part E markdown/titles, cells 1, 10, 25, 36, 37 | "√(120/18) ≈ 2.6", "×2.6" | text update (cell 36 is a figure title in code; changing it changes a figure) |
| Part F cells 1, 15; Part G cells 1, 17 | "√(120/18) ≈ ×2.6", "×2.6" | text update |
| `notebooks/10_paper_plots.ipynb` cell 11 | "σ are formal and underestimated by roughly ×2.6" | text update |
| `docs/DATA_SOURCES.md:138–139` | "about 18 independent beams … √(120/18) ≈ 2.6" | text update |
| `REVIEW_CHECK.md` §B | "scatter only, × 2.6: 4.9σ" and "× 2.6 + shared …: 1.13σ" | already gives the ×3.24 versions (3.9σ, 1.11σ, 1.19σ) |

`src/`, `configs/` and `scripts/` contain no copy of the factor or of the beam count.

## 5. Sentences for you to decide on (not rewritten)

With the new factor these qualitative statements no longer hold as worded. They already read differently with ×2.6,
but the change makes it clearer:

1. **tex:605**: "The scale is $0.4\sigma$ from unity and the offset $3.9\sigma$ from zero." With ×3.24 the offset is
   1.2σ from zero (formal 3.86σ). This overlaps REVIEW_CHECK item 17.
2. **tex:605**: "The published scale corrections are consistent with ours, but the offsets are not. The Carter scale,
   $1.029$, is $1.2\sigma$ above our $s$, but its offset, $+0.91\K$, is $2.9\sigma$ below our $o$." With ×3.24 the
   Carter offset is 0.9σ from ours, so "the offsets are not [consistent]" does not hold for Carter.
3. **tex:450**: "…Maipu against TRIS is flatter for $\mathrm{RA} > 200^{\circ}$ by $0.08$ at 600\,MHz and $0.06$
   at 820\,MHz, the only differences above $2\sigma$ ($3.3\sigma$ and $2.7\sigma$)." With ×3.24 none is above 2σ (1.0σ
   and 0.8σ). These σ are already scaled by √(χ²/ν) where that exceeds 1 (`york`, `INFLATE`). That is a different
   correction, and the beam factor applies on top of it.
4. **tex:615**: "a change of $0.13$ in $\beta$ moves $g$ by its own uncertainty". This is correct for the formal σ_g.
   With the factor it is 0.42. It is a minor point; say "formal" or leave it.
5. **tex:249**: "The ranking is nevertheless robust." Still true by the crude rescaling above (3.4 and 3.2 > 1),
   but the margin is smaller than with 18 beams.

## 6. The spectral-index wording (item 14), done in the same pass

The two numbers were checked before writing:

- **−4.2 K and −8.5 K** are the ends of the 45-combination robustness table, 13-point set, in the stored output of
  `notebooks/tests_analysis/Part_I_…ipynb` cell 9: max z = −4.2172 K (power law, RA < 200°, 67 samples), min
  z = −8.5045 K (curved power law, RA ≥ 200°, 36 samples). Power-law rows span −4.22 to −7.63 K and curved rows
  −4.74 to −8.50 K. The paper already quotes this range at tex:412 and tex:734.
- The **uniform-index** value is −4.23 K for every fixed β from −2.2 to −3.0
  (`paper_outputs/nb08_paper_plots/fig15_part3_g_z_vs_beta.csv`; `Part_L` cell 13; tex:615).
- I did not use the six-point CSVs in `zero_level_offsets/`, `robustness_check/` or `model_choice/`.

Sentences changed: tex:616, tex:735 and tex:766. tex:737 ("the offset is not independent of the spectral model,
since a curved power law predicts a warmer sky…") already says the right thing and is unchanged.

Caveat: the −4.2 end of the range is essentially the uniform-index value itself (−4.22 vs −4.23 K). So "it does
change, between −4.2 and −8.5 K" means "it takes values from −4.2 to −8.5 K", not "it moves by 4.2–8.5 K".
