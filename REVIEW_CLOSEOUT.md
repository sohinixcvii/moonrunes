# REVIEW_CLOSEOUT: REVIEW_CHECK.md against the current main.tex

Written 2026-12-08. Read-only: main.tex was not edited, nothing was committed and no analysis was re-run.
`tex:N` is a line of the **current** `../../Papers_and_reports/moonrunes_paper/main.tex`. I matched by text,
because REVIEW_CHECK's line numbers are from 26 Nov. The current file builds in a temp directory with 0 errors,
0 undefined references and no overfull box over 5 pt (the build in the 2026-12-08 edit round).

## The 20 items

| # | item | status | evidence (current text) | what is left |
|---|---|---|---|---|
| 1 | Abstract offset sign | **FIXED** (abstract); **PARTLY** (regression direction) | tex:108 "it lies 3.9\,K below it ($T_{\rm Haslam} = 1.017\,T_{\rm PL} - 3.87$\,K, errors on both axes); as a correction it needs $+3.8$\,K ($T_{\rm corr} = 0.983\,T_{\rm Haslam} + 3.80$\,K)". Eq. `eq:haslam-correction` (tex:599–603): $o = +3.80 \pm 0.98\K$. | tex:410 (§3.5) quotes $g$ and $z$ ("$g = 1.029 \pm 0.052$ and $z = -5.41$…") before they are defined at tex:614, and does not say the fit is map = $g\,P + z$. Table 5 (tex:578, via `eq:scale-offset`) and Fig. 9 (tex:621, "fitted as $g\,P + z$") do say it. |
| 2 | "None of the models agrees" | **FIXED** | tex:108 "At 600\,MHz, where the TRIS uncertainty is $0.07\K$, none of the existing models agrees with TRIS; at 820\,MHz ($0.43\K$) only GSM2008 with the Carter correction does." Same at tex:366, 722, 764. | — |
| 3 | RHINO "extrapolation" | **FIXED** | tex:108 "Interpolated to the 60--80\,MHz band of RHINO, which lies inside the fitted range … how a 408\,MHz correction is \emph{extrapolated}". tex:694 "the prediction is an interpolation". | — |
| 4 | Evidence with and without TRIS | **PARTLY** | §9 tex:766: "Without TRIS the summed evidence prefers the power law ($\dlnZ = 36.3$; no sample favours curvature by $\dlnZ > 1$); with TRIS it prefers the curved power law ($\dlnZ = 34.0$; 18 samples above $+1$, 13 below $-1$)." §8.2 tex:729 and §8.5 tex:749 are also done (see check 4). | The abstract (tex:108) still says "we build a power-law sky model, selected by Bayesian evidence", with no "without TRIS" and no with-TRIS outcome. Stopped on 2026-12-07 because of the word count. |
| 5 | §8.2 "wins no ring sample" | **FIXED** | tex:729 "Without TRIS the curved power law wins no ring sample; with TRIS it wins 18 and loses 13, and its summed evidence is ahead by 34.0 (Section~\ref{sec:skymodel:curved})." | (Style only: "34.0" is not in math mode here, but is elsewhere.) |
| 6 | −2.44 vs −2.47 | **FIXED** | tex:452 "Between each model's 408\,MHz TOD, taken as exact, and the measured TRIS rings (a weighted fit with the TRIS errors only) … $-2.44$ … Fitting the map itself with its own 10 per cent $\oplus$ 3\,K errors, as in Fig.~\ref{fig:beta-matrix-ring}, gives $-2.47 \pm 0.10$". | — |
| 7 | RHINO/TRIS increase 4.1–6.7 % | **FIXED** | tex:711 "$4.1$--$6.7$ per cent warmer than along the TRIS ring". No "4–7" left. tex:689 lists the RHINO frequencies as "60, 65, 70, 75 and 80\,MHz"; there is no 74 MHz RHINO output. | — |
| 8 | Fig. 1 / map counts | **FIXED** | tex:142 "shows twelve of them"; tex:197 "We keep eleven maps for our fit and calibration analysis … and the 408\,MHz Haslam map which is our target quantity"; tex:202 "The twelve survey maps". | — |
| 9 | Placeholders, numbering, typos | **FIXED** (typos, numbering); placeholders **DECISION PENDING** | `\paragraph*` at tex:633, 642, 679. No bare `,MHz`/`,GHz`. Typos at tex:132 and 142 are fixed. Placeholders: see check 8. | Fill in the funding and URL; set `\draftfalse` for submission. |
| 10 | Per-pixel uncertainties | **NO EDIT NEEDED** (reviewer wrong) | tex:206 "None of the surveys provides per-pixel uncertainties." | Whether LAMBDA has LWA1 uncertainty maps is still unchecked (see "new analysis"). |
| 11 | 45 MHz beam | **FIXED** | tex:158 "$4.6^{\circ}\!\times\!2.4^{\circ}$ (Maipu), $3.6^{\circ}$ (MU)$^{b}$". Note b (tex:170): "We use the major axis of the Maipu beam, $4.6^{\circ}$, which gives the smallest error in the test of Section~\ref{sec:method:tods}." | — |
| 12 | Curvature-prior sentence | **FIXED** | tex:480 "…gives $\omega_{1} = \delta\beta$ and $\omega_{2} = 2C + \delta\beta^{2}$, so the implied curvature is $(\omega_{2} - \omega_{1}^{2})/2$, which spans $-1$ to $+0.5$ over the prior." Searched for "wider prior", "neither model" and "1 + Cx²": none found. | — |
| 13 | χ²/dof 0.65 → 11.4 | **FIXED** (text); CSV provenance **NEEDS NEW ANALYSIS** | tex:410 "runs to the bound of the search, ten times its prior width … This value cannot be compared directly with the $0.65$ … With these smaller errors and all offsets set to zero, $\chi^{2}/\mathrm{dof}$ would be $189$." | The 13-point Part H tables are not saved anywhere in the repo. |
| 14 | Fig. 9 invariance / spectral-index claim | **FIXED** | tex:616, 735 and 766 all say the offset is "unchanged by a uniform change of the … index …, which [by construction] moves only the scale" and that it does change "between $-4.2$ and $-8.5\K$, when the index or curvature varies from sample to sample". | — |
| 15 | 32.15 vs 31.69 (median vs mean) | **NO EDIT NEEDED** | tex:529 "a median of $32.15\K$"; Table 2 caption (tex:233) "its ring mean, the mean along the TRIS ring". | — |
| 16 | MSE 33.5 → 6.2; stale CSVs | **NO EDIT NEEDED** (text); **NEEDS NEW ANALYSIS** (CSVs) | The paper's values match the Part D cell outputs. | The `model_choice/` and `zero_level_offsets/` CSVs are still the six-point versions. |
| 17 | Significance of the offset | **DECISION PENDING** | tex:605 "The scale is $0.4\sigma$ from unity and the offset $3.9\sigma$ from zero. … The published scale corrections are consistent with ours, but the offsets are not. The Carter scale, $1.029$, is $1.2\sigma$ above our $s$, but its offset, $+0.91\K$, is $2.9\sigma$ below our $o$." The tex:605 text is unqualified and formal (no "formally", no ×3.2). See OPTIONS_605.md. | Choose an option in OPTIONS_605.md. With the ×3.2 factor these become ≈1.2σ and 0.9σ, so "the offsets are not [consistent]" would no longer hold. |
| 18 | ρ(s, o) ≈ −0.93 | **NOT FIXED** (optional) | tex:604 "with $s$ and $o$ anti-correlated at $\rho \approx -0.93$." | Say that ρ comes from the fit covariance with independent per-sample errors; with shared errors it is ≈ −0.05. |
| 19 | Beam count 18 → 11.4; factor 2.6 → 3.2 | **FIXED** | tex:249 "$360^{\circ}\cos\delta \approx 266^{\circ}$ … only $\sim 11$ beams … $\sqrt{120/11.4} \approx 3.2$". No "× 2.6" or "∼ 2.6" is left (the only 2.6s are spectral indices). No "18 independent". | — |
| 20 | Availability of extra data and code | **NEEDS NEW ANALYSIS** (partly stated) | See check 15 below. | — |

## The 15 explicit checks

1. **Offset sign.** tex:108 matches Eq. `eq:haslam-correction` (+3.80 K correction; the map lies 3.9 K below the
   prediction). No sentence states the opposite. tex:574 ("an offset $3.9\K$ below zero", of $b$), tex:610 ("its
   offset is $-3.9\K$ against the prediction … the map needs $\sim 4\K$ added"), tex:734 and tex:766 ("an offset of
   $-3.9\K$ … as a correction it needs $o = +3.80$") all agree, since each says which form it means. tex:737 "a
   whole-sky offset of $+3.8\K$" is the correction form, and its context makes that clear. **OK.**
2. **"None agrees".** tex:108, 366, 722 and 764 are all restricted to 600 MHz. The 820 MHz Carter-GSM2008 exception
   is in tex:108, 722 and 764. **OK.**
3. **RHINO band.**
   - "Extrapolat-" occurs at tex:108, 124, 130, 615, 616 and 621. Only tex:108 mentions RHINO, and there it is
     used for the 408 MHz correction. The others are about the 408 MHz map or TRIS → 408 MHz.
   - Interpolation is stated at tex:108 and 694, and as "essentially an interpolation" (for 408 MHz) at tex:529.
   - The only "74" with MHz is LWA1 74 MHz (a fit survey; tex:142, 162, 197, 202, 509). The RHINO frequencies at
     tex:689 are 60, 65, 70, 75 and 80 MHz.
   - **OK.**
4. **Evidence outcomes.**
   - §5.3 (tex:509–510): without TRIS only (36.3; "wins no ring sample and loses eight"). This is correct for that
     section, which is explicitly the without-TRIS selection.
   - §6.4 (tex:630): with TRIS, 34.0, 18 / 13.
   - §8.2 (tex:729): both; the without-TRIS sum is not repeated but "wins no ring sample" is.
   - §8.5 (tex:749): points to both sections.
   - §9 (tex:766): both, with the numbers.
   - **Abstract: without-TRIS only**, as "power-law sky model, selected by Bayesian evidence". **PARTLY.**
5. **T–T indices.** tex:452 now names both fits: −2.44 (model TOD exact, TRIS errors only) and −2.47 ± 0.10 (map
   with its 10 % ⊕ 3 K errors, Fig. `fig:beta-matrix-ring`). The later "−2.47 … measured between the 408 MHz map and
   TRIS (with the map's own errors)" in the same paragraph is consistent. **OK.**
6. **4.1–6.7 per cent.** Only at tex:711. No "4–7" or "4--7" anywhere. The other "per cent" figures near RHINO
   (tex:696, 722, 768) are model-vs-prediction differences, not the beam effect. **OK.**
7. **Map counts.** "twelve" at tex:142 and 202 (figure); "eleven" for the fit set at tex:197, 509, 529, 543 and 749.
   The 408 MHz map is "the target quantity and … never a fit point" (tex:146, 529, 543, 749) and "not a fit point
   elsewhere" (tex:432, in the T–T fits, where it is a deliberate pair member; tex:749 says the T–T fits use all
   fourteen ring TODs, the 408 MHz map included). **OK.**
8. **Placeholders still present:**
   - tex:41 `\drafttrue`;
   - tex:53 `\showeditstrue` (harmless);
   - tex:97 "Accepted XXX. Received YYY" (template);
   - tex:724 "(to be confirmed)" (GINAN anchor; keep by rule);
   - tex:773 `\todo{Funding, facilities, people.}`;
   - tex:777 `\todo{repo URL}`.

   No "TBD" or "TBC". The `\todo` at tex:37 and 43–45 are the macro definitions.
9. **Table 1 beam.** Maipu row (tex:158) "$4.6^{\circ}\!\times\!2.4^{\circ}$ (Maipu), $3.6^{\circ}$ (MU)$^{b}$". The
   notes run a, b, c, d in order of first use, and each mark matches its note: b = major-axis choice →
   `sec:method:tods`; c = Monsalve 1σ halves on the scale and zero-level columns. **OK.**
10. **Curvature prior.** tex:480 has ω₁ = δβ, ω₂ = 2C + δβ², and −1 to +0.5. "same range" now survives only in the
    correct form ("$\omega_{2}/2$ has the same range as $C$, but the curvature it implies is not the same"). No "wider
    prior", "neither model" or "e^{Cx²} ≈ 1 + Cx²" remains (tex:470 is the model definition). **OK.**
11. **χ²/dof.** All three parts are in tex:410: the error model changed (0.009 K instead of 0.067 K for TRIS 600);
    189 with the offsets at zero; and the TRIS 600 offset "runs to the bound of the search, ten times its prior
    width". **OK.**
12. **Spectral-index independence.** No "does not depend on the spectral index" anywhere. All three claims (tex:616,
    735, 766) carry the "uniform change" qualification and the −4.2 to −8.5 K range. tex:737 says the opposite in
    the right sense ("the offset is not independent of the spectral model"). **OK.**
13. **Beam-count factor.** No 2.6 used as the factor; the remaining "2.6"s are spectral indices (−2.6x). No "18
    independent". The factor 3.2 appears consistently (tex:249, 383, 408, 437, 446, 450, 574, 578, 616, 621, 749).
    "11.4" also appears at tex:410 as χ²/dof, which is unrelated (FINAL_CHECK problem 7). **OK.**
14. **Significance (item 17).** tex:605 still has "$3.9\sigma$ from zero" unqualified, "the offsets are not
    [consistent]", and Carter "$1.2\sigma$ … $2.9\sigma$", all formal. Elsewhere the significance language is already
    qualified: tex:450 (formal plus factor) and tex:615 ("its own formal uncertainty"). The "consistent with unity"
    statements (tex:108, 412, 574, 610, 734, 766) are formal and still hold with the factor. **DECISION PENDING**
    (OPTIONS_605.md).
15. **Items needing new analysis: is each stated as a limitation?**

| analysis | in main.tex? | quote |
|---|---|---|
| Shared-error significance / joint fit with gain and offset nuisance parameters | **Yes**, §8.5 and §8.6 | tex:748 "The scale and zero-level errors of each survey are common to all its points but are treated as independent." tex:754 "A joint fit, with a gain and an offset for each survey as nuisance parameters …, would replace the independent treatment of common survey errors and the two-step calibration of the 408\,MHz map." |
| Correlated ring samples | **Yes**, §8.5 | tex:748 "The 120 ring samples are correlated, and their uncertainties are underestimated by a factor of $\sim 3.2$." |
| Monsalve correction applied to Maipu | **Yes**, §8.5 and Table 1 | tex:749 "the Maipu survey enters without the correction of \citet{monsalve2021}"; tex:171 "the correction itself is not applied". |
| Berkhuijsen 820 MHz map | **Yes**, §8.6 | tex:754 "A digital version of the 820\,MHz survey of \citet{berkhuijsen1972} would add a high-resolution map at a TRIS frequency independent of the 408\,MHz survey." |
| GSM2008 / LFSM prior for the RHINO maps | **Partly**, §8.5 | tex:748 "the RHINO prediction away from it rests on a GSM2016 prior" (states the dependence; does not say other priors were not run). |
| 150 MHz survey | **No** | — |
| Per-ring-sector hold-out | **No** | — |
| Smooth β(RA) fitted jointly along the ring | **No** as a limitation | Per-sample β is used throughout; tex:616, 735 and 766 give the offset's −4.2 to −8.5 K dependence on per-sample index or curvature. |
| 74 MHz RHINO output | **No**, and not needed | No 74 MHz RHINO value is claimed (tex:689). |
| LWA1 uncertainty maps on LAMBDA | **No** | tex:206 says none of the surveys provides per-pixel uncertainties; not checked against LAMBDA. |
| York errors for the model-row T–T indices | Method stated, not flagged as a limitation | tex:452 "taken as exact … (a weighted fit with the TRIS errors only)". |
| 13-point CSVs for Parts D, H and I | **No** (provenance, not a paper limitation) | — |

## "Things that must be fixed" not covered by the 15 checks

- Must-fix 6 (part): `\paragraph` → `\paragraph*` and the `,MHz` and tex:132/142 typos. **FIXED** (tex:633, 642,
  679; no bare `,MHz`).
- Item 1's second half, "state the regression direction wherever a, b, g, z appear": **PARTLY**. tex:410 uses $g$ and
  $z$ in §3.5 before their definition at tex:614, without the direction.
- Item 18 (ρ under independent errors) is not on the must-fix list but is still open.

All the other must-fix entries (1–5, 7–12) map onto checks 1–14 above.

## Lists

**(1) Still to fix in main.tex**
- tex:410: define $g$, $z$ (or point to tex:614 / `eq:scale-offset`) and state map = $g\,P + z$.
- tex:604: say ρ ≈ −0.93 is from the fit covariance with independent per-sample errors (optional).
- tex:729: "34.0" → "$34.0$" (style only).

**(2) Needs a decision from you and the collaborators**
- tex:605 significance wording (item 17): an option from OPTIONS_605.md. It also affects "the offsets are not
  [consistent]" and the Carter 1.2σ / 2.9σ.
- Abstract (tex:108):
  - add or reword the evidence clause ("power-law sky model, selected by Bayesian evidence" vs the with-TRIS
    curved-PL result);
  - length (303 words).
- Placeholders: funding (tex:773), repo URL (tex:777), `\draftfalse` (tex:41). "(to be confirmed)" at tex:724 stays
  until you confirm.
- "11.4" used for both the beam count (tex:249) and χ²/dof (tex:410).

**(3) Needs new analysis or a re-run (not for this submission unless stated)**
- Re-run Parts D, H and I so the CSVs hold the 13-point values the paper quotes. The Part H tables (11.4, 189, 0.69)
  are on disk nowhere.
- A proper shared-error significance for the offset (the joint fit of §8.6). Option C in OPTIONS_605.md needs at
  least a notebook cell for the REVIEW_CHECK script numbers.
- 74 MHz in the RHINO comparison (step 7 re-run; needs `../rhino-beams`), only if you want it quoted.
- Check LAMBDA for LWA1 per-frequency uncertainty maps (tex:206).
- Optional:
  - York-fit model-row T–T indices at tex:452;
  - GSM2008/LFSM-prior RHINO runs;
  - per-sector hold-out;
  - 150 MHz survey.
