# FINAL_CHECK: main.tex as of 2026-12-08

Read-only check of `../../Papers_and_reports/moonrunes_paper/main.tex`. The build was
`latexmk -pdf -outdir=<scratch>/finalbuild` (latexmk + bibtex, per `latexmkrc`) in a temporary directory, so
`main.pdf` was not overwritten. Nothing was edited, committed or re-run.

## Problems

1. **Two undefined references (they print "??"):**
   - tex:171, Table 1 note c, `\ref{sec:YOUR-LABEL-FOR-THE-TEST}`. The test it describes (major vs minor beam axis)
     is at tex:292, in §`sec:method:tods`.
   - tex:452, `\ref{fig:YOUR-LABEL-FIG5}`. Fig. 5 (`fig5_tt_beta_matrix.pdf`) has `\label{fig:beta-matrix-ring}`.
   - Both are probable targets only; please confirm.
2. **Overfull box 35.7 pt** at tex:654, equation `eq:gsm16-refit` (three expressions on one line). It is the only
   one over 5 pt; the other is 3.7 pt, in Table 1 (tex:150–174).
3. **Abstract, tex:108:** a missing full stop in "positive in every variant of the analysis Interpolated to the
   60--80\,MHz band".
4. **Abstract, tex:108:** "we build a power-law sky model, selected by Bayesian evidence" while combining TRIS with
   the surveys. With TRIS the evidence selects the curved power law (tex:630, 729, 766). The abstract is also 303
   words, against MNRAS's usual 250. The with-TRIS sentence was not added (stopped on 2026-12-07).
5. **Table 1 note order:** the notes appear in the order a, c, b, d. On row 158 (Maipu) the `c` in the beam column
   comes before the `b` in the error columns. Each letter has exactly one note and every note is used: a on 9 LWA1
   rows, b and c on Maipu, d on Haslam. Relabelling c↔b would put them in order.
6. **tex:605:** "offset $3.9\sigma$ from zero" and "the offsets are not [consistent]". These are pending your
   decision; see OPTIONS_605.md. With the ×3.2 factor they become ≈1.2σ and 0.9σ (Carter).
7. **"11.4" means two things:** the beam count in √(120/11.4) (tex:249) and the shared-offset χ²/dof (tex:410).
   Neither is wrong, but a reader may connect them. Consider "√(120/11)" or a different rounding.
8. **Build files are back in the paper repo root** (`main.aux`, `.log`, `.fls`, `.fdb_latexmk`, `.out`, `main.pdf`,
   all 2026-12-08 06:21). They came from my in-place compile after the 2026-12-08 edit to tex:450 and tex:615. They
   are gitignored.

## Needs your input

- tex:773 `\todo{Funding, facilities, people.}`
- tex:777 `\todo{repo URL}`
- tex:41 `\drafttrue`: set `\draftfalse` for submission, otherwise the red TODO marks print.
- tex:53 `\showeditstrue`: harmless, since no `\edits{}` is used.
- tex:97 "Accepted XXX. Received YYY": the MNRAS template; leave it until acceptance.
- tex:724 "(to be confirmed)": GINAN anchor frequency; kept by rule.
- The two `YOUR-LABEL` targets (problem 1), the tex:605 wording (problem 6) and the abstract (problems 3–4).

## All clear

- **Compile:** 0 errors; 0 undefined citations; 0 multiply defined labels; bibtex 0 warnings.
- **Figures:** all 10 `\includegraphics` use lowercase `figures/` and `.pdf`, and every file exists.
- **Leftovers:**
  - No bare `,MHz` or `,GHz`.
  - No "TBD".
  - No "18 independent".
  - No "does not depend on the spectral index".
  - No 2.6 used as the factor. The remaining "2.6"s are spectral indices (−2.6, −2.64 and so on, at tex:441, 452,
    615, 632, 729, 764).
  - "none of the existing models" appears only at tex:108, in the qualified 600/820 MHz sentence.
- **"extrapolat":** never used for the RHINO-band prediction. tex:108 uses it for the 408 MHz *correction* (correct).
  tex:124, 130, 615, 616 and 621 are about extrapolating TRIS or the map, not RHINO.
- **Numbers that agree everywhere they appear:**
  - offset: 3.9 K / −3.87 (tex:108, 574, 588, 610, 734, 766); +3.8 / +3.80 ± 0.98 K (tex:108, 601, 734, 737, 766);
  - 1.017 (tex:108, 574, 588); 0.983 ± 0.037 (tex:108, 601, 734, 766);
  - evidence: 36.3 (tex:509, 766); 34.0 (tex:630, 729, 766);
  - 18 above +1 and 13 below −1 (tex:630, 729, 766);
  - 4.1–6.7 per cent (tex:711, its only occurrence);
  - χ²/dof: 0.65, 11.4, 189, 0.69 (all tex:410, each once);
  - factor 3.2 (tex:249, 383, 408, 437, 446, 450, 574, 578, 616, 621, 749), with ~11 beams at tex:249 (twice);
  - "twelve" maps (tex:142, caption tex:202) = eleven fit surveys (tex:197, 749) + the 408 MHz map. Other uses of
    "eleven" (tex:212 GSM2008; tex:441 LWA1 pairs; tex:482–614 the eleven non-TRIS surveys) are consistent.
