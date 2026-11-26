"""v4 (committed products) against v1 sign (scratch run).  v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER.
Reads CSVs only; writes compare_tables_v1sign.md next to this script."""
from pathlib import Path

import numpy as np
import pandas as pd

V = Path(__file__).resolve().parent
ROOT = {"v4": Path("/Users/user/Documents/Codes/project3/moonrunes"), "v1": V / "repo"}
G = "GSM2016, GINAN correction"
out = []


def w(s=""):
    out.append(s)


def tab(df, floatfmt="{:.3f}"):
    cols = list(df.columns)
    w("| " + " | ".join(str(c) for c in cols) + " |")
    w("|" + "---|" * len(cols))
    for _, r in df.iterrows():
        w("| " + " | ".join(floatfmt.format(v) if isinstance(v, (float, np.floating)) else str(v) for v in r) + " |")
    w()


def rd(ver, rel):
    return pd.read_csv(ROOT[ver] / rel)


# ------------------------------------------------------------------ 408 MHz prediction and the GINAN TOD (step 6)
w("## 1. GINAN-corrected GSM2016 at 408 MHz (step 6)")
w()
rows = []
for ver in ("v4", "v1"):
    p = rd(ver, "paper_outputs/pipeline/step6_predict_408/prediction_408.csv")
    g, P = p["T_K " + G], p["prediction_K"]
    d = g - P
    rows.append({"version": ver, "prediction ring mean (K)": P.mean(), "GINAN ring mean (K)": g.mean(),
                 "GINAN min (K)": g.min(), "GINAN max (K)": g.max(),
                 "GINAN − pred median (K)": d.median(), "min (K)": d.min(),
                 "RA of min": p["ra_deg"][d.idxmin()], "max (K)": d.max(), "RA of max": p["ra_deg"][d.idxmax()]})
tab(pd.DataFrame(rows), "{:.2f}")

w("### tab:408-residuals (step 6 `residuals_408.csv`; the power law, baseline model selection)")
w()
for ver in ("v4", "v1"):
    r = rd(ver, "paper_outputs/pipeline/step6_predict_408/residuals_408.csv")
    p = rd(ver, "paper_outputs/pipeline/step6_predict_408/prediction_408.csv")
    pct = {m: 100 * np.median((p["T_K " + m] - p["prediction_K"]) / p["prediction_K"]) for m in r["sky model"]}
    rpct = {m: 100 * np.sqrt(np.mean(((p["T_K " + m] - p["prediction_K"]) / p["prediction_K"]) ** 2)) for m in r["sky model"]}
    t = r[["rank", "sky model", "median of residual [K]", "rms of residual [K]", "chi2 / N"]].copy()
    t.insert(3, "median (%)", [pct[m] for m in t["sky model"]])
    t.insert(5, "rms (%)", [rpct[m] for m in t["sky model"]])
    w("**{}**".format(ver))
    w()
    tab(t, "{:.2f}")

w("### tab:scale-offset (step 6 `scale_offset_408.csv`, York fit model = a·prediction + b)")
w()
rows = []
for ver in ("v4", "v1"):
    s = rd(ver, "paper_outputs/pipeline/step6_predict_408/scale_offset_408.csv")
    for _, q in s[s.model.isin([G, "Haslam (uncorrected)"])].iterrows():
        a, b = q["slope a"], q["intercept b [K]"]
        rows.append({"version": ver, "samples": q["samples"], "model": q["model"],
                     "a": "{:.3f} ± {:.3f}".format(a, q["σ_a"]), "b (K)": "{:+.2f} ± {:.2f}".format(b, q["σ_b [K]"]),
                     "Haslam correction s = 1/a": "{:.3f}".format(1 / a) if q["model"].startswith("Haslam") else "",
                     "o = −b/a (K)": "{:+.2f}".format(-b / a) if q["model"].startswith("Haslam") else ""})
tab(pd.DataFrame(rows))

w("### Part G: the best straight line through the GINAN correction on the 408 MHz map (`haslam_calibration.csv`)")
w()
rows = []
for ver in ("v4", "v1"):
    f = ROOT[ver] / "test_outputs/plot3_haslam_calibration/haslam_calibration.csv"
    if f.exists():
        h = pd.read_csv(f)
        for _, q in h[h["row"].astype(str).str.contains("GINAN")].iterrows():
            rows.append({"version": ver, "row": q["row"], "samples": q["samples"], "s": q["s"], "o (K)": q["o [K]"],
                         "scatter (K)": q["scatter [K]"]})
tab(pd.DataFrame(rows))

# ------------------------------------------------------------------ RHINO band (step 7)
w("## 2. RHINO band, 60–80 MHz (step 7 `rhino_summary.csv`): median (model − this work) / this work")
w()
models = ["GSM2008", "GSM2016", "LFSM", "GSM2008, Carter correction", "GSM2008, Irfan correction", G]
for beam in ("TRIS", "RHINO"):
    rows = []
    for ver in ("v4", "v1"):
        s = rd(ver, "paper_outputs/pipeline/step7_rhino/rhino_summary.csv")
        s = s[s.beam == beam]
        for _, q in s.iterrows():
            pc = {m: 100 * q["median ({} − this work) / this work".format(m)] for m in models}
            order = sorted(models, key=lambda m: abs(pc[m]))
            rows.append({"version": ver, "ν (MHz)": int(q["frequency (MHz)"]), "this work (K)": q["median this work (K)"],
                         "GINAN (%)": pc[G], "GINAN − this work (K)": q["median {} − this work (K)".format(G)],
                         "GINAN rank by |%|": order.index(G) + 1,
                         "ranking by |%| (closest first)": " < ".join(
                             "{} {:+.1f}".format(m.replace(" correction", "").replace("GSM20", "G"), pc[m]) for m in order)})
    w("**{} beam**".format(beam))
    w()
    tab(pd.DataFrame(rows), "{:.1f}")

# ------------------------------------------------------------------ tab:step1 and the TRIS-frequency numbers
w("## 3. GSM2016 + GINAN against TRIS (tab:step1, Part E `plot6a_models_fitted_to_tris.csv`; TRIS = a·model + b)")
w()
rows = []
for ver in ("v4", "v1"):
    f = ROOT[ver] / "paper_outputs/phil_plots/plot6a_models_fitted_to_tris.csv"
    t = pd.read_csv(f)
    for _, q in t[t.model == G].iterrows():
        rows.append({"version": ver, "band": q["TRIS band"], "rms before (K)": q["rms of TRIS − calibrated model [K]"] * 0 + q["rms before calibration [K]"],
                     "a": "{:.3f} ± {:.3f}".format(q["a"], q["σ_a"]), "b (K)": "{:+.2f} ± {:.2f}".format(q["b [K]"], q["σ_b [K]"]),
                     "rms_cal (K)": q["rms of TRIS − calibrated model [K]"], "χ²/ν": q["χ²/ν"]})
tab(pd.DataFrame(rows), "{:.2f}")

w("### From step 2 directly: GINAN at the TRIS frequencies (main.tex:364 and :668)")
w()
rows = []
for ver in ("v4", "v1"):
    b = rd(ver, "paper_outputs/pipeline/step2_ring_tods/beam_matched_tods.csv")
    r = rd(ver, "paper_outputs/pipeline/step2_ring_tods/ring_tods.csv")
    for band in ("600", "820"):
        gi = b["modeltris::{}::TRIS_{}".format(G, band)]
        g16 = b["modeltris::GSM2016::TRIS_{}".format(band)]
        tris = r["T_K TRIS_{}".format(band)]
        d = gi - tris
        rows.append({"version": ver, "band": band, "median GINAN − TRIS (K)": d.median(),
                     "rms GINAN − TRIS (K)": float(np.sqrt(np.mean(d ** 2))),
                     "median GINAN (K)": gi.median(), "median GINAN − GSM2016 (K)": (gi - g16).median(),
                     "corr(GINAN − GSM2016, GSM2016)": float(np.corrcoef(gi - g16, g16)[0, 1])})
    g4 = b["model408::" + G]
    rows.append({"version": ver, "band": "408 (model408)", "median GINAN − TRIS (K)": np.nan,
                 "rms GINAN − TRIS (K)": np.nan, "median GINAN (K)": g4.median(),
                 "median GINAN − GSM2016 (K)": (g4 - b["model408::GSM2016"]).median(),
                 "corr(GINAN − GSM2016, GSM2016)": float(np.corrcoef(g4 - b["model408::GSM2016"], b["model408::GSM2016"])[0, 1])})
tab(pd.DataFrame(rows), "{:.3f}")

w("### T–T indices of the GINAN 408 MHz TOD against TRIS (Part E `plot5_model_implied_betas.csv`; main.tex:452)")
w()
rows = []
for ver in ("v4", "v1"):
    t = pd.read_csv(ROOT[ver] / "paper_outputs/phil_plots/plot5_model_implied_betas.csv")
    for _, q in t[t["row"] == G].iterrows():
        rows.append({"version": ver, "pair": q["pair"], "β": "{:.3f} ± {:.3f}".format(q["β"], q["σ_β"]),
                     "slope a": q["slope a"], "b (K)": q["intercept b [K]"]})
tab(pd.DataFrame(rows))

(V / "compare_tables_v1sign.md").write_text(
    "<!-- v1 SIGN (TYPO), DIAGNOSTIC ONLY, NOT FOR THE PAPER -->\n" + "\n".join(out) + "\n")
print("\n".join(out))
