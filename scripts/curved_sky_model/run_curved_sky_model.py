"""The TRIS-anchored curved sky model and GSM2016 refitted to it (src/moonrunes/curved_sky_model.py).

    python scripts/curved_sky_model/run_curved_sky_model.py --stage variant   # steps 3-5 with TRIS in the comparison
    python scripts/curved_sky_model/run_curved_sky_model.py --stage model     # the sky model and the GSM2016 refit

``variant`` writes paper_outputs/pipeline_tris_in/ (generated configs, steps 1-2 linked from the main run, steps 3-5
run there: about 25 minutes).  ``model`` reads it and writes (about 2.5 h, mostly the six nside 1024 component maps through the beam;
``tables`` redoes only the refit and the tables from the saved component TODs) paper_outputs/curved_sky_model/:

* ``ring_model.csv``      our model T and sigma at every grid frequency and ring sample (K, RJ, CMB removed)
* ``ring_params.csv``     the step 5 posterior medians of A(408), beta, C per ring sample
* ``wiener_maps.npz``     the deconvolved nside 16 equatorial maps, their posterior sigma, the support mask
* ``gsm16_anchor_refit.csv`` / ``.npz``  the refitted GSM2016 synchrotron weight per anchor, and the new spectra table
* ``gsm16_refit_vs_ours.csv``   GSM2016 and the refit minus our model along the ring at the check frequencies (K)
* ``models_vs_tris.csv``  our model, GSM2016 and the refit minus the TRIS ring TODs (K)
* ``manifest.json``       settings, the selected model, the checks, and (``paper_summary``) the selection, parameter
  and Wiener-closure numbers the paper quotes
"""
import argparse
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))

from moonrunes import curved_sky_model as csm  # noqa: E402
from moonrunes import pipeline  # noqa: E402
from moonrunes.config import load_config  # noqa: E402

GRID_MHZ = np.round(np.geomspace(35.0, 1420.0, 25), 3)           # inside the fitted range (LWA1 35 to Stockert 1420)
ANCHORS_MHZ = [45.0, 85.0, 150.0, 408.0, 820.0]                  # GSM2016 anchors refitted
CHECK_MHZ = [45.0, 60.0, 70.0, 80.0, 85.0, 150.0, 408.0, 600.5, 817.8, 1420.0]


def stage_variant(config):
    run_cfg = csm.write_variant_configs(config, REPO)
    for step in ("compare", "select", "fit"):
        t0 = time.time()
        print("=== tris_in step", step, flush=True)
        subprocess.run([sys.executable, str(REPO / "run_pipeline.py"), "--config", str(run_cfg), "--step", step,
                        "--no-report"], check=True, cwd=REPO)
        print("    done in {:.0f} s".format(time.time() - t0), flush=True)


def stage_model(config):
    import csv

    vcfg = load_config(config.resolve_path("pipeline.output_dir").parent / csm.VARIANT_DIR / "run_pipeline.tris_in.yaml")
    out = config.resolve_path("pipeline.output_dir").parent / csm.OUT_DIR
    out.mkdir(parents=True, exist_ok=True)
    sky_cfg = config.section("pipeline")["sky_models"]
    native16 = float(sky_cfg["native_fwhm_deg"]["GSM2016"])

    # 1. the curved sky model
    rm = csm.ring_model(vcfg, GRID_MHZ)
    print("model:", rm["model"], flush=True)
    with open(out / "ring_model.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["sample", "ra_deg"] + ["T_K_{:g}MHz".format(f) for f in GRID_MHZ]
                    + ["sigma_K_{:g}MHz".format(f) for f in GRID_MHZ])
        for i in range(rm["ra"].size):
            wr.writerow([i, rm["ra"][i]] + list(rm["T"][:, i]) + list(rm["S"][:, i]))
    fs = pipeline.step_dir(vcfg, "fit", False) / "fit_summary.csv"
    (out / "ring_params.csv").write_text(fs.read_text())
    wm = csm.wiener_maps(config, rm)
    np.savez(out / "wiener_maps.npz", freqs_mhz=GRID_MHZ, maps=wm["maps"], sigma=wm["sigma"], support=wm["support"],
             nside=wm["nside"], frame="C", prior="GSM2016")
    print("Wiener maps done", flush=True)

    # 2. GSM2016 refitted along the ring
    tods_k = csm.component_tods(config, rm["ra"], native16)
    np.save(out / "gsm16_component_tods.npy", tods_k)
    write_tables(config, vcfg, out, tods_k, int(np.sum(wm["support"])))


def stage_tables(config):
    """Only the refit and its tables, from the saved component TODs (minutes, not hours)."""
    vcfg = load_config(config.resolve_path("pipeline.output_dir").parent / csm.VARIANT_DIR / "run_pipeline.tris_in.yaml")
    out = config.resolve_path("pipeline.output_dir").parent / csm.OUT_DIR
    support = int(np.sum(np.load(out / "wiener_maps.npz")["support"]))
    write_tables(config, vcfg, out, np.load(out / "gsm16_component_tods.npy"), support)


def _stats(diff):
    return {"median (K)": float(np.median(diff)), "rms (K)": float(np.sqrt(np.mean(diff ** 2))),
            "min (K)": float(np.min(diff)), "max (K)": float(np.max(diff))}


def paper_summary(config, vcfg, out):
    """The other numbers the paper quotes (section sec:skymodel:curved): the selection with TRIS in, the spread of
    the curved fit's parameters, and the Wiener maps' closure |A x - d| against the model's sigma."""
    import json

    import pandas as pd

    sel = json.loads((pipeline.step_dir(vcfg, "select", False) / "selection.json").read_text())
    ev = pd.read_csv(pipeline.step_dir(vcfg, "compare", False) / "evidence_per_unit_tod.csv")
    dz = (ev["logZ curved power law"] - ev["logZ power law"]).to_numpy()
    fs = pd.read_csv(out / "ring_params.csv")
    q = lambda v: [float(np.quantile(v, x)) for x in (0.0, 0.16, 0.5, 0.84, 1.0)]  # noqa: E731
    rm = pd.read_csv(out / "ring_model.csv")
    w = np.load(out / "wiener_maps.npz")
    A = pipeline.tris_ring_operator(config, rm["ra_deg"].to_numpy())["A"]
    sup = w["support"].astype(bool)
    closure = []
    for j, f in enumerate(w["freqs_mhz"]):
        T = rm["T_K_{:g}MHz".format(f)].to_numpy()
        S = rm["sigma_K_{:g}MHz".format(f)].to_numpy()
        r = np.abs(A @ w["maps"][j] - T)
        closure.append({"freq_mhz": float(f), "median_T_K": float(np.median(T)), "median_sigma_K": float(np.median(S)),
                        "median_abs_closure_K": float(np.median(r)), "max_abs_closure_K": float(r.max()),
                        "closure_over_sigma": float(np.median(r) / np.median(S)),
                        "median_map_sigma_over_map_in_support": float(np.median(w["sigma"][j][sup] / w["maps"][j][sup]))})
    return {"selection": {"model": sel["model"], "score_minus_best": sel["score_minus_best"],
                          "units_won": sel["units_won"],
                          "dlnz_cpl_minus_pl_quantiles_0_16_50_84_100": q(dz),
                          "n_dlnz_above_plus1": int(np.sum(dz > 1)), "n_dlnz_below_minus1": int(np.sum(dz < -1))},
            "params_quantiles_0_16_50_84_100": {c: q(fs[c].to_numpy()) for c in
                                                ("A_K maxlike", "beta median", "C median", "chi2_maxlike")},
            "dof": sorted(int(x) for x in fs["dof"].unique()),
            "wiener_closure": closure}


def write_tables(config, vcfg, out, tods_k, support_pixels):
    """The anchor refit and its comparisons.  Every residual is a plain difference in K (model - ours,
    model - TRIS)."""
    import csv
    import os

    import pandas as pd

    rma = csm.ring_model(vcfg, ANCHORS_MHZ)
    rf = csm.gsm16_ring_anchor_refit(tods_k, rma, ANCHORS_MHZ)
    np.savez(out / "gsm16_anchor_refit.npz", spec_new=rf["spec_new"], spec_old=rf["spec_old"],
             anchors_mhz=rf["anchors_mhz"], component=rf["component"])
    with open(out / "gsm16_anchor_refit.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rf["rows"][0]))
        wr.writeheader()
        wr.writerows(rf["rows"])
    # check the linear TOD route against step 7's GSM2016 ring TOD at 60 MHz (generated map through the beam)
    t7 = pd.read_csv(pipeline.step_dir(config, "rhino", False) / "rhino_tods_tris_beam.csv")
    lin60 = csm.model_ring_tod(rf["spec_old"], tods_k, 60.0)
    check60 = float(np.max(np.abs(lin60 - t7["T_K_60MHz_GSM2016"].to_numpy()) / t7["T_K_60MHz_GSM2016"].to_numpy()))
    rc = csm.ring_model(vcfg, CHECK_MHZ)
    rows = []
    for j, f in enumerate(CHECK_MHZ):
        T = rc["T"][j]
        for lab, spec in (("GSM2016", rf["spec_old"]), ("GSM2016, TRIS-anchored refit", rf["spec_new"])):
            m = csm.model_ring_tod(spec, tods_k, f)
            row = {"frequency (MHz)": f, "model": lab, "median ours (K)": float(np.median(T)),
                   "median sigma ours (K)": float(np.median(rc["S"][j]))}
            row.update({k.replace("(K)", "model − ours (K)"): v for k, v in _stats(m - T).items()})
            rows.append(row)
    with open(out / "gsm16_refit_vs_ours.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    # against the TRIS ring TODs themselves (step 2), where TRIS has data
    data = pipeline.load_ring_tods(config)
    trows = []
    for key in [k for k in data["keys"] if k.startswith("TRIS")]:
        f = data["nu"][key]
        d, ok = data["T"][key], np.isfinite(data["T"][key])
        ours = csm.ring_model(vcfg, [f])["T"][0]
        for lab, m in (("ours (curved power law)", ours),
                       ("GSM2016", csm.model_ring_tod(rf["spec_old"], tods_k, f)),
                       ("GSM2016, TRIS-anchored refit", csm.model_ring_tod(rf["spec_new"], tods_k, f))):
            row = {"data set": key, "frequency (MHz)": f, "n samples": int(ok.sum()), "model": lab,
                   "median TRIS (K)": float(np.median(d[ok])), "median sigma TRIS (K)": float(np.median(data["S"][key][ok]))}
            row.update({k.replace("(K)", "model − TRIS (K)"): v for k, v in _stats(m[ok] - d[ok]).items()})
            trows.append(row)
    with open(out / "models_vs_tris.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(trows[0]))
        wr.writeheader()
        wr.writerows(trows)
    summary = paper_summary(config, vcfg, out)
    csm.write_json(out / "manifest.json", {
        "produced_by": "scripts/curved_sky_model/run_curved_sky_model.py --stage model (tables: --stage tables)",
        "written_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "variant_config": os.path.relpath(str(vcfg.path), str(REPO)), "selected_model": pipeline.selected_model(vcfg),
        "grid_mhz": GRID_MHZ, "anchors_mhz": ANCHORS_MHZ, "refit_component": rf["component"], "check_mhz": CHECK_MHZ,
        "check_linear_tod_vs_step7_gsm2016_60mhz_max_rel": check60,
        "support_pixels": support_pixels, "anchor_rows": rf["rows"], "paper_summary": summary})
    print("linear-TOD check vs step 7 at 60 MHz: max relative difference {:.2e}".format(check60))
    print("written", os.path.relpath(str(out), str(REPO)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", choices=["variant", "model", "tables"], required=True)
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args()
    config = load_config(args.config)
    {"variant": stage_variant, "model": stage_model, "tables": stage_tables}[args.stage](config)


if __name__ == "__main__":
    main()
