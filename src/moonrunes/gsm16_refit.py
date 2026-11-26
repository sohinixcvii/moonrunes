"""GSM2016 refitted at its 408 MHz anchor to an Irfan-corrected 408 MHz map (the "GSM2016, Irfan refit" sky model).

GSM2016 (Zheng et al. 2017, as distributed by pygdsm) is

    T(p, nu) = c(nu) s(nu) sum_k w_k(nu) M_k(p)        [MJy/sr; c converts to the requested unit]

with six fixed component maps M_k (Synchrotron, CMB, HI, Dust1, Dust2, Free-Free; HEALPix NEST) and the scaling s and
weights w_k tabulated at 29 anchor frequencies, one of them 408 MHz, and interpolated between anchors (PCHIP in
ln nu, pygdsm's default).  The input surveys and the fitting code of GSM2016 are not distributed, so the model cannot
be rebuilt from an Irfan-corrected Haslam map.  This module does the closest thing the distributed model allows:

* the 408 MHz weights of the components in ``free_components`` are re-solved by least squares so that the model
  matches a target 408 MHz map (CMB-removed Rayleigh-Jeans, Galactic) on the pixels with |b| > ``min_abs_b_deg``;
  every other weight, every other anchor and every component map are kept;
* the model at any frequency is then pygdsm's own interpolation through the modified anchor.

Consequences of the method (checked in ``scripts/tests/test_gsm16_refit.py`` and reported in docs/PIPELINE.md):
PCHIP is local, so the change vanishes at and below the 150 MHz anchor and at the 820 MHz anchor; between them it
follows the interpolation, not a physical spectrum.  A uniform offset in the target cannot be absorbed exactly by
non-uniform components, and refitting to the uncorrected map already moves the model (GSM2016 is not tied to Haslam
at 408 MHz), so the effect of the correction alone is the difference from that control fit (``control=True``).
"""
from __future__ import annotations

from typing import Dict, Sequence

import numpy as np

LABELS = ["Synchrotron", "CMB", "HI", "Dust1", "Dust2", "Free-Free"]
ANCHOR_GHZ = 0.408


def _gsm16(resolution: str):
    from pygdsm import GlobalSkyModel16
    return GlobalSkyModel16(freq_unit="MHz", data_unit="TRJ", include_cmb=False, resolution=resolution)


def anchor_refit(target_excess_k_galactic_ring: np.ndarray, offset_k: float, free_components: Sequence[str],
                 min_abs_b_deg: float, fit_nside: int = 64) -> Dict[str, object]:
    """Re-solve GSM2016's 408 MHz weights of ``free_components`` against ``target + offset_k``.

    ``target_excess_k_galactic_ring``: the 408 MHz map, CMB-removed RJ K, Galactic, RING, any nside (brought to
    ``fit_nside`` with hp.ud_grade).  ``offset_k`` is added to it (the Irfan correction: -(8.9 K - T_CMB,RJ(408))).
    The fit uses pygdsm's low-resolution component maps (nside 64), so ``fit_nside`` must be 64.
    Returns the new 408 MHz anchor column, the old one, and fit diagnostics."""
    import healpy as hp
    from pygdsm.gsm16 import K_RJ2MJysr

    if int(fit_nside) != 64:
        raise ValueError("fit_nside must be 64 (pygdsm's low-resolution GSM2016 maps)")
    unknown = [c for c in free_components if c not in LABELS]
    if unknown or not free_components:
        raise ValueError("free_components must be a non-empty subset of {}: {}".format(LABELS, list(free_components)))
    g = _gsm16("low")
    spec = np.asarray(g.spec_nf, dtype=float)
    i408 = int(np.argmin(np.abs(spec[0] - ANCHOR_GHZ)))
    if abs(spec[0, i408] - ANCHOR_GHZ) > 1e-9:
        raise RuntimeError("GSM2016 has no 408 MHz anchor")
    maps = np.asarray(g.map_ni, dtype=float)                                     # (6, npix) NEST
    nside = hp.npix2nside(maps.shape[1])
    amp = spec[1, i408] / K_RJ2MJysr(1.0, ANCHOR_GHZ * 1e9)                      # MJy/sr weight sum -> K RJ
    target = hp.reorder(hp.ud_grade(np.asarray(target_excess_k_galactic_ring, float), nside), r2n=True)
    target = target + float(offset_k)
    theta, _ = hp.pix2ang(nside, np.arange(maps.shape[1]), nest=True)
    mask = np.abs(90.0 - np.degrees(theta)) > float(min_abs_b_deg)
    free = [LABELS.index(c) for c in free_components]
    fixed = [k for k in range(len(LABELS)) if k not in free]
    old = spec[2:, i408].copy()
    y = target - amp * (old[fixed] @ maps[fixed])
    a = (amp * maps[free]).T
    w, *_ = np.linalg.lstsq(a[mask], y[mask], rcond=None)
    new = old.copy()
    new[free] = w
    model = amp * (new @ maps)
    res = (model - target)[mask]
    return {"anchor_old": old, "anchor_new": new, "anchor_index": i408, "free_components": list(free_components),
            "min_abs_b_deg": float(min_abs_b_deg), "offset_k": float(offset_k), "n_fit_pixels": int(mask.sum()),
            "residual_rms_k": float(res.std()), "residual_mean_k": float(res.mean()),
            "weight_change_frac": {LABELS[k]: float(new[k] / old[k] - 1.0) for k in free}}


class RefitGSM16:
    """GSM2016 with a replaced 408 MHz anchor column: ``generate(freq_mhz)`` -> CMB-removed RJ K, Galactic, RING,
    at GSM2016's high resolution (nside 1024), like ``GlobalSkyModel16(data_unit="TRJ", include_cmb=False)``."""

    def __init__(self, anchor_new: np.ndarray, anchor_index: int, resolution: str = "hi"):
        self._g = _gsm16(resolution)
        spec = np.array(self._g.spec_nf, dtype=float)
        spec[2:, int(anchor_index)] = np.asarray(anchor_new, dtype=float)
        self._g.spec_nf = spec

    def generate(self, freq_mhz: float) -> np.ndarray:
        return np.asarray(self._g.generate(float(freq_mhz)), dtype=float)


def refit_from_config(sky_cfg, haslam_excess_k: np.ndarray, control: bool = False) -> Dict[str, object]:
    """The pipeline's refit: ``pipeline.sky_models.gsm16_irfan_refit`` settings, target = the CMB-removed Haslam map
    plus the Irfan offset -(irfan_monopole_k - T_CMB,RJ(408)) (no offset with ``control=True``)."""
    from . import sky_maps

    rcfg = sky_cfg["gsm16_irfan_refit"]
    off = 0.0 if control else -(float(sky_cfg["irfan_monopole_k"]) - float(sky_maps.cmb_rj_k(408.0)))
    return anchor_refit(haslam_excess_k, off, list(rcfg["free_components"]), float(rcfg["min_abs_b_deg"]),
                        int(rcfg["fit_nside"]))


def refit_key(sky_cfg) -> dict:
    """What defines the refit (for cache keys)."""
    rcfg = sky_cfg["gsm16_irfan_refit"]
    return {"free_components": list(rcfg["free_components"]), "min_abs_b_deg": float(rcfg["min_abs_b_deg"]),
            "fit_nside": int(rcfg["fit_nside"]), "irfan_monopole_k": float(sky_cfg["irfan_monopole_k"])}
