"""The GSM2016 anchor refit (src/moonrunes/gsm16_refit.py): it recovers GSM2016's own 408 MHz weights from GSM2016's
own 408 MHz map, it is linear in the offset, and through pygdsm's PCHIP interpolation it leaves GSM2016 unchanged at
and below the 150 MHz anchor and at the 820 MHz anchor.  Uses pygdsm's GSM2016 data (downloaded on first use)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
hp = pytest.importorskip("healpy")
pytest.importorskip("pygdsm")

from moonrunes import gsm16_refit  # noqa: E402


@pytest.fixture(scope="module")
def gsm16_408_low():
    return np.asarray(gsm16_refit._gsm16("low").generate(408.0), dtype=float)          # RING, nside 64


def test_recovers_own_weights(gsm16_408_low):
    r = gsm16_refit.anchor_refit(gsm16_408_low, 0.0, ["Synchrotron"], min_abs_b_deg=20.0)
    assert r["anchor_new"] == pytest.approx(r["anchor_old"], rel=1e-5)
    assert r["residual_rms_k"] < 1e-3


def test_linear_in_offset(gsm16_408_low):
    free = ["Synchrotron", "Free-Free"]
    w0 = gsm16_refit.anchor_refit(gsm16_408_low, 0.0, free, 20.0)["anchor_new"]
    w1 = gsm16_refit.anchor_refit(gsm16_408_low, -3.0, free, 20.0)["anchor_new"]
    w2 = gsm16_refit.anchor_refit(gsm16_408_low, -6.0, free, 20.0)["anchor_new"]
    assert w2 - w0 == pytest.approx(2.0 * (w1 - w0), rel=1e-6, abs=1e-12)


def test_change_is_local_to_the_anchor(gsm16_408_low):
    r = gsm16_refit.anchor_refit(gsm16_408_low, -6.184, ["Synchrotron"], 20.0)
    base, refit = gsm16_refit._gsm16("low"), gsm16_refit.RefitGSM16(r["anchor_new"], r["anchor_index"], "low")
    for f in (60.0, 80.0, 150.0, 820.0):
        assert np.allclose(refit.generate(f), base.generate(f), rtol=1e-6, atol=1e-6), f
    assert np.mean(refit.generate(408.0) - base.generate(408.0)) < -1.0


def test_rejects_bad_settings(gsm16_408_low):
    with pytest.raises(ValueError):
        gsm16_refit.anchor_refit(gsm16_408_low, 0.0, ["Dust3"], 20.0)
    with pytest.raises(ValueError):
        gsm16_refit.anchor_refit(gsm16_408_low, 0.0, ["Synchrotron"], 20.0, fit_nside=32)
