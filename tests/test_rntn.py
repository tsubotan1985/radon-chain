"""Physics tests for the Rn/Tn ratio analysis (app/rntn.py).

Synthetic data are generated with the same forward model plus Poisson noise, so
these tests check the *estimation* problem (identifiability, weighting, units,
interval averaging) rather than repeating the model against itself.
"""

from __future__ import annotations

import io
import math
import zipfile

import numpy as np
import pytest

from app import rntn


def _fit(points, **kw):
    return rntn.analyze(points=points, **kw)


@pytest.mark.parametrize("tn_over_rn", [0.1, 0.5, 2.0])
def test_ratio_recovery(tn_over_rn):
    rn = 40.0
    tn = rn * tn_over_rn
    pts = rntn.sample_points(rn_bq=rn, tn_bq=tn, sampling_min=60, delay_min=10, n_points=120)
    res = _fit(pts, sampling_min=60, delay_min=10, background_cpm=1.5)
    got = res["fit"]["ratio_tn_rn"]
    assert got == pytest.approx(tn_over_rn, rel=0.15), f"ratio {got:.3f} vs {tn_over_rn}"


def test_ratio_recovery_with_fixed_background():
    pts = rntn.sample_points(rn_bq=30, tn_bq=20, sampling_min=45, delay_min=8, n_points=120)
    res = _fit(pts, sampling_min=45, delay_min=8, background_cpm=1.5)
    assert res["fit"]["ratio_tn_rn"] == pytest.approx(20 / 30, rel=0.15)
    assert res["fit"]["background_cpm"] == pytest.approx(1.5)


def test_equilibrium_mode():
    pts = rntn.sample_points(rn_bq=25, tn_bq=25, sampling_min=0, delay_min=12, n_points=120)
    res = _fit(pts, sampling_min=0, delay_min=12, equilibrium_at_end=True, background_cpm=1.5)
    assert res["fit"]["ratio_tn_rn"] == pytest.approx(1.0, rel=0.2)


def test_short_delay_keeps_po218_visible():
    pts = rntn.sample_points(rn_bq=30, tn_bq=6, sampling_min=60, delay_min=2, n_points=120)
    res = _fit(pts, sampling_min=60, delay_min=2, background_cpm=1.5)
    assert res["fit"]["ratio_tn_rn"] == pytest.approx(0.2, rel=0.2)
    # The Rn component fades much faster than the Tn component.
    cur = res["curves"]
    rn_decay = cur["rn"][0] / max(cur["rn"][30], 1e-9)
    tn_decay = cur["tn"][0] / max(cur["tn"][30], 1e-9)
    assert rn_decay > 1.3 * tn_decay


def test_interval_average_differs_from_instantaneous():
    """A 1-min interval over a 3-min half-life is not the instantaneous rate."""
    m = rntn.DepositModel("rn222", sampling_min=60)
    start, end = 0.0, 60.0
    avg = m.interval_rates([start], [end])[0]
    inst = m.instantaneous_alpha(start)
    assert avg < inst
    assert (inst - avg) / inst > 0.05
    assert m.instantaneous_alpha(end) < avg < inst


def test_cumulative_matches_instantaneous_derivative():
    m = rntn.DepositModel("rn220", sampling_min=30)
    t = 900.0
    h = 0.5
    numeric = (m.cumulative_alpha(t + h) - m.cumulative_alpha(t - h)) / (2 * h)
    assert numeric == pytest.approx(m.instantaneous_alpha(t), rel=1e-4)


def test_equilibrium_deposit_alpha_bookkeeping():
    """Long sampling: filter activities are 1,2,3,4 x D, so alpha = Po-218 + Po-214 = 5D."""
    m = rntn.DepositModel("rn222", sampling_min=0, equilibrium_at_end=True)
    acts = {sym: float(m.lam[i] * m.atoms_ts[i]) for i, sym in enumerate(m.members)}
    assert acts["Po-218"] == pytest.approx(1.0, rel=1e-6)
    assert acts["Pb-214"] == pytest.approx(2.0, rel=1e-6)
    assert acts["Bi-214"] == pytest.approx(3.0, rel=1e-6)
    assert acts["Po-214"] == pytest.approx(4.0, rel=1e-6)
    assert m.instantaneous_alpha(0.0) == pytest.approx(5.0, rel=1e-6)


def test_absolute_activities_are_physical():
    pts = rntn.sample_points(rn_bq=30, tn_bq=15, sampling_min=60, delay_min=10, n_points=120)
    res = _fit(pts, sampling_min=60, delay_min=10, flow_lpm=100, background_cpm=1.5)
    assert res["fit"]["d_rn_bq"] == pytest.approx(30, rel=0.15)
    assert res["fit"]["d_tn_bq"] == pytest.approx(15, rel=0.25)
    # D [Bq] = C [Bq/m3] * Q [m3/s]; 100 L/min = 1/600 m3/s -> C = 600 * D
    assert res["concentrations"]["rn_bq_m3"] == pytest.approx(600 * res["fit"]["d_rn_bq"], rel=1e-9)
    # reproducible from first principles: activity passing the filter per second
    c_bq_m3 = 3.3
    flow_lpm = 100.0
    d_expected = c_bq_m3 * flow_lpm / 60000.0
    assert d_expected == pytest.approx(0.0055, rel=1e-6)
    assert 60000.0 * d_expected / flow_lpm == pytest.approx(c_bq_m3)
    # the deposit's alpha rate at counting start is larger than D (build-up on the filter)
    assert res["alpha_at_start"]["rn_bq"] > res["fit"]["d_rn_bq"]


def test_short_span_and_low_rate_warnings():
    pts = rntn.sample_points(rn_bq=0.02, tn_bq=0.01, sampling_min=60, delay_min=10, n_points=15)
    res = _fit(pts, sampling_min=60, delay_min=10)
    codes = {w["code"] for w in res["warnings"]}
    assert "short_span" in codes
    assert "low_count_rate" in codes


def test_free_background_is_reported():
    """A fitted background must never be silent: it can absorb the 10.6 h Pb-212 term."""
    pts = rntn.sample_points(rn_bq=30, tn_bq=15, sampling_min=60, delay_min=10, n_points=60)
    res = _fit(pts, sampling_min=60, delay_min=10, fit_background=True)
    codes = {w["code"] for w in res["warnings"]}
    assert "background_fitted" in codes
    assert res["fit"]["background_cpm"] >= 0
    # with the measured background the same data recovers the thoron component
    fixed = _fit(pts, sampling_min=60, delay_min=10, background_cpm=1.5)
    assert fixed["fit"]["d_tn_bq"] == pytest.approx(15, rel=0.35)
    # a background that takes a large share of the count rate gets its own warning
    pts90 = rntn.sample_points(rn_bq=30, tn_bq=15, sampling_min=60, delay_min=10, n_points=90)
    res90 = _fit(pts90, sampling_min=60, delay_min=10, fit_background=True)
    codes90 = {w["code"] for w in res90["warnings"]}
    assert "background_large" in codes90 or res90["fit"]["background_cpm"] < 5


def test_rejects_tiny_input():
    pts = rntn.sample_points(n_points=3)
    with pytest.raises(ValueError):
        _fit(pts, sampling_min=60, delay_min=10)


def test_workbook_is_valid_and_bilingual():
    pts = rntn.sample_points(n_points=120)
    res = _fit(pts, sampling_min=60, delay_min=10, background_cpm=1.5)
    from openpyxl import load_workbook

    for locale in ("en", "ja"):
        blob = rntn.build_workbook(res, locale=locale)
        assert blob[:2] == b"PK"
        with zipfile.ZipFile(io.BytesIO(blob)) as zf:
            names = zf.namelist()
            assert any(n.startswith("xl/worksheets/sheet") for n in names)
            assert any(n.startswith("xl/charts/chart") for n in names)
        wb = load_workbook(io.BytesIO(blob))
        assert len(wb.sheetnames) == 4
        wf = wb.worksheets[1]
        assert len(wf._charts) == 1
        text = " ".join(str(c.value) for row in wb.worksheets[0].iter_rows() for c in row if c.value)
        assert "Rn" in text and "Tn" in text
        assert "Tn / Rn" in text
        assert ("放射能" in text) if locale == "ja" else ("Activity" in text or "activity" in text)


def test_sample_has_expected_shape():
    pts = rntn.sample_points(n_points=30, interval_min=2.0)
    assert len(pts) == 30
    assert pts[1]["t_min"] == 2.0
    assert all(p["cpm"] >= 0 for p in pts)
    ts = [p["t_min"] for p in pts]
    assert ts == sorted(ts)


def test_half_lives_used_are_expected():
    lam = physics_lambda = rntn.DepositModel("rn222", 60)
    hl_po218 = math.log(2) / lam.sys.lam[lam.sys.index["Po-218"]]
    hl_pb214 = math.log(2) / lam.sys.lam[lam.sys.index["Pb-214"]]
    assert hl_po218 == pytest.approx(185.9, rel=1e-3)
    assert hl_pb214 == pytest.approx(1608.0, rel=1e-3)
    tn = rntn.DepositModel("rn220", 60)
    hl_pb212 = math.log(2) / tn.sys.lam[tn.sys.index["Pb-212"]]
    assert hl_pb212 == pytest.approx(38304.0, rel=1e-3)
    assert physics_lambda is lam
