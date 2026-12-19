"""Tests of pydelivery.massager (port of DeliveryMassager)."""
import numpy as np

from pydelivery.massager import (Variogram, WellObservation, apply_truncation, gaussian_field, massage,
                                 trace_statistics)


def test_gaussian_field_has_unit_variance_and_correct_correlation():
    rng = np.random.default_rng(0)
    v = Variogram(range_major=30.0, kind="exponential")
    f = np.stack([gaussian_field(64, 64, 1.0, 1.0, v, rng) for _ in range(1500)])
    assert abs(np.mean(f ** 2) - 1) < 0.04            # zero-mean field: E[f^2] = 1
    # correlation at lag 10 along x: exp(-3 * 10 / 30) = 0.37
    c = np.mean(f[:, :, :-10] * f[:, :, 10:])
    assert abs(c - np.exp(-1.0)) < 0.04


def test_anisotropy_direction():
    rng = np.random.default_rng(1)
    v = Variogram(range_major=40.0, range_minor=8.0, azimuth=90.0)   # long range along +x (east)
    f = np.stack([gaussian_field(48, 48, 1.0, 1.0, v, rng) for _ in range(100)])
    cx = np.mean(f[:, :, :-8] * f[:, :, 8:])
    cy = np.mean(f[:, :-8, :] * f[:, 8:, :])
    assert cx > 0.4 and cy < 0.15


def test_truncation_rules():
    names = ["thickness", "net_sand", "NG"]
    m = np.array([[10.0, 12.0, 0.0], [-1.0, 2.0, 0.0], [5.0, 2.5, 0.0]])
    out = apply_truncation(m, names, dict(thickness="thickness", net_sand="net_sand", NG="NG",
                                          non_negative=["thickness"]))
    assert np.allclose(out[:, 1], [10.0, 0.0, 2.5])
    assert np.allclose(out[:, 2], [1.0, 0.0, 0.5])


def _synthetic_inputs(seed=0):
    rng = np.random.default_rng(seed)
    xi, yi = np.meshgrid(np.arange(0, 1000.1, 100), np.arange(0, 1000.1, 100))
    x, y = xi.ravel(), yi.ravel()
    true_th = 20 + 0.01 * x
    true_ns = 0.5 * true_th
    n_s = 400
    th = true_th[:, None] + 3 * rng.standard_normal((len(x), n_s))
    ns = 0.5 * th + 1.0 * rng.standard_normal((len(x), n_s))       # correlated with thickness
    samples = np.stack([th, ns], -1)
    return x, y, samples, true_th


def test_trace_statistics_and_covariance_smoothing():
    x, y, samples, _ = _synthetic_inputs()
    med, cov = trace_statistics(samples)
    assert med.shape == (len(x), 2) and cov.shape == (len(x), 2, 2)
    assert abs(np.mean(cov[:, 0, 0]) - 9) < 1.0
    assert abs(np.mean(cov[:, 0, 1]) - 4.5) < 0.6


def test_massage_honours_wells_and_reproduces_covariance():
    x, y, samples, true_th = _synthetic_inputs()
    gx = np.arange(0, 1000.1, 25)
    gy = np.arange(0, 1000.1, 25)
    wells = [WellObservation("A", 300.0, 400.0, {"thickness": 30.0, "net_sand": 14.0})]
    mm = massage(x, y, samples, ["thickness", "net_sand"], gx, gy,
                 trend_variogram=Variogram(200.0), interp_variogram=Variogram(300.0), wells=wells,
                 truncation=dict(thickness="thickness", net_sand="net_sand", non_negative=["thickness"]))
    i, j = np.searchsorted(gx, 300.0), np.searchsorted(gy, 400.0)
    assert abs(mm.trend[j, i, 0] - 30.0) < 1e-6
    assert mm.kriging_sd[j, i, 0] < 1e-3
    # unconditioned trend is close to the true linear trend away from the edges
    assert np.nanmax(np.abs(mm.trend_unconditioned[8:-8, 8:-8, 0] - (20 + 0.01 * gx[8:-8]))) < 1.5
    r = mm.realisations(60, rng=2)
    far = (slice(30, 38), slice(30, 38))                     # far from the well
    th, ns = r[:, far[0], far[1], 0], r[:, far[0], far[1], 1]
    assert abs(np.var(th - th.mean(0)) - 9) < 2.5
    c = np.mean((th - th.mean(0)) * (ns - ns.mean(0)))
    assert abs(c - 4.5) < 1.5
    # at the well every realisation honours the observation
    assert np.allclose(r[:, j, i, 0], 30.0, atol=1e-4)
