"""Tests of the Bayesian wavelet extractor (pydelivery.welltie)."""
from pathlib import Path

import numpy as np
import pytest

from pydelivery.io import read_su
from pydelivery.welltie import (ExtractionSettings, StackData, WellLogs, WellTieData, block_logs,
                                extract_wavelet, load_java_extraction)
from pydelivery.welltie.extract import candidate_spans, clamped_spline_matrix, lagrange_interp
from pydelivery.welltie.logs import aggregative_segment

ROOT = Path(__file__).resolve().parents[2]
SSR = ROOT / "au/csiro/JamesGunning/Tests/WaveletExtractorTests/SimpleSingleReflection"


def test_clamped_spline_reproduces_knots_and_zero_end_slopes():
    xk = np.linspace(-3, 3, 7)
    yk = np.array([0, 1, -2, 3, 0.5, -1, 0])
    S = clamped_spline_matrix(xk, xk)
    assert np.allclose(S @ yk, yk)
    eps = 1e-5
    S2 = clamped_spline_matrix(xk, np.array([xk[0] + eps, xk[-1] - eps]))
    assert np.allclose((S2 @ yk - yk[[0, -1]]) / eps, 0, atol=1e-3)


def test_lagrange_interp_is_exact_for_cubics():
    t0, dt = 0.0, 0.004
    t = t0 + dt * np.arange(50)
    f = lambda x: 3 * x ** 3 - x ** 2 + 2 * x - 1
    tq = np.linspace(0.01, 0.18, 17)
    assert np.allclose(lagrange_interp(f(t), t0, dt, tq), f(tq))


def test_aggregative_segment_finds_steps():
    rng = np.random.default_rng(0)
    x = np.concatenate([np.full(100, 1.0), np.full(80, 3.0), np.full(120, 2.0)]) + 0.01 * rng.standard_normal(300)
    starts = aggregative_segment(x, 1.0)
    assert set(starts) == {0, 100, 180}


def test_centred_spans():
    assert candidate_spans(-3, 3, "centred") == [(-3, 3), (-2, 2), (-1, 1)]
    assert candidate_spans(-3, 3, "longest") == [(-3, 3)]


def _single_interface_problem(noise=0.0, seed=1):
    """One reflection (R ~ 0.1) in a straight hole, imaged with a Ricker wavelet."""
    z = np.arange(1000.5, 3000.0, 1.0)   # samples straddle the step, so the block edge is at 2000 m
    vp = np.where(z < 2000, 2500.0, 3000.0)
    rho = np.where(z < 2000, 2.2, 2.4)
    logs = WellLogs(z, vp, vp / 1.8, rho)
    # straight time-depth: t = 2 z / 2500 above 2000 m
    zk = np.array([1000.0, 2000.0, 3000.0])
    tk = np.array([0.8, 1.6, 1.6 + 2 * 1000 / 3000])
    dt = 0.004
    t = np.arange(0, 3.0, dt)
    f = 25.0
    tau = t - 1.6
    w = (1 - 2 * (np.pi * f * tau) ** 2) * np.exp(-(np.pi * f * tau) ** 2)
    R = 0.5 * ((2.4 - 2.2) / 2.3 + (3000 - 2500) / 2750)
    trace = R * w + noise * np.random.default_rng(seed).standard_normal(len(t))
    st = StackData("near", trace, 0.0, dt, min_angle=0.0, max_angle=0.0, shift_sd=0.0)
    well = WellTieData("w", logs, zk, tk, np.zeros(3), [st])
    # The default knot spacing (0.253 / f_peak, from the Java code) is too coarse for a sharp
    # Ricker; fix it so the spline can represent the wavelet.
    s = ExtractionSettings(t_start=1.4, t_end=1.8, max_precursor=0.08, max_coda=0.08, dt_coarse=0.005)
    return well, s, R, f


def test_noise_free_single_reflection_recovers_ricker():
    well, s, R, f = _single_interface_problem()
    res = extract_wavelet([well], s)
    r = res.most_likely
    tw = r.wavelet_t
    true = (1 - 2 * (np.pi * f * tw) ** 2) * np.exp(-(np.pi * f * tw) ** 2)
    assert np.max(np.abs(r.wavelet - true)) < 0.03
    assert r.pep()[0] > 0.999
    # the evidence should not choose the shortest spans for a long, clean wavelet
    assert r.n_coeffs >= 5


def test_registration_shift_is_recovered():
    well, s, R, f = _single_interface_problem(noise=0.002)
    shifted = StackData("near", np.roll(well.stacks[0].trace, 2), 0.0, 0.004, min_angle=0, max_angle=0,
                        shift_sd=0.012)   # data delayed by 8 ms
    well.stacks[0] = shifted
    s.peak_arrival = (0.0, 0.001)
    res = extract_wavelet([well], s)
    r = res.most_likely
    # The data fix the delay of the wavelet peak (shift + peak time); the soft peak-arrival
    # prior (1 ms) decides how it is split between registration and wavelet timing.
    t_peak = r.problem.peak_time(r.problem.coeffs(r.m))
    assert abs(r.value("t_shift_w_near") + t_peak - 0.008) < 0.0006
    assert abs(t_peak) < 0.0025


@pytest.mark.skipif(not (SSR / "WaveletExtraction.xml").exists(), reason="Java test data not present")
def test_java_single_reflection_example():
    s0 = read_su(SSR / "synth_seis.straight-fake_well.noise=0.stack.1.su")
    true = read_su(SSR / "wavelet.true.su")
    wells, st = load_java_extraction(SSR / "WaveletExtraction.xml",
                                     seismic_override={("fake_well", 0): (s0.data[0], s0.t0[0], s0.dt)})
    res = extract_wavelet(wells, st)
    r = res.most_likely
    tt = true.t0[0] + true.dt * np.arange(true.n_samples)
    w_true = np.interp(r.wavelet_t, tt, true.data[0])
    assert np.max(np.abs(r.wavelet - w_true)) < 0.03
    assert r.probability > 0.9


def test_blocking_preserves_travel_time():
    rng = np.random.default_rng(3)
    z = np.arange(0.0, 500.0, 0.15)
    vp = 2500 + 300 * np.sin(z / 20) + 50 * rng.standard_normal(len(z))
    logs = WellLogs(z, vp, vp / 2, 2.0 + 0.1 * np.cos(z / 30))
    b = block_logs(logs)
    t_fine = np.trapezoid(1 / vp, z)
    t_block = np.sum(np.diff(b.z_edges) / b.vp)
    # Backus averaging is not travel-time preserving exactly, but close for gentle contrasts
    assert abs(t_block - t_fine) / t_fine < 0.01
