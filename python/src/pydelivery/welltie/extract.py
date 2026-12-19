"""Bayesian wavelet extraction (well tie), after Gunning & Glinsky (2006).

This is a Python port of the core of the Java ``WaveletExtractor``
(``Docs/WaveletExtraction.pdf``).  For each candidate wavelet span it finds the
maximum a posteriori (MAP) point of

* the wavelet coefficients ``a_w`` (knots at the coarse "Nyquist" spacing of
  the seismic band, joined by a cubic spline with zero end slopes, so the
  wavelet tapers smoothly to zero at both ends of its span),
* the uncertain time-to-depth knots ``tau`` (checkshots or markers with a time
  uncertainty; "stretch and squeeze"),
* the time-registration shift of the seismic at each well (and stack),
* optionally the AVO angle factor ``B`` for each stack,
* the noise level of each stack (log sigma, with a Jeffreys-type prior),

and approximates the posterior there by a Gaussian (paper Appendix 1).  The
marginal likelihood (Laplace approximation) of each span ranks the spans, so
the answer to "how long is the wavelet?" is a posterior probability, not a
user choice (paper section 4.1).

Differences from the Java code are listed in ``python/docs/WAVELET_EXTRACTION.md``.
The main ones: wells are vertical at the seismic trace used (no lateral
positioning-error parameters), and the seismic at each well is a single trace
(interpolated from a minicube when one is given).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .logs import BlockedLogs, WellLogs, block_logs

SAMPLE_TIME_MAGIC_CONSTANT = 0.253   # dt = 0.253 / f_peak captures 95% of a Ricker-2 signal
BAND_EDGE_FRACTION = 0.95
MEAN_TO_PEAK_FREQUENCY_RATIO_RICKER = 1.124
TYPICAL_REFLECTION_COEFF = 0.1
TYPICAL_PEAK_TO_RMS_SEISMIC_RATIO = 3.0
MISORDER_PENALTY = 100.0            # per ms of time-to-depth knot misordering
LOG_NOISE_PRIOR_SD = 3.0            # weak prior on log(noise), centred on log(RMS amplitude)


# ---- inputs ----------------------------------------------------------------


@dataclass
class StackData:
    """One seismic stack at one well: the trace at the well and its angles.

    The incidence angle is given either Delivery-style, by an offset range,
    a reflector time and a stack velocity (Dix: theta^2 = vp^2 <X^2> /
    (V^4 T^2)), or as an angle range in degrees.
    """

    name: str
    trace: np.ndarray
    t0: float
    dt: float
    min_offset: float | None = None
    max_offset: float | None = None
    reflector_time: float | None = None      # s
    stack_velocity: float | None = None
    min_angle: float | None = None           # degrees
    max_angle: float | None = None
    shift_mean: float = 0.0                  # registration shift prior, s
    shift_sd: float = 0.0

    def __post_init__(self):
        self.trace = np.asarray(self.trace, float)

    @property
    def angle_defined(self) -> bool:
        return self.min_angle is not None

    def theta_sq(self, vp_above: np.ndarray) -> np.ndarray:
        """Mean theta^2 (radians^2) of the stack at each interface."""
        if self.angle_defined:
            a, b = np.radians(self.min_angle), np.radians(self.max_angle)
            m = (b ** 3 - a ** 3) / (3 * (b - a)) if b > a else a * a
            return np.full_like(vp_above, m)
        x0, x1 = self.min_offset or 0.0, self.max_offset or 0.0
        xms = (x1 ** 3 - x0 ** 3) / (3 * (x1 - x0)) if x1 > x0 else x1 * x1
        if xms == 0:
            return np.zeros_like(vp_above)
        vdenom = self.stack_velocity ** 4 * self.reflector_time ** 2 / xms
        return vp_above ** 2 / vdenom

    def sample(self, t: np.ndarray) -> np.ndarray:
        """Trace values at times ``t`` by 4-point Lagrange interpolation."""
        return lagrange_interp(self.trace, self.t0, self.dt, t)


@dataclass
class WellTieData:
    """Everything the extraction needs at one well.

    ``knot_z``/``knot_t``/``knot_sd`` are the time-to-depth knots (TVD, two-way
    time in s, time uncertainty in s): checkshots, markers or a sonic-derived
    pseudo-checkshot.  Knots with zero uncertainty are fixed.
    """

    name: str
    logs: WellLogs
    knot_z: np.ndarray
    knot_t: np.ndarray
    knot_sd: np.ndarray
    stacks: list[StackData]

    def __post_init__(self):
        o = np.argsort(self.knot_z)
        self.knot_z = np.asarray(self.knot_z, float)[o]
        self.knot_t = np.asarray(self.knot_t, float)[o]
        self.knot_sd = np.asarray(self.knot_sd, float)[o]
        if np.any(np.diff(self.knot_t) <= 0) or np.any(np.diff(self.knot_z) <= 0):
            raise ValueError(f"{self.name}: time-to-depth knots are not monotonic")


@dataclass
class ExtractionSettings:
    t_start: float                        # extraction window, s
    t_end: float
    max_precursor: float = 0.05           # s
    max_coda: float = 0.05
    spans: str = "centred"                # "centred", "longest" or "all"
    no_reflections_outside_logs: bool = True   # Java -NLR
    peak_arrival: tuple[float, float] | None = None   # (time, sd) in s, Java --constrain-peak-arrival
    sync_stacks: bool = False             # one registration shift per well for all stacks
    shared_shift: bool = False            # one registration shift for all wells
    vint_sd_fraction: float | None = None  # interval-velocity likelihood, e.g. 0.05
    B_sd: float = 0.0                     # AVO angle factor B ~ N(1, B_sd); 0 = fixed
    blocking_cutoff: float = 1.0
    multi_start: bool = True              # scan registration shifts before optimising
    wavelet_per_stack: bool = False       # separate wavelet coefficients for each stack (same span)
    dt_coarse: float | None = None        # override the spectral estimate of the knot spacing


# ---- small numerical helpers ---------------------------------------------


def lagrange_weights(w: np.ndarray) -> np.ndarray:
    """4-point Lagrange weights for samples at -1, 0, 1, 2 (Abramowitz & Stegun 25.2.13)."""
    w = np.asarray(w, float)
    return np.stack([
        -w * (w - 1) * (w - 2) / 6,
        (w * w - 1) * (w - 2) / 2,
        -w * (w + 1) * (w - 2) / 2,
        w * (w * w - 1) / 6,
    ], axis=-1)


def lagrange_interp(trace: np.ndarray, t0: float, dt: float, t: np.ndarray) -> np.ndarray:
    u = (np.asarray(t, float) - t0) / dt
    i = np.floor(u).astype(int)
    A = lagrange_weights(u - i)
    idx = np.clip(i[..., None] + np.arange(-1, 3), 0, len(trace) - 1)
    return np.sum(A * trace[idx], axis=-1)


def clamped_spline_matrix(xk: np.ndarray, xe: np.ndarray) -> np.ndarray:
    """Matrix S with S @ yk = cubic spline through (xk, yk) with zero end slopes, at xe."""
    xk = np.asarray(xk, float)
    n = len(xk)
    h = np.diff(xk)
    # Solve for second derivatives M: A M = B y (clamped, slopes 0 at both ends)
    A = np.zeros((n, n))
    Bm = np.zeros((n, n))
    A[0, 0], A[0, 1] = 2 * h[0], h[0]
    Bm[0, 0], Bm[0, 1] = -6 / h[0], 6 / h[0]
    for i in range(1, n - 1):
        A[i, i - 1], A[i, i], A[i, i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]
        Bm[i, i - 1] = 6 / h[i - 1]
        Bm[i, i] = -6 / h[i - 1] - 6 / h[i]
        Bm[i, i + 1] = 6 / h[i]
    A[-1, -2], A[-1, -1] = h[-1], 2 * h[-1]
    Bm[-1, -2], Bm[-1, -1] = 6 / h[-1], -6 / h[-1]
    Mmat = np.linalg.solve(A, Bm)          # M = Mmat @ y
    xe = np.asarray(xe, float)
    j = np.clip(np.searchsorted(xk, xe) - 1, 0, n - 2)
    a = (xk[j + 1] - xe) / h[j]
    b = (xe - xk[j]) / h[j]
    S = np.zeros((len(xe), n))
    rows = np.arange(len(xe))
    S[rows, j] += a
    S[rows, j + 1] += b
    c = (a ** 3 - a) * h[j] ** 2 / 6
    d = (b ** 3 - b) * h[j] ** 2 / 6
    S += c[:, None] * Mmat[j] + d[:, None] * Mmat[j + 1]
    return S


def spectral_dt(data: np.ndarray, dt: float) -> tuple[float, float, float]:
    """Knot spacing from the spectrum of a window of seismic (Java estimateWaveletIndependentDT).

    Returns (dt_coarse, f_peak, f_edge): f_peak from the first moment of the
    power spectrum (divided by the Ricker mean/peak ratio 1.124), f_edge the
    95%-energy frequency; dt_coarse = min(0.253 / f_peak, 1 / (2 f_edge)).
    """
    m = len(data)
    n = 1 << int(np.ceil(np.log2(max(m, 2))))
    x = np.zeros(n)
    half = m / 2
    x[:m] = data * (1 - ((np.arange(m) - half) / half) ** 2)   # Welch window
    spec = np.abs(np.fft.rfft(x)) ** 2
    f = np.fft.rfftfreq(n, dt)
    s, ff = spec[1:-1], f[1:-1]
    f_peak = np.sum(s * ff) / np.sum(s) / MEAN_TO_PEAK_FREQUENCY_RATIO_RICKER
    c = np.cumsum(s)
    k = np.searchsorted(c, BAND_EDGE_FRACTION * c[-1])
    f_edge = ff[min(k, len(ff) - 1)]
    return min(SAMPLE_TIME_MAGIC_CONSTANT / f_peak, 1 / (2 * f_edge)), f_peak, f_edge


def candidate_spans(i_min: int, i_max: int, mode: str) -> list[tuple[int, int]]:
    """Wavelet spans (first, last coarse knot index; both knots are zero)."""
    if mode == "longest":
        return [(i_min, i_max)]
    if mode == "centred":
        out = []
        i, j = i_min, i_max
        while j - i >= 1 and i < 0 and j > 0:
            out.append((i, j))
            i, j = i + 1, j - 1
        return out
    if mode == "all":
        return [(i, j) for i in range(i_min, 1) for j in range(i_max, -1, -1) if j - i > 1]
    raise ValueError(f"unknown span mode {mode!r}")


# ---- the extraction problem for one span ----------------------------------


@dataclass
class _Param:
    name: str
    mean: float
    sd: float
    kind: str              # "wavelet", "knot", "shift", "B"
    well: int = -1
    index: int = -1        # knot index, stack index, ...


@dataclass
class _WellCache:
    blocked: BlockedLogs
    z_int: np.ndarray       # interface depths
    R0: list[np.ndarray]    # per stack: normal-incidence term
    R1: list[np.ndarray]    # per stack: theta^2 * gradient term
    t_mis: np.ndarray       # misfit times
    grid_t0: float          # reflectivity grid start
    n_grid: int
    vint_pairs: list[tuple[int, int, float]]   # (knot i, knot i+1, log interval velocity)


class WellTieProblem:
    """Posterior for one wavelet span. Use :func:`extract_wavelet` to run everything."""

    def __init__(self, wells: list[WellTieData], settings: ExtractionSettings, span: tuple[int, int],
                 dt_coarse: float, rms: float, caches: list[_WellCache]):
        self.wells = wells
        self.s = settings
        self.span = span
        self.dtc = dt_coarse
        self.rms = rms
        self.caches = caches
        self.dt = wells[0].stacks[0].dt
        self.n_stacks = len(wells[0].stacks)
        self.n_wavelets = self.n_stacks if settings.wavelet_per_stack else 1
        i0, j0 = span
        self.knot_times = np.arange(i0, j0 + 1) * dt_coarse
        k_lo = int(np.floor(i0 * dt_coarse / self.dt)) + 1
        k_hi = int(np.ceil(j0 * dt_coarse / self.dt)) - 1
        self.lags = np.arange(k_lo, k_hi + 1)
        self.lag_t = self.lags * self.dt
        S = clamped_spline_matrix(self.knot_times, self.lag_t)
        self.S = S[:, 1:-1]                    # the end knots are zero
        dense = np.arange(self.knot_times[0], self.knot_times[-1] + 1e-9, 2e-4)
        self.dense_t = dense
        self.S_dense = clamped_spline_matrix(self.knot_times, dense)[:, 1:-1]
        if settings.peak_arrival is not None:
            th, h = settings.peak_arrival[0], 2e-4
            Sp = clamped_spline_matrix(self.knot_times, np.array([th - h, th, th + h]))[:, 1:-1]
            self._D0 = Sp[1]
            self._D1 = (Sp[2] - Sp[0]) / (2 * h)
            self._D2 = (Sp[2] - 2 * Sp[1] + Sp[0]) / h ** 2
        self.params = self._build_params()
        self.n_m = len(self.params)
        self.mu = np.array([p.mean for p in self.params])
        self.sd = np.array([p.sd for p in self.params])
        self.N_eff = np.zeros(self.n_stacks)
        self.weight = np.sqrt(self.dt / self.dtc)
        for c in caches:
            self.N_eff += self.weight ** 2 * len(c.t_mis)

    # -- parameters --
    def _build_params(self) -> list[_Param]:
        s = self.s
        wav_sd = TYPICAL_PEAK_TO_RMS_SEISMIC_RATIO * self.rms / TYPICAL_REFLECTION_COEFF
        nc = len(self.knot_times) - 2
        if s.wavelet_per_stack:
            ps = [_Param(f"wavelet_{self.wells[0].stacks[j].name}_coeff_{k}", 0.0, wav_sd, "wavelet", index=k)
                  for j in range(self.n_stacks) for k in range(nc)]
        else:
            ps = [_Param(f"wavelet_coeff_{k}", 0.0, wav_sd, "wavelet", index=k) for k in range(nc)]
        for w, well in enumerate(self.wells):
            for k in np.flatnonzero(well.knot_sd > 0):
                ps.append(_Param(f"time_to_depth_knot_{k}_{well.name}", well.knot_t[k], well.knot_sd[k],
                                 "knot", w, k))
        stacks = range(1 if s.sync_stacks else self.n_stacks)
        wells = range(1 if s.shared_shift else len(self.wells))
        for w in wells:
            for j in stacks:
                st = self.wells[w].stacks[j]
                if st.shift_sd > 0:
                    label = "all_wells" if s.shared_shift else self.wells[w].name
                    label += "" if s.sync_stacks else f"_{st.name}"
                    ps.append(_Param(f"t_shift_{label}", st.shift_mean, st.shift_sd, "shift", w, j))
        if s.B_sd > 0:
            for j in range(self.n_stacks):
                ps.append(_Param(f"B_{self.wells[0].stacks[j].name}", 1.0, s.B_sd, "B", -1, j))
        return ps

    @property
    def n_coeffs(self) -> int:
        return len(self.knot_times) - 2

    def coeffs(self, m, j: int = 0) -> np.ndarray:
        """Wavelet coefficients used for stack j."""
        k = j if self.n_wavelets > 1 else 0
        return m[k * self.n_coeffs:(k + 1) * self.n_coeffs]

    def _unpack(self, m):
        a = m[:self.n_coeffs * self.n_wavelets]
        knots = [w.knot_t.copy() for w in self.wells]
        shifts = np.array([[st.shift_mean for st in w.stacks] for w in self.wells], float)
        B = np.ones(self.n_stacks)
        for p, v in zip(self.params, m):
            if p.kind == "knot":
                knots[p.well][p.index] = v
            elif p.kind == "shift":
                ws = range(len(self.wells)) if self.s.shared_shift else [p.well]
                js = range(self.n_stacks) if self.s.sync_stacks else [p.index]
                for w in ws:
                    for j in js:
                        shifts[w, j] = v
            elif p.kind == "B":
                B[p.index] = v
        return a, knots, shifts, B

    def wavelet(self, a: np.ndarray) -> np.ndarray:
        return self.S @ a

    # -- forward model --
    def forward(self, m):
        """Per well and stack: (times, synthetic, observed); plus constraint residuals."""
        a, knots, shifts, B = self._unpack(m)
        wfs = [self.wavelet(self.coeffs(m, j)) for j in range(self.n_stacks)]
        out = []
        cons = []
        for w, (well, c) in enumerate(zip(self.wells, self.caches)):
            kt = knots[w]
            if len(well.knot_sd) and np.any(well.knot_sd > 0):
                mis = np.maximum(0.0, kt[:-1] - kt[1:] + 1e-4)
                cons.append(MISORDER_PENALTY * mis * 1e3)
            kt_sorted = np.maximum.accumulate(kt)
            t_int = _interp_extrap(c.z_int, well.knot_z, kt_sorted)
            # interval velocities
            for i, k, v_log in c.vint_pairs:
                v_mod = 2 * (well.knot_z[k] - well.knot_z[i]) / max(kt_sorted[k] - kt_sorted[i], 1e-6)
                cons.append(np.atleast_1d((v_mod - v_log) / (self.s.vint_sd_fraction * v_log)))
            idx_mis = np.rint((c.t_mis - c.grid_t0) / self.dt).astype(int)
            res = []
            for j, st in enumerate(well.stacks):
                R = c.R0[j] + B[j] * c.R1[j]
                r = _spike_series(t_int, R, c.grid_t0, self.dt, c.n_grid)
                cols = idx_mis[:, None] - self.lags[None, :]
                Rmat = r[np.clip(cols, 0, c.n_grid - 1)] * ((cols >= 0) & (cols < c.n_grid))
                synth = Rmat @ wfs[j]
                obs = st.sample(c.t_mis + shifts[w, j])
                res.append((c.t_mis, synth, obs, Rmat))
            out.append(res)
        if self.s.peak_arrival is not None:
            t_hat, sd = self.s.peak_arrival
            for k in range(self.n_wavelets):
                cons.append(np.atleast_1d(self.peak_offset(self.coeffs(m, k)) / sd))
        return out, (np.concatenate(cons) if cons else np.zeros(0))

    def peak_offset(self, a: np.ndarray) -> float:
        """Offset of the wavelet's main peak from the target time, as a smooth function of a.

        Near a peak of |w| at the target time t^, the Newton estimate -w'(t^)/w''(t^) is the
        offset of that peak, and it is a ratio of two linear functions of the coefficients,
        which keeps the Gauss-Newton optimisation well behaved.  Far from a peak, the offset
        of the largest peak is used instead (piecewise constant, as in the Java code).
        """
        t_hat = self.s.peak_arrival[0]
        w0, w1, w2 = self._D0 @ a, self._D1 @ a, self._D2 @ a
        t_big = self.peak_time(a) - t_hat
        if w0 * w2 < 0 and abs(w0) >= 0.7 * np.max(np.abs(self.S_dense @ a)):
            newton = -w1 / w2
            if abs(newton) < 0.25 * self.dtc + abs(t_big):
                return float(newton)
        return float(t_big)

    def peak_time(self, a: np.ndarray) -> float:
        wd = self.S_dense @ a
        k = int(np.argmax(np.abs(wd)))
        if 0 < k < len(wd) - 1:
            y0, y1, y2 = np.abs(wd[k - 1:k + 2])
            den = y0 - 2 * y1 + y2
            frac = 0.5 * (y0 - y2) / den if den != 0 else 0.0
            return float(self.dense_t[k] + frac * (self.dense_t[1] - self.dense_t[0]))
        return float(self.dense_t[k])

    def residuals(self, m, sigma):
        """Whitened residual vector for fixed noise levels (seismic, prior, constraints)."""
        out, cons = self.forward(m)
        seis = [self.weight * (synth - obs) / sigma[j]
                for res in out for j, (_, synth, obs, _) in enumerate(res)]
        prior = (m - self.mu) / self.sd
        return np.concatenate(seis + [prior, cons])

    def seismic_ss(self, m) -> np.ndarray:
        out, _ = self.forward(m)
        ss = np.zeros(self.n_stacks)
        for res in out:
            for j, (_, synth, obs, _) in enumerate(res):
                ss[j] += self.weight ** 2 * np.sum((synth - obs) ** 2)
        return ss

    def stack_rows(self) -> np.ndarray:
        """Stack index of each seismic residual row (in residuals() order)."""
        rows = []
        for c in self.caches:
            for j in range(self.n_stacks):
                rows.append(np.full(len(c.t_mis), j))
        return np.concatenate(rows)


def _interp_extrap(x, xp, fp):
    y = np.interp(x, xp, fp)
    lo, hi = x < xp[0], x > xp[-1]
    if np.any(lo):
        s = (fp[1] - fp[0]) / (xp[1] - xp[0])
        y[lo] = fp[0] + s * (x[lo] - xp[0])
    if np.any(hi):
        s = (fp[-1] - fp[-2]) / (xp[-1] - xp[-2])
        y[hi] = fp[-1] + s * (x[hi] - xp[-1])
    return y


def _spike_series(t, R, t0, dt, n):
    """Reflection coefficients spread onto a regular grid with 4-point Lagrange weights."""
    r = np.zeros(n)
    u = (t - t0) / dt
    i = np.floor(u).astype(int)
    ok = (i >= 1) & (i < n - 2)
    A = lagrange_weights(u[ok] - i[ok])
    for k in range(4):
        np.add.at(r, i[ok] - 1 + k, A[:, k] * R[ok])
    return r


# ---- results ----------------------------------------------------------------


@dataclass
class SpanResult:
    """MAP point and Gaussian posterior for one wavelet span."""

    span: tuple[int, int]
    names: list[str]
    m: np.ndarray                    # MAP of non-noise parameters
    log_sigma: np.ndarray            # MAP log noise per stack
    cov: np.ndarray                  # posterior covariance of [m, log_sigma]
    log_evidence: float
    problem: WellTieProblem
    probability: float = 0.0
    converged: bool = True

    @property
    def n_coeffs(self) -> int:
        return self.problem.n_coeffs

    def _block(self, stack: int) -> slice:
        k = stack if self.problem.n_wavelets > 1 else 0
        return slice(k * self.n_coeffs, (k + 1) * self.n_coeffs)

    def wavelet_for(self, stack: int = 0) -> np.ndarray:
        return self.problem.wavelet(self.m[self._block(stack)])

    def wavelet_sd_for(self, stack: int = 0) -> np.ndarray:
        S, b = self.problem.S, self._block(stack)
        C = self.cov[b, b]
        return np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", S, C, S), 0))

    @property
    def noise(self) -> np.ndarray:
        return np.exp(self.log_sigma)

    @property
    def wavelet_t(self) -> np.ndarray:
        return self.problem.lag_t

    @property
    def wavelet(self) -> np.ndarray:
        return self.wavelet_for(0)

    @property
    def wavelet_sd(self) -> np.ndarray:
        return self.wavelet_sd_for(0)

    @property
    def sd(self) -> np.ndarray:
        return np.sqrt(np.maximum(np.diag(self.cov), 0))

    def value(self, name: str) -> float:
        return float(self.m[self.names.index(name)])

    def ties(self):
        """Per well, per stack: dict(t, synthetic, observed, residual)."""
        out, _ = self.problem.forward(self.m)
        return [[dict(t=t, synthetic=s, observed=o, residual=o - s) for t, s, o, _ in res] for res in out]

    def pep(self) -> np.ndarray:
        """Proportion of energy predicted per stack (= squared cross-correlation, Appendix 7)."""
        num = np.zeros(self.problem.n_stacks)
        den = np.zeros(self.problem.n_stacks)
        for res in self.ties():
            for j, d in enumerate(res):
                num[j] += np.sum(d["residual"] ** 2)
                den[j] += np.sum(d["observed"] ** 2)
        return 1 - num / den

    def table(self):
        """Parameter table like Java's MLparameters file (list of dicts)."""
        rows = []
        for k, p in enumerate(self.problem.params):
            rows.append(dict(property=p.name, prior_mean=p.mean, prior_sd=p.sd, MAP=self.m[k],
                             posterior_sd=self.sd[k], shift_in_prior_sds=(self.m[k] - p.mean) / p.sd))
        for j in range(self.problem.n_stacks):
            k = self.problem.n_m + j
            rows.append(dict(property=f"noise_{self.problem.wells[0].stacks[j].name}", prior_mean=np.nan,
                             prior_sd=np.nan, MAP=self.noise[j],
                             posterior_sd=self.noise[j] * self.sd[k], shift_in_prior_sds=np.nan))
        return rows

    def sample(self, n: int, rng=None) -> np.ndarray:
        rng = np.random.default_rng(rng)
        mean = np.concatenate([self.m, self.log_sigma])
        L = np.linalg.cholesky(self.cov + 1e-15 * np.eye(len(mean)))
        return mean + rng.standard_normal((n, len(mean))) @ L.T

    def wavelet_realisations(self, n: int, rng=None, stack: int = 0) -> np.ndarray:
        x = self.sample(n, rng)
        return x[:, self._block(stack)] @ self.problem.S.T


@dataclass
class ExtractionResult:
    spans: list[SpanResult]
    dt_coarse: float
    f_peak: float
    f_edge: float
    rms: float
    blocked: list[BlockedLogs] = field(default_factory=list)

    @property
    def most_likely(self) -> SpanResult:
        return max(self.spans, key=lambda r: r.log_evidence)

    def probabilities(self) -> np.ndarray:
        return np.array([r.probability for r in self.spans])

    def wavelet_realisations(self, n: int, rng=None, stack: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """Draws from the full posterior over spans and coefficients, on a common time axis."""
        rng = np.random.default_rng(rng)
        t_all = np.unique(np.concatenate([r.wavelet_t for r in self.spans]))
        out = np.zeros((n, len(t_all)))
        k = rng.choice(len(self.spans), size=n, p=self.probabilities())
        for i, r in enumerate(self.spans):
            sel = np.flatnonzero(k == i)
            if len(sel):
                w = r.wavelet_realisations(len(sel), rng, stack)
                cols = np.searchsorted(t_all, r.wavelet_t)
                out[np.ix_(sel, cols)] = w
        return t_all, out

    def to_traceset(self, span: SpanResult | None = None, stack: int = 0):
        """Most-likely (or given) wavelet as a pydelivery TraceSet (t0 < 0), ready for write_traces."""
        from ..io import TraceSet
        r = span or self.most_likely
        return TraceSet(r.wavelet_for(stack)[None, :], r.problem.dt, np.array([r.wavelet_t[0]]))

    def summary(self) -> str:
        lines = [f"knot spacing {1e3 * self.dt_coarse:.2f} ms (f_peak {self.f_peak:.1f} Hz, "
                 f"95% band edge {self.f_edge:.1f} Hz); RMS amplitude {self.rms:.4g}",
                 f"{'span (ms)':>16} {'knots':>5} {'log evidence':>13} {'P(span)':>8}  noise per stack"]
        for r in self.spans:
            a, b = r.span
            lines.append(f"{1e3 * a * self.dt_coarse:7.1f} {1e3 * b * self.dt_coarse:7.1f}  {r.n_coeffs:5d} "
                         f"{r.log_evidence:13.2f} {r.probability:8.3f}  "
                         + " ".join(f"{v:.4g}" for v in r.noise))
        return "\n".join(lines)


# ---- optimisation -----------------------------------------------------------


def _jacobian(f, x, f0, steps):
    J = np.empty((len(f0), len(x)))
    for k in range(len(x)):
        xp = x.copy()
        xp[k] += steps[k]
        J[:, k] = (f(xp) - f0) / steps[k]
    return J


def _lm(f, x0, steps, n_iter=200, tol=1e-10):
    x = x0.copy()
    r = f(x)
    cost = 0.5 * r @ r
    lam = 1e-3
    small = 0
    rel = 1.0
    for _ in range(n_iter):
        J = _jacobian(f, x, r, steps)
        g = J.T @ r
        H = J.T @ J
        improved = False
        for _ in range(12):
            A = H + lam * np.diag(np.diag(H) + 1e-12)
            try:
                dx = -np.linalg.solve(A, g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            xn = x + dx
            rn = f(xn)
            cn = 0.5 * rn @ rn
            if cn < cost:
                rel = (cost - cn) / max(cost, 1e-300)
                x, r, cost = xn, rn, cn
                lam = max(lam / 3, 1e-9)
                improved = True
                break
            lam *= 4
        if not improved:
            break
        small = small + 1 if rel < tol else 0
        if small >= 3:
            break
    return x, r


def _update_log_sigma(ss, N, mu, sd, u0):
    u = u0.copy()
    for _ in range(50):
        e = np.exp(-2 * u)
        g = -ss * e + N + (u - mu) / sd ** 2
        h = 2 * ss * e + 1 / sd ** 2
        du = -g / h
        u += du
        if np.max(np.abs(du)) < 1e-10:
            break
    return u


def _solve_span(prob: WellTieProblem, m0: np.ndarray) -> SpanResult:
    mu_u = np.full(prob.n_stacks, np.log(prob.rms))
    sd_u = LOG_NOISE_PRIOR_SD
    ss = prob.seismic_ss(m0)
    u = 0.5 * np.log(np.maximum(ss, 1e-30) / prob.N_eff)
    m = m0.copy()
    steps = np.maximum(1e-3 * prob.sd, 1e-7)
    converged = False
    for _ in range(30):
        sigma = np.exp(u)
        m, _ = _lm(lambda x: prob.residuals(x, sigma), m, steps)
        ss = prob.seismic_ss(m)
        u_new = _update_log_sigma(ss, prob.N_eff, mu_u, sd_u, u)
        if np.max(np.abs(u_new - u)) < 1e-6:
            u = u_new
            converged = True
            break
        u = u_new
    sigma = np.exp(u)
    f = lambda x: prob.residuals(x, sigma)
    r = f(m)
    X = _jacobian(f, m, r, steps)
    rows = prob.stack_rows()
    n_seis = len(rows)
    nm, ns = prob.n_m, prob.n_stacks
    H = np.zeros((nm + ns, nm + ns))
    H[:nm, :nm] = X.T @ X
    for j in range(ns):
        sel = np.flatnonzero(rows == j)
        rj = r[sel]
        H[nm + j, nm + j] = 2 * rj @ rj + 1 / sd_u ** 2
        cross = -2 * X[sel].T @ rj
        H[:nm, nm + j] = cross
        H[nm + j, :nm] = cross
    cov = np.linalg.inv(H)
    cov = 0.5 * (cov + cov.T)
    # negative log posterior with full normalisation
    F = (0.5 * r @ r + np.sum(prob.N_eff * u) + 0.5 * np.sum(((u - mu_u) / sd_u) ** 2)
         + 0.5 * np.sum(np.log(2 * np.pi * prob.sd ** 2)) + 0.5 * ns * np.log(2 * np.pi * sd_u ** 2)
         + 0.5 * np.sum(prob.N_eff) * np.log(2 * np.pi))
    sign, logdet = np.linalg.slogdet(2 * np.pi * cov)
    log_ev = -F + 0.5 * logdet
    del n_seis
    return SpanResult(prob.span, [p.name for p in prob.params], m, u, cov, float(log_ev), prob,
                      converged=converged)


def _initial_point(prob: WellTieProblem, multi_start: bool, warm: dict | None = None) -> np.ndarray:
    """Prior means (or ``warm`` values of non-wavelet parameters), with registration
    shifts scanned and the wavelet solved linearly."""
    m = prob.mu.copy()
    if warm:
        for k, p in enumerate(prob.params):
            if p.name in warm:
                m[k] = warm[p.name]
        multi_start = False
    nc = prob.n_coeffs
    nW = nc * prob.n_wavelets
    shift_idx = [k for k, p in enumerate(prob.params) if p.kind == "shift"]

    def linear_wavelet(m):
        out, _ = prob.forward(m)
        a_all, ss = [], 0.0
        groups = [list(range(prob.n_stacks))] if prob.n_wavelets == 1 else [[j] for j in range(prob.n_stacks)]
        for js in groups:
            G = np.concatenate([res[j][3] @ prob.S for res in out for j in js])
            d = np.concatenate([res[j][2] for res in out for j in js])
            lam = 1e-6 * np.trace(G.T @ G) / nc
            a = np.linalg.solve(G.T @ G + lam * np.eye(nc), G.T @ d)
            a_all.append(a)
            ss += np.sum((G @ a - d) ** 2) / max(np.var(d), 1e-300)
        return np.concatenate(a_all), ss

    a, best = linear_wavelet(m)
    m[:nW] = a
    if multi_start and shift_idx:
        for _ in range(2):
            for k in shift_idx:
                p = prob.params[k]
                grid = p.mean + np.arange(-2 * p.sd, 2 * p.sd + 1e-12, prob.dt / 4)
                vals = []
                n_eff = np.sum(prob.N_eff)
                for v in grid:
                    mm = m.copy()
                    mm[k] = v
                    a_lin, ss = linear_wavelet(mm)
                    mm[:nW] = a_lin
                    # profile objective: noise-marginal misfit + shift prior + wavelet-timing constraint
                    score = 0.5 * n_eff * np.log(ss) + 0.5 * ((v - p.mean) / p.sd) ** 2
                    if prob.s.peak_arrival is not None:
                        t_hat, sd = prob.s.peak_arrival
                        score += sum(0.5 * (prob.peak_offset(prob.coeffs(mm, j)) / sd) ** 2
                                     for j in range(prob.n_wavelets))
                    vals.append(score)
                m[k] = grid[int(np.argmin(vals))]
                m[:nW] = linear_wavelet(m)[0]
    return m


# ---- driver -------------------------------------------------------------


def _prepare(wells, s, dtc):
    caches = []
    blocked_all = []
    reach_lo = s.max_coda + 4 * dtc
    reach_hi = s.max_precursor + 4 * dtc
    for well in wells:
        st0 = well.stacks[0]
        # log interval to block: what maps into the window, plus the wavelet reach and 4 sd of time error
        sd_max = 4 * max(np.max(well.knot_sd), max(st.shift_sd for st in well.stacks))
        t_lo, t_hi = s.t_start - reach_lo - sd_max, s.t_end + reach_hi + sd_max
        z_lo, z_hi = _interp_extrap(np.array([t_lo, t_hi]), well.knot_t, well.knot_z)
        logs = well.logs.clip(z_lo, z_hi)
        blocked = block_logs(logs, s.blocking_cutoff)
        blocked_all.append(blocked)
        z_int = blocked.interface_depths()
        vp1, vp2 = blocked.vp[:-1], blocked.vp[1:]
        vs1, vs2 = blocked.vs[:-1], blocked.vs[1:]
        r1, r2 = blocked.rho[:-1], blocked.rho[1:]
        vp, vs, rho = (vp1 + vp2) / 2, (vs1 + vs2) / 2, (r1 + r2) / 2
        dvp, dvs, drho = vp2 - vp1, vs2 - vs1, r2 - r1
        A = 0.5 * (drho / rho + dvp / vp)
        G = 0.5 * dvp / vp - 2 * (vs / vp) ** 2 * (drho / rho + 2 * dvs / vs)
        R0 = [A for _ in well.stacks]
        R1 = [st.theta_sq(vp1) * G for st in well.stacks]
        dt = st0.dt
        # misfit window
        t_logs = _interp_extrap(np.array([logs.z[0], logs.z[-1]]), well.knot_z, well.knot_t)
        lo, hi = s.t_start, s.t_end
        if s.no_reflections_outside_logs:
            # the tie can only be judged where there is log (Java: S_true = 0 outside the log span)
            lo, hi = max(lo, t_logs[0]), min(hi, t_logs[1])
        else:
            lo = max(lo, t_logs[0] + s.max_coda)
            hi = min(hi, t_logs[1] - s.max_precursor)
        trace_t_end = min(st.t0 + (len(st.trace) - 3) * st.dt for st in well.stacks)
        trace_t_start = max(st.t0 + st.dt for st in well.stacks)
        lo, hi = max(lo, trace_t_start + 0.05), min(hi, trace_t_end - 0.05)
        n0 = np.ceil((lo - st0.t0) / dt)
        n1 = np.floor((hi - st0.t0) / dt)
        t_mis = st0.t0 + dt * np.arange(n0, n1 + 1)
        if len(t_mis) < 10:
            raise ValueError(f"{well.name}: extraction window has only {len(t_mis)} samples")
        grid_t0 = t_mis[0] - reach_lo - dt * 4
        n_grid = int(np.ceil((t_mis[-1] + reach_hi + 4 * dt - grid_t0) / dt)) + 1
        # interval velocities between knot pairs fully covered by the logs
        pairs = []
        if s.vint_sd_fraction:
            for i in range(len(well.knot_z) - 1):
                za, zb = well.knot_z[i], well.knot_z[i + 1]
                if za >= well.logs.z[0] and zb <= well.logs.z[-1]:
                    k = (well.logs.z >= za) & (well.logs.z <= zb)
                    if k.sum() > 2:
                        slow = np.trapezoid(1 / well.logs.vp[k], well.logs.z[k])
                        pairs.append((i, i + 1, (well.logs.z[k][-1] - well.logs.z[k][0]) / slow))
        caches.append(_WellCache(blocked, z_int, R0, R1, t_mis, grid_t0, n_grid, pairs))
    return caches, blocked_all


def extract_wavelet(wells: list[WellTieData], settings: ExtractionSettings, verbose: bool = False
                    ) -> ExtractionResult:
    """Run the multi-span Bayesian wavelet extraction."""
    s = settings
    n_st = {len(w.stacks) for w in wells}
    if len(n_st) != 1:
        raise ValueError("every well needs the same stacks")
    # spectral knot spacing and typical amplitude, from the first stack in the window
    dts, fps, fes, sq, nn = [], [], [], 0.0, 0
    for w in wells:
        st = w.stacks[0]
        i0 = max(0, int((s.t_start - st.t0) / st.dt))
        i1 = min(len(st.trace), int((s.t_end - st.t0) / st.dt))
        d = st.trace[i0:i1]
        if len(d) < 64:
            pad = (64 - len(d)) // 2 + 1
            d = st.trace[max(0, i0 - pad):min(len(st.trace), i1 + pad)]
        a, b, c = spectral_dt(d, st.dt)
        dts.append(a), fps.append(b), fes.append(c)
        sq += np.sum(d ** 2)
        nn += len(d)
    dtc = s.dt_coarse or float(np.mean(dts))
    dtc = max(dtc, wells[0].stacks[0].dt)
    rms = float(np.sqrt(sq / nn))
    i_min = -int(abs(s.max_precursor / dtc) + 1e-9)
    i_max = int(abs(s.max_coda / dtc) + 1e-9)
    caches, blocked = _prepare(wells, s, dtc)
    results = []
    warm = None
    for span in candidate_spans(i_min, i_max, s.spans):
        prob = WellTieProblem(wells, s, span, dtc, rms, caches)
        r = _solve_span(prob, _initial_point(prob, s.multi_start))
        if warm is not None:
            # continuation from the previous span's timing parameters: keep the better optimum
            r2 = _solve_span(prob, _initial_point(prob, False, warm))
            if r2.log_evidence > r.log_evidence:
                r = r2
        warm = {n: v for n, v, p in zip(r.names, r.m, prob.params) if p.kind != "wavelet"}
        if verbose:
            print(f"span {span}: log evidence {r.log_evidence:.2f}, noise {np.round(r.noise, 4)}")
        results.append(r)
    lz = np.array([r.log_evidence for r in results])
    p = np.exp(lz - lz.max())
    p /= p.sum()
    for r, pk in zip(results, p):
        r.probability = float(pk)
    return ExtractionResult(results, dtc, float(np.mean(fps)), float(np.mean(fes)), rms, blocked)
