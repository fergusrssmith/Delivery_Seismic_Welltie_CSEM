"""Massaging Delivery results into maps and stochastic realisations (after DeliveryMassager).

A Python port of the core of Gunning, Glinsky & White's DeliveryMassager
(``Docs/DeliveryMassager.pdf``). Delivery inverts each trace on its own, so its
posterior samples carry rich *vertical* correlations (between layers and
properties at one trace) but no *lateral* correlation. The massager merges the
two:

1. **Trace statistics.** For every input trace, the median (more robust than
   the mean for truncated quantities such as thickness) and the covariance of
   the chosen layer properties, from the posterior samples (paper section 2).
2. **Trend smoothing** onto the output grid with a moving-average kernel built
   from a "trend-smoothing" variogram (eq. 3). The covariances are smoothed
   with the squared weights, which keeps them positive definite (eq. 5).
3. **Conditioning to wells.** Simple kriging of the well-minus-trend residuals
   adjusts the trend so that it passes through the well values (eqs. 7-9); the
   kriging variance (eq. 10) falls to zero at the wells.
4. **Truncation rules**, applied in the paper's order: net sand <= thickness,
   NG = net sand / thickness, non-negative values, fractions <= 1.
5. **Realisations** by the generalised p-field method (eq. 15): unconditional
   unit-variance Gaussian fields with the "interpolation" variogram, mixed at
   each node by the Cholesky factor of the local smoothed covariance, scaled by
   the kriging standard deviation and added to the trend, then truncated.

Differences from the C code: the output grid is a regular map grid (no
ECLIPSE cornerpoint geometry, faults or segment labels), covariances are
smoothed straight onto the output grid, and the unconditional fields are drawn
by FFT (circulant embedding) instead of sequential simulation, which is exact
for a regular grid. Downscaling ("decoration") is not ported.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


# ---- variograms ------------------------------------------------------------


@dataclass
class Variogram:
    """Unit-sill covariance model with geometric anisotropy.

    ``azimuth`` is the direction of the major range, in degrees clockwise from
    the +y (north) axis, as geologists usually quote it.
    """

    range_major: float
    range_minor: float | None = None
    azimuth: float = 0.0
    kind: str = "exponential"       # "exponential", "gaussian" or "spherical"
    nugget: float = 0.0

    def scaled_distance(self, dx, dy) -> np.ndarray:
        a = np.radians(self.azimuth)
        u = dx * np.sin(a) + dy * np.cos(a)        # along the major direction
        v = dx * np.cos(a) - dy * np.sin(a)
        rmin = self.range_minor or self.range_major
        return np.hypot(u / self.range_major, v / rmin)

    def cov(self, dx, dy) -> np.ndarray:
        h = self.scaled_distance(np.asarray(dx, float), np.asarray(dy, float))
        if self.kind == "exponential":
            c = np.exp(-3 * h)                     # practical range
        elif self.kind == "gaussian":
            c = np.exp(-3 * h ** 2)
        elif self.kind == "spherical":
            c = np.where(h < 1, 1 - 1.5 * h + 0.5 * h ** 3, 0.0)
        else:
            raise ValueError(self.kind)
        return (1 - self.nugget) * c + self.nugget * (h == 0)


# ---- statistics of the Delivery ensemble -----------------------------------


def trace_statistics(samples: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Median (n_traces, P) and covariance (n_traces, P, P) of posterior samples (n_traces, n_samples, P)."""
    med = np.median(samples, axis=1)
    d = samples - samples.mean(axis=1, keepdims=True)
    cov = np.einsum("tsp,tsq->tpq", d, d) / max(samples.shape[1] - 1, 1)
    return med, cov


# ---- the massager ---------------------------------------------------------------


@dataclass
class WellObservation:
    name: str
    x: float
    y: float
    values: dict[str, float]          # property name -> observed value (NaN or missing = not observed)


@dataclass
class MassagedModel:
    names: list[str]
    gx: np.ndarray                    # (nx,) output grid x
    gy: np.ndarray                    # (ny,)
    trend: np.ndarray                 # (ny, nx, P) most-likely maps (conditioned and truncated)
    trend_unconditioned: np.ndarray   # before the well adjustment
    cov: np.ndarray                   # (ny, nx, P, P) smoothed Delivery covariance
    kriging_sd: np.ndarray            # (ny, nx, P) normalised kriging sd (0 at wells, 1 far away)
    mask: np.ndarray                  # (ny, nx) True where the output grid is covered by input traces
    interp_variogram: Variogram
    truncation: dict = field(default_factory=dict)

    def index(self, name: str) -> int:
        return self.names.index(name)

    def sd_map(self, name: str) -> np.ndarray:
        k = self.index(name)
        return self.kriging_sd[..., k] * np.sqrt(np.maximum(self.cov[..., k, k], 0))

    def realisations(self, n: int, rng=None) -> np.ndarray:
        """(n, ny, nx, P) p-field realisations (paper eq. 15), truncated."""
        rng = np.random.default_rng(rng)
        ny, nx, P = self.trend.shape
        L = np.linalg.cholesky(self.cov + 1e-12 * np.eye(P) * np.maximum(1, np.abs(self.cov).max()))
        out = np.empty((n, ny, nx, P))
        dx = float(np.median(np.diff(self.gx))) if nx > 1 else 1.0
        dy = float(np.median(np.diff(self.gy))) if ny > 1 else 1.0
        for i in range(n):
            xi = np.stack([gaussian_field(ny, nx, dx, dy, self.interp_variogram, rng) for _ in range(P)], -1)
            resid = np.einsum("yxpq,yxq->yxp", L, xi)
            out[i] = self.trend + self.kriging_sd * resid
            out[i] = apply_truncation(out[i], self.names, self.truncation)
        out[:, ~self.mask] = np.nan
        return out


def gaussian_field(ny: int, nx: int, dx: float, dy: float, vario: Variogram, rng) -> np.ndarray:
    """Unconditional unit-variance stationary Gaussian field on a regular grid (circulant embedding)."""
    py, px = 2 * ny, 2 * nx
    # signed lags on the periodic (embedding) grid, so anisotropy is respected in all quadrants
    sy = np.where(np.arange(py) <= py // 2, np.arange(py), np.arange(py) - py) * dy
    sx = np.where(np.arange(px) <= px // 2, np.arange(px), np.arange(px) - px) * dx
    C = vario.cov(sx[None, :], sy[:, None])
    lam = np.real(np.fft.fft2(C))
    lam = np.maximum(lam, 0.0)                  # small negative eigenvalues from truncation of the embedding
    w = rng.standard_normal((py, px)) + 1j * rng.standard_normal((py, px))
    f = np.fft.ifft2(np.sqrt(lam) * w) * np.sqrt(py * px)
    field = np.real(f)[:ny, :nx]
    return field


def apply_truncation(m: np.ndarray, names: list[str], rules: dict) -> np.ndarray:
    """Truncation rules (paper section 3.2) on the last axis of ``m``.

    ``rules`` may contain ``thickness``, ``net_sand`` and ``NG`` (names of those
    properties), ``non_negative`` and ``fractions`` (lists of names).
    """
    m = m.copy()
    k = {n: i for i, n in enumerate(names)}
    for n in rules.get("non_negative", []):
        m[..., k[n]] = np.maximum(m[..., k[n]], 0)
    th, ns, ng = rules.get("thickness"), rules.get("net_sand"), rules.get("NG")
    if th and ns:
        m[..., k[ns]] = np.minimum(np.maximum(m[..., k[ns]], 0), np.maximum(m[..., k[th]], 0))
        if ng:
            with np.errstate(divide="ignore", invalid="ignore"):
                m[..., k[ng]] = np.where(m[..., k[th]] > 0, m[..., k[ns]] / m[..., k[th]], 0.0)
    for n in rules.get("fractions", []):
        m[..., k[n]] = np.clip(m[..., k[n]], 0, 1)
    return m


def _kernel_smooth(xi, yi, values, gx, gy, vario: Variogram, n_neighbours: int, power: int = 1,
                   chunk: int = 4096):
    """Moving-average of values (n_in, ...) at output nodes with weights C_sm(r) of the nearest inputs."""
    X, Y = np.meshgrid(gx, gy)
    xo, yo = X.ravel(), Y.ravel()
    out = np.empty((len(xo),) + values.shape[1:])
    nn = min(n_neighbours, len(xi))
    for s in range(0, len(xo), chunk):
        dx = xi[None, :] - xo[s:s + chunk, None]
        dy = yi[None, :] - yo[s:s + chunk, None]
        d2 = dx * dx + dy * dy
        idx = np.argpartition(d2, nn - 1, axis=1)[:, :nn]
        rows = np.arange(len(idx))[:, None]
        W = vario.cov(dx[rows, idx], dy[rows, idx]) ** power
        Wsum = W.sum(axis=1)
        Wsum[Wsum == 0] = np.nan
        v = values[idx]                                   # (chunk, nn, ...)
        out[s:s + chunk] = np.einsum("cn,cn...->c...", W, v) / Wsum.reshape((-1,) + (1,) * (v.ndim - 2))
    return out.reshape((len(gy), len(gx)) + values.shape[1:])


def massage(x: np.ndarray, y: np.ndarray, samples: np.ndarray, names: list[str], gx: np.ndarray,
            gy: np.ndarray, trend_variogram: Variogram, interp_variogram: Variogram,
            wells: list[WellObservation] | None = None, truncation: dict | None = None,
            n_neighbours: int = 50, max_distance: float | None = None) -> MassagedModel:
    """Build the most-likely maps, uncertainty and p-field machinery from Delivery samples.

    ``x``, ``y``: input trace positions (n_in,); ``samples``: (n_in, n_samples, P)
    posterior samples of the properties ``names``; ``gx``, ``gy``: output grid
    axes. Output nodes further than ``max_distance`` from every input trace are
    masked (default: twice the median input spacing).
    """
    truncation = truncation or {}
    med, cov = trace_statistics(samples)
    trend0 = _kernel_smooth(x, y, med, gx, gy, trend_variogram, n_neighbours, power=1)
    C = _kernel_smooth(x, y, cov, gx, gy, trend_variogram, n_neighbours, power=2)
    C = 0.5 * (C + np.swapaxes(C, -1, -2))
    X, Y = np.meshgrid(gx, gy)
    # mask far-away nodes
    if max_distance is None:
        d_in = np.sqrt(np.min(((x[:, None] - x[None]) ** 2 + (y[:, None] - y[None]) ** 2)
                              + np.diag(np.full(len(x), np.inf)), axis=1))
        max_distance = 2 * float(np.median(d_in))
    dmin = np.full(X.shape, np.inf)
    for s in range(0, len(x), 512):
        dmin = np.minimum(dmin, np.min(np.hypot(X[..., None] - x[s:s + 512], Y[..., None] - y[s:s + 512]), -1))
    mask = dmin <= max_distance
    P = len(names)
    trend = trend0.copy()
    ksd = np.ones(trend.shape)
    if wells:
        for p, name in enumerate(names):
            obs = [(w.x, w.y, w.values[name]) for w in wells
                   if name in w.values and np.isfinite(w.values[name])]
            if not obs:
                continue
            ox = np.array([o[0] for o in obs])
            oy = np.array([o[1] for o in obs])
            ov = np.array([o[2] for o in obs])
            # trend at the wells: bilinear from the smoothed map
            tw = np.array([_bilinear(gx, gy, trend0[..., p], a, b) for a, b in zip(ox, oy)])
            K = interp_variogram.cov(ox[:, None] - ox[None], oy[:, None] - oy[None])
            k = interp_variogram.cov(X[..., None] - ox, Y[..., None] - oy)          # (ny, nx, nq)
            wts = np.linalg.solve(K + 1e-10 * np.eye(len(ox)), k.reshape(-1, len(ox)).T).T.reshape(k.shape)
            trend[..., p] = trend0[..., p] + wts @ (ov - tw)
            ksd[..., p] = np.sqrt(np.clip(1 - np.sum(wts * k, axis=-1), 0, 1))
    trend = apply_truncation(trend, names, truncation)
    trend[~mask] = np.nan
    return MassagedModel(list(names), gx, gy, trend, trend0, C, ksd, mask, interp_variogram, truncation)


def _bilinear(gx, gy, Z, x, y) -> float:
    i = np.clip(np.searchsorted(gx, x) - 1, 0, len(gx) - 2)
    j = np.clip(np.searchsorted(gy, y) - 1, 0, len(gy) - 2)
    a = (x - gx[i]) / (gx[i + 1] - gx[i])
    b = (y - gy[j]) / (gy[j + 1] - gy[j])
    a, b = np.clip(a, 0, 1), np.clip(b, 0, 1)
    return float((1 - a) * (1 - b) * Z[j, i] + a * (1 - b) * Z[j, i + 1] + (1 - a) * b * Z[j + 1, i]
                 + a * b * Z[j + 1, i + 1])
