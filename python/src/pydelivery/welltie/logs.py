"""Well data for the wavelet extractor: readers, log blocking and Backus averaging.

The readers cover the formats used by the Java WaveletExtractor test problems:
LAS 2.0 logs and the simple geoEAS text format (title line, column count,
one column name per line, then rows) used for logs, surveys and checkshots.

Blocking follows the Java code (``DataSegmentor.aggregativeSegment``): starting
from single log samples, adjacent blocks are merged, cheapest first, while the
increase in the within-block sum of squares of the P impedance stays below
``cutoff_scale`` times the variance of the impedance over the logged interval.
Each block then gets Backus-averaged properties (arithmetic density, harmonic
moduli), as in section 2.4 of ``Docs/WaveletExtraction.pdf``.
"""
from __future__ import annotations

import heapq
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

FAKE_VS_FACTOR = 1.7  # Java FundamentalConstants.FAKE_VS_FACTOR: DTshear = 1.7 DT


# ---- readers --------------------------------------------------------------


@dataclass
class LasFile:
    """Curves of a LAS 2.0 file. Null values are replaced by NaN."""

    curves: dict[str, np.ndarray]
    units: dict[str, str]
    well: dict[str, str] = field(default_factory=dict)
    params: dict[str, str] = field(default_factory=dict)

    @property
    def depth_name(self) -> str:
        return next(iter(self.curves))

    def __getitem__(self, key: str) -> np.ndarray:
        return self.curves[key]


def _las_header_line(line: str) -> tuple[str, str, str] | None:
    m = re.match(r"\s*([^.\s]+)\s*\.(\S*)\s*(.*?):", line)
    if not m:
        return None
    return m.group(1).strip(), m.group(2).strip(), m.group(3).strip()


def read_las(path) -> LasFile:
    """Read an unwrapped LAS 2.0 file."""
    section = None
    names: list[str] = []
    units: dict[str, str] = {}
    well: dict[str, str] = {}
    params: dict[str, str] = {}
    null = -999.25
    rows: list[list[float]] = []
    with open(path, errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("~"):
                section = s[1].upper()
                continue
            if section == "A":
                rows.append([float(v) for v in s.split()])
                continue
            parsed = _las_header_line(line)
            if parsed is None:
                continue
            mnem, unit, value = parsed
            if section == "C":
                names.append(mnem)
                units[mnem] = unit
            elif section == "W":
                well[mnem] = value
                if mnem.upper() == "NULL":
                    try:
                        null = float(value)
                    except ValueError:
                        pass
            elif section == "P":
                params[mnem] = value
    data = np.array(rows, dtype=float)
    if data.ndim != 2 or data.shape[1] != len(names):
        raise ValueError(f"{path}: {data.shape} data columns for {len(names)} curves")
    data[np.isclose(data, null)] = np.nan
    return LasFile({n: data[:, i] for i, n in enumerate(names)}, units, well, params)


def read_geoeas(path) -> dict[str, np.ndarray]:
    """Read a geoEAS file: title, number of columns, names, rows."""
    with open(path, errors="replace") as f:
        lines = [ln.strip() for ln in f]
    n_declared = int(lines[1].split()[0])

    def numeric(s: str) -> bool:
        try:
            [float(v) for v in s.split()]
            return bool(s.split())
        except ValueError:
            return False

    # Some files declare more columns than they name; trust the names given.
    names, k = [], 2
    while k < len(lines) and len(names) < n_declared and not numeric(lines[k]):
        if lines[k]:
            names.append(lines[k].split()[0])
        k += 1
    n = len(names)
    rows = [ln.split() for ln in lines[k:] if ln]
    data = np.array([[float(v) for v in r[:n]] for r in rows if len(r) >= n], dtype=float)
    return {name: data[:, i] for i, name in enumerate(names)}


def sonic_to_velocity(dt: np.ndarray, unit: str) -> np.ndarray:
    """P or S velocity (m/s, or ft/s for depths in feet) from a sonic log."""
    u = unit.lower().replace(" ", "")
    if u in ("us/m", "usec/m", "us/metre"):
        scale = 1e6
    elif u in ("s/m",):
        scale = 1.0
    else:  # us/ft and unknown: depth units follow the log, as in the Java code
        scale = 1e6
    with np.errstate(divide="ignore", invalid="ignore"):
        v = scale / np.asarray(dt, dtype=float)
    v[~np.isfinite(v) | (v <= 0)] = np.nan
    return v


# ---- the logs of one well -------------------------------------------------


@dataclass
class WellLogs:
    """Logs of one well on a true-vertical-depth axis.

    ``z`` is TVD (the same datum as the time-to-depth knots), ``vp``/``vs`` in
    length units per second and ``rho`` in any consistent unit.  ``md`` is
    kept for display.
    """

    z: np.ndarray
    vp: np.ndarray
    vs: np.ndarray
    rho: np.ndarray
    md: np.ndarray | None = None

    def __post_init__(self):
        z = np.asarray(self.z, float)
        good = (np.isfinite(z) & np.isfinite(self.vp) & np.isfinite(self.vs)
                & np.isfinite(self.rho) & (np.asarray(self.vp) > 0)
                & (np.asarray(self.rho) > 0))
        order = np.argsort(z[good])
        self.z = z[good][order]
        self.vp = np.asarray(self.vp, float)[good][order]
        self.vs = np.asarray(self.vs, float)[good][order]
        self.rho = np.asarray(self.rho, float)[good][order]
        if self.md is not None:
            self.md = np.asarray(self.md, float)[good][order]
        if len(self.z) < 2:
            raise ValueError("fewer than two usable log samples")

    def clip(self, zmin: float, zmax: float) -> "WellLogs":
        k = (self.z >= zmin) & (self.z <= zmax)
        md = None if self.md is None else self.md[k]
        return WellLogs(self.z[k], self.vp[k], self.vs[k], self.rho[k], md)

    @property
    def impedance(self) -> np.ndarray:
        return self.vp * self.rho


@dataclass
class BlockedLogs:
    """Blocked (upscaled) logs: block tops ``z_top`` and the base ``z_base``."""

    z_top: np.ndarray
    z_base: float
    vp: np.ndarray
    vs: np.ndarray
    rho: np.ndarray

    @property
    def n(self) -> int:
        return len(self.vp)

    @property
    def z_edges(self) -> np.ndarray:
        return np.append(self.z_top, self.z_base)

    def interface_depths(self) -> np.ndarray:
        """Depths of the internal block boundaries (where reflections occur)."""
        return self.z_top[1:]


def aggregative_segment(x: np.ndarray, cutoff_scale: float = 1.0) -> np.ndarray:
    """Start indices of blocks from bottom-up merging of adjacent segments.

    Two neighbouring blocks with sizes n1, n2 and means m1, m2 increase the
    sum of squares by n1 n2 / (n1 + n2) (m1 - m2)^2 when merged.  Merging
    continues, cheapest first, while that increase is below
    ``cutoff_scale * var(x)``.
    """
    x = np.asarray(x, float)
    n = len(x)
    if n < 2:
        return np.array([0])
    cutoff = cutoff_scale * np.var(x, ddof=1)
    size = np.ones(n)
    total = x.copy()
    prev = np.arange(-1, n - 1)
    nxt = np.arange(1, n + 1)
    nxt[-1] = -1
    alive = np.ones(n, bool)
    version = np.zeros(n, int)

    def cost(i: int, j: int) -> float:
        m1, m2 = total[i] / size[i], total[j] / size[j]
        return size[i] * size[j] / (size[i] + size[j]) * (m1 - m2) ** 2

    heap = [(cost(i, i + 1), i, 0, 0) for i in range(n - 1)]
    heapq.heapify(heap)
    while heap:
        c, i, vi, vj = heapq.heappop(heap)
        if c >= cutoff:
            break
        if not alive[i]:
            continue
        j = nxt[i]
        if j < 0 or not alive[j] or version[i] != vi or version[j] != vj:
            continue
        # merge j into i
        size[i] += size[j]
        total[i] += total[j]
        alive[j] = False
        nxt[i] = nxt[j]
        if nxt[j] >= 0:
            prev[nxt[j]] = i
        version[i] += 1
        if prev[i] >= 0:
            p = prev[i]
            heapq.heappush(heap, (cost(p, i), p, version[p], version[i]))
        if nxt[i] >= 0:
            k = nxt[i]
            heapq.heappush(heap, (cost(i, k), i, version[i], version[k]))
    return np.flatnonzero(alive)


def backus_blocks(logs: WellLogs, starts: np.ndarray) -> BlockedLogs:
    """Backus-average the logs within blocks starting at sample ``starts``.

    Each sample represents the depth interval half-way to its neighbours, so
    irregular sampling is weighted correctly.
    """
    z = logs.z
    mid = 0.5 * (z[1:] + z[:-1])
    edges = np.concatenate([[z[0]], mid, [z[-1]]])
    w = np.diff(edges)
    starts = np.asarray(starts, int)
    ends = np.append(starts[1:], len(z))
    M = logs.rho * logs.vp ** 2
    G = logs.rho * logs.vs ** 2
    vp, vs, rho = [], [], []
    for a, b in zip(starts, ends):
        ww = w[a:b]
        W = ww.sum()
        if W <= 0:
            ww = np.ones(b - a)
            W = ww.sum()
        r = np.sum(ww * logs.rho[a:b]) / W
        m = W / np.sum(ww / M[a:b])
        g = W / np.sum(ww / G[a:b])
        rho.append(r)
        vp.append(np.sqrt(m / r))
        vs.append(np.sqrt(g / r))
    z_top = edges[starts]
    return BlockedLogs(z_top, float(edges[-1]), np.array(vp), np.array(vs), np.array(rho))


def block_logs(logs: WellLogs, cutoff_scale: float = 1.0) -> BlockedLogs:
    """Block the logs on P impedance and Backus-average each block."""
    starts = aggregative_segment(logs.impedance, cutoff_scale)
    return backus_blocks(logs, starts)
