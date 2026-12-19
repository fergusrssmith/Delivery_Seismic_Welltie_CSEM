"""Loaders for the Norton training data set used by the real-data notebooks.

The data are not committed (they are the user's). Point ``NORTON_DIR`` (seismic,
horizons, reference inversion) and ``NORTON_WELLS`` (LAS files) at local copies,
or set the environment variables of the same names.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from pydelivery.io import read_segy
from pydelivery.welltie import WellLogs, read_las

NORTON_DIR = Path(os.environ.get("NORTON_DIR", "/mnt/user-data/uploads/Norton Trainning Data"))
NORTON_WELLS = Path(os.environ.get("NORTON_WELLS", "/mnt/user-data/uploads/Mita"))

STACKS = {  # name: (file, min angle, max angle)
    "near": ("Near_Stack_8_19.sgy", 8.0, 19.0),
    "mid": ("Mid_Stack_19_30.sgy", 19.0, 30.0),
    "far": ("Far_Stack_30_41.sgy", 30.0, 41.0),
}
HORIZONS = ["Seabed", "Mercury", "Ranger", "Big Four", "Manx", "Jubilee", "Atlas"]
WATER_VELOCITY = 1500.0


@dataclass
class Volume:
    """A seismic volume on a regular inline/crossline grid: data[il, xl, t]."""

    data: np.ndarray
    inlines: np.ndarray
    xlines: np.ndarray
    t0: float
    dt: float
    x: np.ndarray   # cdp x, [il, xl]
    y: np.ndarray

    @property
    def times(self) -> np.ndarray:
        return self.t0 + self.dt * np.arange(self.data.shape[-1])

    def trace(self, il: int, xl: int) -> np.ndarray:
        return self.data[np.searchsorted(self.inlines, il), np.searchsorted(self.xlines, xl)]

    def fractional_index(self, x: float, y: float) -> tuple[float, float]:
        """(inline, crossline) of map position (x, y), from an affine fit of the trace headers."""
        I, J = np.meshgrid(self.inlines, self.xlines, indexing="ij")
        A = np.column_stack([self.x.ravel(), self.y.ravel(), np.ones(self.x.size)])
        ci, *_ = np.linalg.lstsq(A, I.ravel().astype(float), rcond=None)
        cj, *_ = np.linalg.lstsq(A, J.ravel().astype(float), rcond=None)
        return float(np.array([x, y, 1.0]) @ ci), float(np.array([x, y, 1.0]) @ cj)

    def trace_at_xy(self, x: float, y: float) -> np.ndarray:
        fi, fj = self.fractional_index(x, y)
        a = np.clip(fi - self.inlines[0], 0, len(self.inlines) - 1.000001)
        b = np.clip(fj - self.xlines[0], 0, len(self.xlines) - 1.000001)
        i, j = int(a), int(b)
        wa, wb = a - i, b - j
        d = self.data
        return ((1 - wa) * (1 - wb) * d[i, j] + wa * (1 - wb) * d[i + 1, j]
                + (1 - wa) * wb * d[i, j + 1] + wa * wb * d[i + 1, j + 1])


@lru_cache(maxsize=None)
def load_volume(filename: str) -> Volume:
    ts = read_segy(NORTON_DIR / filename)
    il, xl = ts.headers["iline"], ts.headers["xline"]
    ui, ux = np.unique(il), np.unique(xl)
    cube = np.zeros((len(ui), len(ux), ts.n_samples), np.float32)
    ii, jj = np.searchsorted(ui, il), np.searchsorted(ux, xl)
    cube[ii, jj] = ts.data
    x = np.zeros((len(ui), len(ux)))
    y = np.zeros_like(x)
    x[ii, jj] = ts.headers["cdpx"]
    y[ii, jj] = ts.headers["cdpy"]
    return Volume(cube, ui, ux, float(ts.t0[0]), ts.dt, x, y)


def load_stack(name: str) -> Volume:
    return load_volume(STACKS[name][0])


@lru_cache(maxsize=None)
def load_horizons() -> dict[str, np.ndarray]:
    """Horizon two-way times in seconds on the seismic grid, [il, xl]."""
    vol = load_stack("near")
    out = {}
    for name in HORIZONS:
        a = np.loadtxt(NORTON_DIR / f"{name}.dat", skiprows=2)
        h = np.full((len(vol.inlines), len(vol.xlines)), np.nan)
        h[np.searchsorted(vol.inlines, a[:, 0].astype(int)), np.searchsorted(vol.xlines, a[:, 1].astype(int))] = a[:, 2] * 1e-3
        out[name] = h
    return out


@dataclass
class NortonWell:
    name: str
    x: float
    y: float
    kb: float
    logs: WellLogs
    las: object
    filled: dict | None = None     # curve -> boolean mask (LAS depth axis) of samples filled by regression

    def curve(self, *names) -> np.ndarray:
        """First curve of the given names, on the LAS depth axis (TVDss)."""
        for n in names:
            if n in self.las.curves:
                return self.las.curves[n]
        raise KeyError(names)


# Log-conditioning regressions used to fill short gaps in Vs and density (fitted to the
# NORTON_2 and NORTON_3 logs below 1500 m, by facies; see norton_inversion.ipynb):
# Vs = a + b Vp for shale (facies 4) and for sand (facies 1 and 2), density = c Vp^d for shale.
FILL_VS = {"shale": (-502.7, 0.6631), "sand": (-1117.4, 0.8886)}
FILL_RHO_SHALE = (115.9, 0.3773)   # kg/m3 from m/s


def load_well(name: str, fill_gaps: bool = True) -> NortonWell:
    """Load a Norton well. With ``fill_gaps`` (the default), samples with a valid Vp but no Vs or
    no density get those from facies regressions, so that a gap in one curve does not delete the
    other curves there. NORTON_2 needs this: it has no Vs over the whole Jubilee sand and no
    density over 2085-2153 m TVDss. The filled samples are recorded in ``well.filled``."""
    las = read_las(NORTON_WELLS / f"{name}.las")
    z = las["DEPT"]                                   # TVDss
    vp = las.curves.get("VP_V", las.curves.get("Vp_conditioned")).copy()
    vs = las.curves.get("VS_V", las.curves.get("VS_raw")).copy()
    rho = las.curves.get("RHO_V", las.curves.get("Rho_conditioned")).copy()
    filled = {"vs": np.zeros(len(z), bool), "rho": np.zeros(len(z), bool)}
    if fill_gaps:
        fac = las.curves.get("Facies_Facies_upd", np.full(len(z), np.nan))
        sand = np.isin(fac, (1, 2))
        need = np.isfinite(vp) & ~np.isfinite(vs)
        a = np.where(sand, FILL_VS["sand"][0], FILL_VS["shale"][0])
        b = np.where(sand, FILL_VS["sand"][1], FILL_VS["shale"][1])
        vs[need] = a[need] + b[need] * vp[need]
        filled["vs"] = need
        need = np.isfinite(vp) & ~np.isfinite(rho)
        # shale relation in kg/m3; the LAS density is in g/cm3
        rho[need] = FILL_RHO_SHALE[0] * vp[need] ** FILL_RHO_SHALE[1] / 1000.0
        filled["rho"] = need
    logs = WellLogs(z, vp, vs, rho, z)
    x = float(las.well.get("XWELL", "nan").split()[0])
    y = float(las.well.get("YWELL", "nan").split()[0])
    kb = float(las.well.get("EDF", "0").split()[0])
    return NortonWell(name, x, y, kb, logs, las, filled)


def sonic_time_depth(logs: WellLogs, t_top: float, spacing: float = 0.05):
    """Pseudo-checkshot from the integrated sonic: knots every ``spacing`` s, hung from t_top at the log top."""
    z, vp = logs.z, logs.vp
    t = t_top + np.concatenate([[0.0], np.cumsum(2 * np.diff(z) / (0.5 * (vp[1:] + vp[:-1])))])
    tk = np.arange(t[0], t[-1], spacing)
    tk = np.append(tk, t[-1])
    zk = np.interp(tk, t, z)
    return zk, tk


def guess_log_top_time(well: NortonWell, seabed_t: float, v_sediment_top: float = 1700.0) -> float:
    """Rough TWT of the log top: water to the seabed, then a linear velocity ramp to the first log value."""
    z_sb = WATER_VELOCITY * seabed_t / 2
    z0, v0 = well.logs.z[0], well.logs.vp[0]
    v_avg = 0.5 * (v_sediment_top + v0)
    return seabed_t + 2 * (z0 - z_sb) / v_avg


def _rokdoc_table(path, n_header: int) -> list[list[str]]:
    rows = []
    for ln in Path(path).read_text().splitlines()[n_header:]:
        parts = ln.split()
        if len(parts) >= 3 and parts[0].upper().startswith("NORTON"):
            rows.append(parts)
    return rows


def _num(s: str) -> float:
    return float(s.replace(",", ""))


@lru_cache(maxsize=None)
def load_checkshots() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """RokDoc checkshot export: well -> (TVDss in m, TWT in s), sorted by depth."""
    out: dict[str, list] = {}
    for p in _rokdoc_table(NORTON_DIR / "Checkshots.txt", 5):
        out.setdefault(p[0], []).append((_num(p[2]), _num(p[3]) * 1e-3))
    res = {}
    for w, v in out.items():
        a = np.array(sorted(v))
        res[w] = (a[:, 0], a[:, 1])
    return res


@lru_cache(maxsize=None)
def load_markers() -> dict[str, dict[str, dict[str, float]]]:
    """RokDoc marker export: well -> marker -> dict(md, tvdkb, tvdss, twt [s]), in depth order."""
    out: dict[str, dict] = {}
    for p in _rokdoc_table(NORTON_DIR / "Markers.txt", 5):
        out.setdefault(p[0], {})[p[1]] = dict(md=_num(p[2]), tvdkb=_num(p[3]), tvdss=_num(p[4]),
                                              twt=_num(p[5]) * 1e-3)
    return {w: dict(sorted(m.items(), key=lambda kv: kv[1]["tvdss"])) for w, m in out.items()}
