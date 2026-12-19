"""Read a Java ``WaveletExtraction.xml`` project into :mod:`pydelivery.welltie` inputs.

Supported: LAS or geoEAS logs, geoEAS surveys (MD -> TVD) and checkshots,
SU minicubes (single trace, or a 3-D minicube interpolated bilinearly at the
well's X, Y through an affine fit of the inline/crossline header words), the
offset/velocity/reflector-time stack definition and the registration-shift
priors.  Lateral positioning-error terms are read but must have zero
uncertainty (they are not modelled).
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from ..io import read_su
from .extract import ExtractionSettings, StackData, WellTieData
from .logs import FAKE_VS_FACTOR, WellLogs, read_geoeas, read_las, sonic_to_velocity

TIME_UNITS_AUTO_DETECTION_TIME_MAX = 20.0


def _sec(v: float) -> float:
    return v * 1e-3 if abs(v) > TIME_UNITS_AUTO_DETECTION_TIME_MAX else v


def _txt(el, tag, default=None):
    x = el.find(tag)
    return default if x is None or x.text is None else x.text.strip()


def _num(el, tag, default=None):
    v = _txt(el, tag)
    return default if v is None else float(v)


def _read_table(path: Path) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    if path.suffix.lower() == ".las":
        las = read_las(path)
        return las.curves, las.units
    return read_geoeas(path), {}


def trace_at_well(cube, x: float, y: float, xkey: str, ykey: str, ikey: str, jkey: str) -> np.ndarray:
    """Bilinear interpolation of a 3-D minicube at map position (x, y)."""
    h = cube.headers
    X, Y = h[xkey].astype(float), h[ykey].astype(float)
    I, J = h[ikey].astype(float), h[jkey].astype(float)
    if len(np.unique(I)) < 2 or len(np.unique(J)) < 2:
        d = np.hypot(X - x, Y - y)
        return cube.data[int(np.argmin(d))]
    A = np.column_stack([X, Y, np.ones_like(X)])
    ci, *_ = np.linalg.lstsq(A, I, rcond=None)
    cj, *_ = np.linalg.lstsq(A, J, rcond=None)
    fi, fj = np.array([x, y, 1.0]) @ ci, np.array([x, y, 1.0]) @ cj
    iu, ju = np.unique(I), np.unique(J)
    di, dj = np.median(np.diff(iu)), np.median(np.diff(ju))
    a = (fi - iu[0]) / di
    b = (fj - ju[0]) / dj
    ia = int(np.clip(np.floor(a), 0, len(iu) - 2))
    jb = int(np.clip(np.floor(b), 0, len(ju) - 2))
    wa, wb = np.clip(a - ia, 0, 1), np.clip(b - jb, 0, 1)
    lookup = {(int(round((i - iu[0]) / di)), int(round((j - ju[0]) / dj))): k for k, (i, j) in enumerate(zip(I, J))}
    out = 0.0
    for (p, q, w) in [(ia, jb, (1 - wa) * (1 - wb)), (ia + 1, jb, wa * (1 - wb)),
                      (ia, jb + 1, (1 - wa) * wb), (ia + 1, jb + 1, wa * wb)]:
        out = out + w * cube.data[lookup[(p, q)]]
    return out


def load_java_extraction(xml_path, fake_vs: bool = True, seismic_override: dict | None = None,
                         first_log_run_only: bool = False, **settings_overrides) -> tuple[list[WellTieData], ExtractionSettings]:
    """Load wells and settings from a Java WaveletExtraction.xml.

    ``first_log_run_only`` keeps only the first unbroken run of valid sonic and
    density, as the Java code does; by default short gaps are simply skipped.
    ``seismic_override`` maps ``(well name, stack index)`` to ``(trace, t0, dt)``
    for wells whose minicube is not available.  Extra keyword arguments
    override :class:`ExtractionSettings` fields.
    """
    xml_path = Path(xml_path)
    base = xml_path.parent
    root = ET.parse(xml_path).getroot()
    hw = root.find("seismic_minicube_header_words")
    keys = dict(i=_txt(hw, "inline_header_keyword", "cdp"), j=_txt(hw, "xline_header_keyword", "ep"),
                x=_txt(hw, "X_header_keyword", "gx"), y=_txt(hw, "Y_header_keyword", "gy"))
    wells = []
    for wel in root.find("well_info").findall("well"):
        name = _txt(wel, "name")
        li = wel.find("well_log_info")
        log_tab, units = _read_table(base / _txt(li, "well_log_filename"))
        md = log_tab[_txt(li, "measured_depth_keyword")]
        dt_key = _txt(li, "sonic_DT_keyword")
        vp = sonic_to_velocity(log_tab[dt_key], units.get(dt_key, "us/ft"))
        if fake_vs:
            vs = vp / FAKE_VS_FACTOR
        else:
            s_key = _txt(li, "shear_sonic_DT_keyword")
            vs = sonic_to_velocity(log_tab[s_key], units.get(s_key, "us/ft"))
        rho = log_tab[_txt(li, "density_keyword")]
        si = wel.find("well_survey_info")
        sv = read_geoeas(base / _txt(si, "well_survey_filename"))
        s_md = sv[_txt(si, "measured_depth_keyword")]
        s_tvd = sv[_txt(si, "total_vertical_depth_keyword")]
        wx = float(sv[_txt(si, "x_position_keyword")][0])
        wy = float(sv[_txt(si, "y_position_keyword")][0])
        tvd = np.interp(md, s_md, s_tvd, left=np.nan, right=np.nan)
        if first_log_run_only:
            ok = np.isfinite(vp) & np.isfinite(rho)
            first = int(np.argmax(ok))
            stop = first + (int(np.argmin(ok[first:])) if not ok[first:].all() else len(ok) - first)
            keep = np.zeros_like(ok)
            keep[first:stop] = True
            vp = np.where(keep, vp, np.nan)
        logs = WellLogs(tvd, vp, vs, rho, md)
        ci = wel.find("checkshot_info")
        ck = read_geoeas(base / _txt(ci, "checkshot_filename"))
        ck_md = ck[_txt(ci, "measured_depth_keyword")]
        raw_t = ck[_txt(ci, "checkshot_time_keyword")]
        # times (and their sigmas, in the same units) in ms if any time looks like ms
        scale = 1e-3 if np.nanmax(np.abs(raw_t)) > TIME_UNITS_AUTO_DETECTION_TIME_MAX else 1.0
        ck_t = raw_t * scale
        sig_key = _txt(ci, "sigma_checkshot_time_keyword")
        ck_sd = ck[sig_key] * scale if sig_key in ck else np.zeros_like(ck_t)
        ck_tvd = np.interp(ck_md, s_md, s_tvd)
        pos = wel.find("well_positioning_systematic_shift_uncertainty")
        if pos is not None and (_num(pos, "sigma_x_position", 0) or _num(pos, "sigma_y_position", 0)):
            raise NotImplementedError("lateral positioning errors are not modelled in the Python port")
        stacks = []
        for j, ss in enumerate(wel.findall("seismic_stack_info")):
            fname = _txt(ss, "seismic_minicube_filename")
            if seismic_override and (name, j) in seismic_override:
                trace, t0, dt = seismic_override[(name, j)]
            else:
                cube = read_su(base / fname)
                single = ss.get("is-single-trace-only", "false").lower() == "true" or len(cube) == 1
                trace = cube.data[0] if single else trace_at_well(cube, wx, wy, keys["x"], keys["y"],
                                                                   keys["i"], keys["j"])
                t0, dt = float(cube.t0[0]), cube.dt
            stacks.append(StackData(
                name=Path(fname).stem, trace=trace, t0=t0, dt=dt,
                min_offset=_num(ss, "min_offset", 0.0), max_offset=_num(ss, "max_offset", 0.0),
                reflector_time=_num(ss, "reflector_time_ms", 2000.0) * 1e-3,
                stack_velocity=_num(ss, "stack_velocity", 2000.0),
                shift_mean=_num(ss, "time_to_depth_local_systematic_time_shift_mean_ms", 0.0) * 1e-3,
                shift_sd=_num(ss, "time_to_depth_local_systematic_time_shift_uncertainty_ms", 0.0) * 1e-3))
        wells.append(WellTieData(name, logs, ck_tvd, ck_t, ck_sd, stacks))
    ei = root.find("extraction_info")
    wp = root.find("wavelet_parameters")
    settings = dict(
        t_start=_sec(_num(ei, "extraction_window_start_time")),
        t_end=_sec(_num(ei, "extraction_window_end_time")),
        max_precursor=_num(wp, "maximum_precursor_time_millis") * 1e-3,
        max_coda=_num(wp, "maximum_coda_time_millis") * 1e-3,
    )
    settings.update(settings_overrides)
    return wells, ExtractionSettings(**settings)
