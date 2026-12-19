"""Build a pydelivery inversion project for a Norton line through NORTON_3 and NORTON_2.

``build_project(work, wavelets)`` writes ModelDescription.xml, one seismic and
wavelet file per partial stack and the prior table (horizon times and layer
depths for every trace) into ``work``, and returns the line geometry.

The layer framework, rock-physics trends and fluids are set out in
``norton_real_data.ipynb``; the numbers here come from fits to the NORTON_2 and
NORTON_3 logs made in that notebook.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import norton_data as nd
from pydelivery.io import TraceSet, write_prior_table, write_traces

# Rock physics fitted to the wells (see the notebook, step 3)
SHALE = dict(vp=(938.8, 1.0688, 172.0), vs=(-502.7, 0.6631, 72.0), rho=(115.9, 0.3773, 55.0))
SAND = dict(vp=(1431.0, 0.8039, 141.0), vs=(-1117.4, 0.8886, 108.0), phi=(0.2982, -1.8801e-05, 0.046))
BRINE = dict(vp=1600.0, rho=1030.0)
OIL = dict(vp=1250.0, sigma_vp=100.0, rho=780.0, sigma_rho=50.0)

XML = """<?xml version="1.0"?>
<inversion>
  <seismic_data reflectivity="aki-richards">
{stacks}
    <AVO_terms><A>1.0</A><B>1.0</B></AVO_terms>
  </seismic_data>

  <model_description>
    <top_layer>
      <name>overburden shale</name>
      <nonreservoir_endmember><name>shale</name></nonreservoir_endmember>
      <time varies_areally="true">1800</time><sigma_time>8</sigma_time>
      <net_to_gross>0</net_to_gross>
      <depth varies_areally="true">1950</depth><sigma_depth>0</sigma_depth>
      <LFIV>2000</LFIV><sigma_LFIV>0</sigma_LFIV>
    </top_layer>
    <middle_layer>
      <name>Manx unit</name>
      <reservoir_endmember>
        <name>sand</name>
        <brine><name>brine</name></brine>
        <oil><name>oil</name><probability_of_oil>{p_oil_manx}</probability_of_oil>
             <saturation_of_oil>0.7</saturation_of_oil><sigma_saturation_of_oil>0.1</sigma_saturation_of_oil></oil>
      </reservoir_endmember>
      <nonreservoir_endmember><name>shale</name></nonreservoir_endmember>
      <time varies_areally="true">1850</time><sigma_time>6</sigma_time>
      <net_to_gross>0.2</net_to_gross><sigma_net_to_gross>0.15</sigma_net_to_gross>
      <depth varies_areally="true">2000</depth><sigma_depth>0</sigma_depth>
      <LFIV>2000</LFIV><sigma_LFIV>0</sigma_LFIV>
    </middle_layer>
    <middle_layer>
      <name>Jubilee reservoir</name>
      <reservoir_endmember>
        <name>sand</name>
        <brine><name>brine</name></brine>
        <oil><name>oil</name><probability_of_oil>{p_oil_res}</probability_of_oil>
             <saturation_of_oil>0.7</saturation_of_oil><sigma_saturation_of_oil>0.1</sigma_saturation_of_oil></oil>
      </reservoir_endmember>
      <nonreservoir_endmember><name>shale</name></nonreservoir_endmember>
      <time varies_areally="true">1950</time><sigma_time>6</sigma_time>
      <net_to_gross>0.6</net_to_gross><sigma_net_to_gross>0.3</sigma_net_to_gross>
      <depth varies_areally="true">2100</depth><sigma_depth>0</sigma_depth>
      <LFIV>2000</LFIV><sigma_LFIV>0</sigma_LFIV>
    </middle_layer>
    <bottom_layer>
      <name>Atlas shale</name>
      <nonreservoir_endmember><name>shale</name></nonreservoir_endmember>
      <time varies_areally="true">2000</time><sigma_time>6</sigma_time>
      <net_to_gross>0</net_to_gross>
      <depth varies_areally="true">2150</depth><sigma_depth>0</sigma_depth>
      <LFIV>2000</LFIV><sigma_LFIV>0</sigma_LFIV>
      <t_base varies_areally="true">2080</t_base><sigma_t_base>10</sigma_t_base>
    </bottom_layer>
  </model_description>

  <rock_fluid_properties>
    <fluid_properties>
      <fluid><name>brine</name><vp>{bvp}</vp><sigma_vp>0</sigma_vp><rho>{brho}</rho><sigma_rho>0</sigma_rho></fluid>
      <fluid><name>oil</name><vp>{ovp}</vp><sigma_vp>{osvp}</sigma_vp><rho>{orho}</rho><sigma_rho>{osrho}</sigma_rho></fluid>
    </fluid_properties>
    <rock_properties>
      <reservoir_endmember><name>sand</name><reference_fluid>brine</reference_fluid>
        <vp_curve><intercept>{svp0}</intercept><depth_coefficient>{svp1}</depth_coefficient>
                  <LFIV_coefficient>0</LFIV_coefficient><sigma>{svps}</sigma></vp_curve>
        <vs_curve><intercept>{svs0}</intercept><slope>{svs1}</slope><sigma>{svss}</sigma></vs_curve>
        <porosity_curve><intercept>{sph0}</intercept><slope>{sph1}</slope><sigma>{sphs}</sigma></porosity_curve>
        <vp_grain>6110</vp_grain><vs_grain>4131</vs_grain><rho_grain>2649</rho_grain>
      </reservoir_endmember>
      <nonreservoir_endmember><name>shale</name>
        <vp_curve><intercept>{hvp0}</intercept><depth_coefficient>{hvp1}</depth_coefficient>
                  <LFIV_coefficient>0</LFIV_coefficient><sigma>{hvps}</sigma></vp_curve>
        <vs_curve><intercept>{hvs0}</intercept><slope>{hvs1}</slope><sigma>{hvss}</sigma></vs_curve>
        <density_curve><factor>{hr0}</factor><exponent>{hr1}</exponent><sigma>{hrs}</sigma></density_curve>
      </nonreservoir_endmember>
    </rock_properties>
  </rock_fluid_properties>

  <output><density_ordering>none</density_ordering></output>
</inversion>
"""


def model_xml(noise: dict[str, float], p_oil_res: float = 0.5, p_oil_manx: float = 0.2,
              sand_sd: tuple[float, float] | None = None) -> str:
    """The model XML. ``sand_sd`` = (vp sd, vs sd) overrides the sand-trend residual sds."""
    svps, svss = sand_sd if sand_sd else (SAND["vp"][2], SAND["vs"][2])
    stacks = "".join(f"""    <stack>
      <name>{name}</name>
      <filename>{name}.h5</filename>
      <min_angle>{nd.STACKS[name][1]:g}</min_angle><max_angle>{nd.STACKS[name][2]:g}</max_angle>
      <wavelet><filename>wavelet_{name}.h5</filename><noise_rms>{noise[name]:.6g}</noise_rms></wavelet>
    </stack>
""" for name in noise)
    return XML.format(
        stacks=stacks.rstrip("\n"), p_oil_res=p_oil_res, p_oil_manx=p_oil_manx,
        bvp=BRINE["vp"], brho=BRINE["rho"], ovp=OIL["vp"], osvp=OIL["sigma_vp"], orho=OIL["rho"],
        osrho=OIL["sigma_rho"],
        svp0=SAND["vp"][0], svp1=SAND["vp"][1], svps=svps, svs0=SAND["vs"][0],
        svs1=SAND["vs"][1], svss=svss, sph0=SAND["phi"][0], sph1=SAND["phi"][1],
        sphs=SAND["phi"][2],
        hvp0=SHALE["vp"][0], hvp1=SHALE["vp"][1], hvps=SHALE["vp"][2], hvs0=SHALE["vs"][0],
        hvs1=SHALE["vs"][1], hvss=SHALE["vs"][2], hr0=SHALE["rho"][0], hr1=SHALE["rho"][1],
        hrs=SHALE["rho"][2])


def well_line(step: int = 2):
    """Crossline positions and (fractional) inlines of a straight line through NORTON_3 and NORTON_2."""
    near = nd.load_stack("near")
    w3, w2 = nd.load_well("NORTON_3"), nd.load_well("NORTON_2")
    (i3, j3), (i2, j2) = near.fractional_index(w3.x, w3.y), near.fractional_index(w2.x, w2.y)
    xl = near.xlines[::step].astype(float)
    il = i3 + (xl - j3) * (i2 - i3) / (j2 - j3)
    il_idx = np.clip(np.rint(il - near.inlines[0]).astype(int), 0, len(near.inlines) - 1)
    xl_idx = np.searchsorted(near.xlines, xl.astype(int))
    return dict(xline=xl, inline=near.inlines[il_idx], il_idx=il_idx, xl_idx=xl_idx,
                well_xl={"NORTON_3": j3, "NORTON_2": j2}, well_il={"NORTON_3": i3, "NORTON_2": i2})


def depth_from_time(t: np.ndarray, ties: dict[str, tuple[np.ndarray, np.ndarray]],
                    t_range=(1.70, 2.25)) -> np.ndarray:
    """Depth (m TVDss) from seismic time: a straight-line fit through the wells' time-depth pairs
    within ``t_range`` (the inversion interval). The rock-physics trends only need depth to
    about 10-20 m, and this is far better than that between and near the wells."""
    tt = np.concatenate([v[0] for v in ties.values()])
    zz = np.concatenate([v[1] for v in ties.values()])
    k = (tt >= t_range[0]) & (tt <= t_range[1])
    c = np.polyfit(tt[k], zz[k], 1)
    return np.polyval(c, t)


def grid_traces(step_il: int = 8, step_xl: int = 8) -> dict:
    """A coarse regular grid of traces over the whole survey (for maps and the massager)."""
    near = nd.load_stack("near")
    ii, jj = np.meshgrid(np.arange(0, len(near.inlines), step_il), np.arange(0, len(near.xlines), step_xl),
                         indexing="ij")
    il_idx, xl_idx = ii.ravel(), jj.ravel()
    return dict(il_idx=il_idx, xl_idx=xl_idx, inline=near.inlines[il_idx], xline=near.xlines[xl_idx].astype(float),
                x=near.x[il_idx, xl_idx], y=near.y[il_idx, xl_idx], shape=ii.shape)


def build_project(work, wavelets: dict, noise: dict, ties: dict, window=(-0.07, 0.12), step: int = 2,
                  traces: dict | None = None, **xml_kw) -> dict:
    """Write the project. ``wavelets``: name -> TraceSet; ``ties``: well -> (seismic times, depths).

    By default the traces are the well line (every ``step``-th crossline); pass ``traces`` (e.g. from
    :func:`grid_traces`) for any other set."""
    work = Path(work)
    work.mkdir(exist_ok=True, parents=True)
    line = well_line(step) if traces is None else dict(traces)
    hz = nd.load_horizons()
    pick = {h: hz[h][line["il_idx"], line["xl_idx"]] for h in ("Manx", "Jubilee", "Atlas")}
    n = len(line["xline"])
    top = pick["Manx"] - 0.050
    times = np.column_stack([top, pick["Manx"], pick["Jubilee"], pick["Atlas"], pick["Atlas"] + 0.080])
    depth = depth_from_time(times[:, :4], ties)
    write_prior_table(work / "priors.h5", {"time": 1000 * times, "depth": depth})
    near = nd.load_stack("near")
    dt = near.dt
    t0 = np.floor((np.nanmin(pick["Manx"]) + window[0]) / dt) * dt
    t1 = np.ceil((np.nanmax(pick["Atlas"]) + window[1]) / dt) * dt
    k0, k1 = int(round((t0 - near.t0) / dt)), int(round((t1 - near.t0) / dt))
    data = {}
    for name in noise:
        vol = nd.load_stack(name)
        d = vol.data[line["il_idx"], line["xl_idx"], k0:k1 + 1].astype(float)
        write_traces(work / f"{name}.h5", TraceSet(d, dt, t0))
        write_traces(work / f"wavelet_{name}.h5", wavelets[name])
        data[name] = d
    (work / "ModelDescription.xml").write_text(model_xml(noise, **xml_kw))
    line.update(times=t0 + dt * np.arange(k1 - k0 + 1), data=data, picks=pick, prior_times=times,
                depth=depth, n=n)
    return line
