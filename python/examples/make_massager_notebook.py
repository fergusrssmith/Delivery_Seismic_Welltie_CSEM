"""Writes delivery_massager.ipynb (then execute it with nbconvert)."""
import nbformat as nbf

cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))   # noqa: E731
code = lambda s: cells.append(nbf.v4.new_code_cell(s.strip("\n")))   # noqa: E731

md("""
# Understanding the Delivery Massager: from trace posteriors to maps and volumes

Delivery inverts every trace **on its own**. Its posterior samples hold rich
*vertical* information (how thickness, net-to-gross, fluid and rock
properties trade off at one trace) but **no lateral correlation**: the
samples at neighbouring traces are independent draws. That is fine for
point questions ("what is P(oil) here?") but wrong for anything summed over
an area, such as a volume. And it gives no way to make a reservoir model that
honours the wells.

**DeliveryMassager** (Gunning, Glinsky & White, `Docs/DeliveryMassager.pdf`)
fixes both. `pydelivery.massager` ports its core:

| Step | What it does | Paper |
|---|---|---|
| 1. Trace statistics | median and covariance of the chosen layer properties at every inverted trace | section 2 |
| 2. Trend smoothing | moving average onto the output grid, with weights from a "trend-smoothing" variogram; covariances smoothed with squared weights | eqs. 3-5 |
| 3. Well conditioning | simple kriging of (well - trend) residuals, so the trend passes through the wells; kriging variance 0 at wells | eqs. 7-10 |
| 4. Truncation | net sand <= thickness, NG = net sand / thickness, no negative thickness | section 3.2 |
| 5. Realisations | unit-variance correlated Gaussian fields ("p-fields") with the geological variogram, mixed by the local Cholesky factor of the inversion covariance, scaled by the kriging sd, added to the trend | eq. 15 |

The result: a **most-likely map** of each property, an **uncertainty map**,
and **realisations** that carry the inversion's vertical correlations, the
geologist's lateral correlations and the well data, all at once.

Part A explains each step on a synthetic example with a known answer. Part B
applies it to the Norton inversion.
""")

code("""
import pickle
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pydelivery.massager import Variogram, WellObservation, massage, trace_statistics

pd.set_option("display.precision", 3)
rng = np.random.default_rng(7)
""")

md("""
## Part A: a synthetic sand body

A sand lobe 3 km by 2 km. Its thickness pinches out to zero at the edges and
its net-to-gross rises to the east. The "inversion" is mimicked at traces
100 m apart. At each trace the posterior has an uncertainty of ±5 m in
thickness and ±0.1 in NG. Like a real, well-calibrated posterior, it is
**centred on a noisy estimate**: the centre misses the truth by about one
posterior sd, independently from trace to trace, as Delivery's traces are
independent. Samples are truncated at zero thickness. Two wells measure the
truth.
""")

code("""
gx, gy = np.arange(0, 3000.1, 25.0), np.arange(0, 2000.1, 25.0)
GX, GY = np.meshgrid(gx, gy)


def truth_maps(X, Y):
    th = np.maximum(0, 32 * np.exp(-((X - 1500) / 800) ** 2 - ((Y - 1000) / 520) ** 2) - 4)
    ng = np.clip(0.45 + 0.35 * X / 3000, 0, 1)
    return th, ng


TH, NG = truth_maps(GX, GY)
xi, yi = np.meshgrid(np.arange(50, 3000, 100.0), np.arange(50, 2000, 100.0))
xi, yi = xi.ravel(), yi.ravel()
th_t, ng_t = truth_maps(xi, yi)
n_s = 300
th_c = th_t + 5 * rng.standard_normal(len(xi))          # posterior centres: truth + an error of ~1 sd
ng_c = ng_t + 0.1 * rng.standard_normal(len(xi))
th_s = np.maximum(0, th_c[:, None] + 5 * rng.standard_normal((len(xi), n_s)))
ng_s = np.clip(ng_c[:, None] + 0.1 * rng.standard_normal((len(xi), n_s)), 0, 1)
ns_s = ng_s * th_s
samples = np.stack([th_s, ns_s, ng_s], -1)          # (traces, samples, properties)
names = ["thickness", "net_sand", "NG"]
wells = []
for name, (wx, wy) in {"W1": (1150.0, 880.0), "W2": (2250.0, 1250.0)}.items():
    t, g = truth_maps(np.array(wx), np.array(wy))
    wells.append(WellObservation(name, wx, wy, {"thickness": float(t), "net_sand": float(t * g)}))
pd.DataFrame([{"well": w.name, **w.values} for w in wells])
""")

md("""
### Step 1: trace statistics, and why the median

Near the edge of the lobe, many samples are truncated at zero thickness. The
posterior is then a spike at zero plus a tail, and its **mean** is a thin
layer that is never actually likely. The paper uses the **median** for the
most-likely model. The plot compares the two along an east-west line through
the lobe. Both scatter about the truth by about ±5 m, because each trace's
posterior is centred on a noisy estimate.
""")

code("""
med, cov = trace_statistics(samples)
mean = samples.mean(axis=1)
row = np.isclose(yi, 950)
fig, ax = plt.subplots(figsize=(11, 3.2))
ax.plot(gx, TH[np.searchsorted(gy, 950)], "k", lw=2, label="truth")
ax.plot(xi[row], med[row, 0], "o-", label="posterior median")
ax.plot(xi[row], mean[row, 0], "s--", label="posterior mean")
ax.set_xlabel("x (m)")
ax.set_ylabel("thickness (m)")
ax.legend()
plt.show()
""")

md("""
Where the true thickness is zero, the mean always reports a few metres of
sand. The median is zero wherever more than half the samples are truncated.
Summed over a map, that difference is a volume of sand that does not exist.

### Steps 2-4: smoothing, well conditioning, truncation

Two variograms, both normalised to unit sill:

* the **trend-smoothing** variogram (here exponential, range 300 m) sets how
  far the moving average reaches. It removes trace-to-trace noise in the
  medians without smearing the lobe;
* the **interpolation** variogram (here range 900 m) is the geologist's
  lateral continuity of the residuals. It is used to krige the well
  corrections and to simulate the p-fields.
""")

code("""
mm = massage(xi, yi, samples, names, gx, gy, trend_variogram=Variogram(300.0),
             interp_variogram=Variogram(900.0), wells=wells,
             truncation=dict(thickness="thickness", net_sand="net_sand", NG="NG",
                             non_negative=["thickness"], fractions=["NG"]))
nearest = med[np.argmin((GX[..., None] - xi) ** 2 + (GY[..., None] - yi) ** 2, axis=-1)]
panels = [("truth", TH), ("nearest-trace median", nearest[..., 0]),
          ("smoothed trend (no wells)", mm.trend_unconditioned[..., 0]),
          ("trend conditioned to wells", mm.trend[..., 0]),
          ("kriging sd (normalised)", mm.kriging_sd[..., 0]),
          ("thickness sd of the model", mm.sd_map("thickness"))]
fig, axes = plt.subplots(2, 3, figsize=(16, 7))
for ax, (title, Z) in zip(axes.ravel(), panels):
    lim = (0, 1) if "kriging" in title else ((0, 6) if "sd" in title else (0, 30))
    im = ax.imshow(Z, origin="lower", extent=[gx[0], gx[-1], gy[0], gy[-1]], vmin=lim[0], vmax=lim[1],
                   cmap="magma" if "sd" in title else "viridis")
    for w in wells:
        ax.plot(w.x, w.y, "w*", ms=12)
    ax.set_title(title)
    plt.colorbar(im, ax=ax, shrink=0.8)
plt.tight_layout()
plt.show()
err = lambda Z: np.sqrt(np.nanmean((Z - TH) ** 2))   # noqa: E731
pd.Series({"nearest-trace median": err(nearest[..., 0]), "smoothed trend": err(mm.trend_unconditioned[..., 0]),
           "conditioned trend": err(mm.trend[..., 0])}, name="RMS thickness error (m)").to_frame()
""")

md("""
Smoothing removes most of the trace-to-trace noise (the table: the RMS
error falls by more than half), and conditioning pins the map to the wells.
The kriging sd is 0 at the wells and returns to 1 at about the interpolation
range. The model's thickness sd (bottom right) is the inversion's own
uncertainty, smoothed, times the kriging sd: small at the wells, about ±5 m
in the lobe, and 2-3 m outside it, where many samples are truncated at
zero. That is conservative. The smoothed trend is more
accurate than any one trace, but the massager keeps the trace-level
uncertainty around it, as the paper does.

### Step 5: realisations

Each realisation is the trend plus a correlated residual. The residual's
lateral pattern comes from the p-fields (range 900 m). Its size and its
correlation **between properties** at each point come from the inversion
covariance. Here, thicker sand comes with more net sand, as in Delivery's
samples.
""")

code("""
R = mm.realisations(200, rng=3)
fig, axes = plt.subplots(1, 3, figsize=(16, 3.6))
for k, ax in enumerate(axes):
    im = ax.imshow(R[k, ..., 0], origin="lower", extent=[gx[0], gx[-1], gy[0], gy[-1]], vmin=0, vmax=30)
    for w in wells:
        ax.plot(w.x, w.y, "w*", ms=12)
    ax.set_title(f"realisation {k + 1}: thickness")
plt.colorbar(im, ax=axes, shrink=0.8)
plt.show()

j, i = np.searchsorted(gy, 1000), np.searchsorted(gx, 1600)
t_near = np.argmin((xi - 1600) ** 2 + (yi - 1000) ** 2)
fig, ax = plt.subplots(figsize=(5, 4))
ax.plot(samples[t_near, :, 0], samples[t_near, :, 1], ".", alpha=0.4, label="inversion samples (one trace)")
ax.plot(R[:, j, i, 0], R[:, j, i, 1], ".", alpha=0.6, label="massaged realisations, same place")
ax.set_xlabel("thickness (m)")
ax.set_ylabel("net sand (m)")
ax.legend(fontsize=8)
plt.show()
""")

md("""
### Why lateral correlation matters: volumes

The total net-sand volume of the lobe, in three ways:

* **naive resampling**: at each trace pick one Delivery sample at random,
  independently, and sum. Each trace's error is independent of its
  neighbours', so the errors cancel when summed, and the volume looks far more
  certain than it is;
* **massaged, no wells**: realisations with the 900 m lateral correlation;
* **massaged, with wells**.
""")

code("""
cell = 25.0 * 25.0
area_per_trace = 100.0 * 100.0
naive = np.array([np.sum(ns_s[np.arange(len(xi)), rng.integers(0, n_s, len(xi))]) * area_per_trace
                  for _ in range(2000)])
mm0 = massage(xi, yi, samples, names, gx, gy, trend_variogram=Variogram(300.0), interp_variogram=Variogram(900.0),
              truncation=mm.truncation)
R0 = mm0.realisations(200, rng=4)
vol = {"naive resampling": naive,
       "massaged, no wells": np.nansum(R0[..., 1], axis=(1, 2)) * cell,
       "massaged, with wells": np.nansum(R[..., 1], axis=(1, 2)) * cell}
true_vol = np.sum(TH * NG) * cell
fig, ax = plt.subplots(figsize=(8, 3.5))
for k, v in vol.items():
    ax.hist(v / 1e6, bins=40, alpha=0.5, density=True, label=k)
ax.axvline(true_vol / 1e6, color="k", lw=2, label="truth")
ax.set_xlabel("net sand volume (million m3)")
ax.legend(fontsize=8)
plt.show()
pd.DataFrame({k: np.percentile(v, [10, 50, 90]) / 1e6 for k, v in vol.items()},
             index=["P10", "P50", "P90"]).T.assign(truth=true_vol / 1e6)
""")

md("""
The naive P10-P90 range is about five times narrower than the massaged one.
That is the paper's central point: without lateral correlation, trace-based
posteriors badly understate volumetric uncertainty. Here the naive range
misses the truth by a wide margin.

All three estimates are **biased high**, the massaged ones by about 20-35%.
This is the thin-layer problem the paper discusses (its Appendix 5). Where
the lobe pinches out, a realisation adds a symmetric residual to a trend near
zero, and truncation then keeps only the positive half, which leaves thin
sand where there is none. Over the large area outside the lobe that adds up.
It is small only where the inversion is confident that a layer is absent
(posteriors piled up at zero). These synthetic posteriors, with ±5 m
everywhere, are deliberately not. The conditioned range misses the truth
too. With just two wells, one of them (W1) pulls the trend up over a wide
area, which shows how much a volume can depend on a few wells.

## Part B: Norton

We invert a **coarse grid** over the whole survey (every 10th inline and
crossline: 9 x 26 = 234 traces, about 250 m x 120 m apart), with the same
model as `norton_inversion.ipynb`. The paper recommends exactly this: invert
on a coarse spacing and let the massager interpolate. Then we massage the
Jubilee reservoir's thickness, net sand, net oil column and NG onto the full
survey grid, conditioned to NORTON_2 and NORTON_3.

The grid inversion takes about 20 minutes on two cores, and it is cached in
`norton_grid_data/`.
""")

code("""
import norton_data as nd
import norton_project as npj
from pydelivery import Inversion
from pydelivery.io import read_traces

summary = pickle.load(open("norton_wavelets/tie_summary.pkl", "rb"))
wav = {s: read_traces(f"norton_wavelets/wavelet_{s}.h5") for s in ["near", "mid", "far"]}
work = Path("norton_grid_data")
grid = npj.build_project(work, wav, summary["noise"], summary["ties"], traces=npj.grid_traces(10, 10))
cache = work / "results.pkl"
if cache.exists():
    results = pickle.load(open(cache, "rb"))
else:
    inv = Inversion.from_files(work / "ModelDescription.xml", work / "priors.h5")
    start = time.time()
    results = inv.run(n_samples=300, seed=2, n_jobs=-1)
    print(f"inverted {len(results)} traces in {time.time() - start:.0f} s")
    inv.save(work / "results.h5", results)
    pickle.dump(results, open(cache, "wb"))
print(len(results), "traces")
""")

md("""
### Reservoir properties per posterior sample

For the Jubilee reservoir layer (index 2), from every posterior sample:

* **thickness** (m) = depth of the Atlas top minus depth of the Jubilee top;
* **net sand** (m) = NG x thickness;
* **net oil column** (m) = net sand x porosity x oil saturation (zero in a
  brine sample);
* **NG**, recomputed by the truncation rules.

The well values come from the logs between the Jubilee and Upper_Atlas
markers.
""")

code("""
RES = 2
props = ["thickness", "net_sand", "net_oil", "NG"]


def layer_samples(r):
    s = r.samples
    th = np.maximum(s["z"][:, RES + 1] - s["z"][:, RES], 0)
    ng = s["NG"][:, RES]
    ns = ng * th
    no = ns * s["phi_s"][:, RES] * s["S_oil"][:, RES]
    return np.stack([th, ns, no, ng], -1)


samples_n = np.stack([layer_samples(r) for r in results])
p_oil = np.array([r.fluid_probabilities()[RES][2] for r in results])

near = nd.load_stack("near")
dxl, dil = 12.1, 25.1          # bin sizes (m) along crossline and inline
u = (grid["xl_idx"]) * dxl     # local grid coordinates (m)
v = (grid["il_idx"]) * dil
markers = nd.load_markers()
obs = []
for w in ["NORTON_2", "NORTON_3"]:
    wl = nd.load_well(w)
    fi, fj = near.fractional_index(wl.x, wl.y)
    L = wl.las
    z = L["DEPT"]
    za, zb = markers[w]["Jubilee"]["tvdss"], markers[w]["Upper_Atlas"]["tvdss"]
    k = (z >= za) & (z < zb)
    fac, sw, phi = L["Facies_Facies_upd"][k], L["Sw"][k], wl.curve("PHIE_upd", "PHIE")[k]
    sand = (fac == 1) | (fac == 2)
    dz = np.median(np.diff(z))
    obs.append(WellObservation(w, (fj - near.xlines[0]) * dxl, (fi - near.inlines[0]) * dil,
                               {"thickness": zb - za, "net_sand": sand.mean() * (zb - za),
                                "net_oil": float(np.nansum(np.where(sand, phi * (1 - sw), 0)) * dz)}))
pd.DataFrame([{"well": o.name, **o.values} for o in obs])
""")

code("""
gx_n = np.arange(0, len(near.xlines)) * dxl
gy_n = np.arange(0, len(near.inlines)) * dil
trunc = dict(thickness="thickness", net_sand="net_sand", NG="NG", non_negative=["thickness", "net_sand", "net_oil"],
             fractions=["NG"])
mm_n0 = massage(u, v, samples_n, props, gx_n, gy_n, trend_variogram=Variogram(300.0),
                interp_variogram=Variogram(1200.0, 600.0, azimuth=90.0), truncation=trunc, max_distance=450.0)
mm_n = massage(u, v, samples_n, props, gx_n, gy_n, trend_variogram=Variogram(300.0),
               interp_variogram=Variogram(1200.0, 600.0, azimuth=90.0), wells=obs, truncation=trunc,
               max_distance=450.0)
ext = [gx_n[0], gx_n[-1], gy_n[0], gy_n[-1]]


def show_map(ax, Z, title, **kw):
    im = ax.imshow(Z, origin="lower", extent=ext, aspect="auto", **kw)
    for o in obs:
        ax.plot(o.x, o.y, "r*", ms=12)
        ax.annotate(o.name, (o.x, o.y), xytext=(4, 4), textcoords="offset points", color="w", fontsize=8)
    ax.set_title(title)
    plt.colorbar(im, ax=ax, shrink=0.85)


fig, axes = plt.subplots(2, 2, figsize=(15, 7))
sc = axes[0, 0].scatter(u, v, c=p_oil, cmap="RdYlGn_r", vmin=0, vmax=1, s=25)
axes[0, 0].set_title("P(oil) in Jubilee at the inverted traces")
plt.colorbar(sc, ax=axes[0, 0], shrink=0.85)
axes[0, 0].set_xlim(ext[:2]), axes[0, 0].set_ylim(ext[2:])
show_map(axes[0, 1], mm_n.trend[..., 0], "thickness (m), conditioned", cmap="viridis")
show_map(axes[1, 0], mm_n0.trend[..., 2], "net oil column (m), inversion only", cmap="YlOrBr", vmin=0, vmax=12)
show_map(axes[1, 1], mm_n.trend[..., 2], "net oil column (m), conditioned to wells", cmap="YlOrBr", vmin=0, vmax=12)
for ax in axes.ravel():
    ax.set_xlabel("crossline distance (m)")
    ax.set_ylabel("inline distance (m)")
plt.tight_layout()
plt.show()
""")

md("""
**Reading the Norton maps.** The inversion's P(oil) (top left) is high over
much of the survey, including at NORTON_2, where the well found wet sand
(see `norton_inversion.ipynb`). The thickness map is the better-determined
quantity. Conditioning to the wells (bottom right against bottom left) does
what it should: it forces the net oil column to the logged value at each
well, NORTON_2 included, and blends back to the inversion's trend over the
interpolation range (here 1.2 km along the crossline direction and 0.6 km
across). It cannot fix a fluid misreading away from the wells. That still
needs better rock physics or more wells.
""")

code("""
Rn = mm_n.realisations(100, rng=5)
Rn0 = mm_n0.realisations(100, rng=6)
cell = dxl * dil
vols = {"massaged, inversion only": np.nansum(Rn0[..., 2], axis=(1, 2)) * cell,
        "massaged, conditioned to wells": np.nansum(Rn[..., 2], axis=(1, 2)) * cell}
naive = []
area = len(gx_n) * len(gy_n) * cell / len(results)     # each coarse trace stands for an equal share of the survey
for _ in range(1000):
    pick = samples_n[np.arange(len(results)), rng.integers(0, samples_n.shape[1], len(results)), 2]
    naive.append(pick.sum() * area)
vols = {"naive resampling": np.array(naive), **vols}
fig, ax = plt.subplots(figsize=(8, 3.5))
for k, vv in vols.items():
    ax.hist(vv / 1e6, bins=30, alpha=0.5, density=True, label=k)
ax.set_xlabel("oil-filled pore volume (million m3, reservoir conditions)")
ax.legend(fontsize=8)
plt.show()
pd.DataFrame({k: np.percentile(vv, [10, 50, 90]) / 1e6 for k, vv in vols.items()}, index=["P10", "P50", "P90"]).T
""")

md("""
## Summary

* The massager turns trace-by-trace posteriors into **maps, uncertainty maps
  and realisations** that honour the inversion's vertical correlations, a
  chosen lateral continuity, and the wells.
* The median, not the mean, is the most-likely value of truncated quantities.
* **Volumes need lateral correlation.** Naive resampling of independent trace
  posteriors understates the P10-P90 range of a volume several times over:
  about 5 times in the synthetic example, and 3-3.5 times for Norton's oil
  volume.
* **Watch the thin-layer bias.** Truncating realisations at zero thickness
  adds sand where layers pinch out, so massaged volumes can be biased high
  (20-35% in the synthetic example). Check it before quoting a P50.
* On Norton, the volumes are only as good as the fluid answer behind them, and
  the NORTON_2 misreading (oil predicted, wet sand found) is not something
  well conditioning can fix away from the well. The thickness and net-sand
  maps are on firmer ground.

**What is ported and what is not.** Ported: trace statistics, kernel trend
and covariance smoothing, simple-kriging well conditioning with kriging
variance, the truncation rules, and p-field realisations (FFT circulant
embedding on a regular grid, with geometric anisotropy). Not ported: ECLIPSE
cornerpoint grids, fault segments and fault-sensitive smoothing, sequential
simulation on irregular grids, and the truncated-Gaussian downscaling
("decoration") of shales.
""")

nb = nbf.v4.new_notebook()
nb["cells"] = cells
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, "delivery_massager.ipynb")
print("wrote delivery_massager.ipynb")
