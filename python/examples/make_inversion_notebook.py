"""Writes norton_inversion.ipynb (then execute it with nbconvert)."""
import nbformat as nbf

cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))   # noqa: E731
code = lambda s: cells.append(nbf.v4.new_code_cell(s.strip("\n")))   # noqa: E731

md("""
# A Delivery inversion of real data: Norton, three partial stacks

The other inversion notebooks use synthetic data with a known answer. This one
inverts **real seismic**: a line through the two Norton wells that lie inside
the survey, **NORTON_3** (an oil sand in the Jubilee interval) and
**NORTON_2** (wet, shaly sand at the same level). The inputs are:

| Input | Source |
|---|---|
| Near (8-19°), mid (19-30°) and far (30-41°) stacks | `Norton Trainning Data/*.sgy` |
| Wavelet and noise level for each stack | `wavelet_extraction.ipynb` (Bayesian well tie at both wells) |
| Layer framework | horizons Upper_Manx, Jubilee, Upper_Atlas (they match the well markers to about 4 ms) |
| Rock-physics trends and fluids | fitted to the NORTON_2 and NORTON_3 logs in Step 3 below |
| Reference | your AI and SI inversion volumes, for comparison only |

The question we ask the inversion: **is there oil-bearing reservoir sand in
the Jubilee interval along the line, how thick is it, and how sure are we?**
The wells give the answer at two points, so we can check it.

Run `wavelet_extraction.ipynb` first: it writes `norton_wavelets/`.
""")

code("""
import pickle
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import norton_data as nd
import norton_project as npj
from pydelivery import Inversion
from pydelivery.config import apply_prior_trace
from pydelivery.describe import show
from pydelivery.io import read_prior_table, read_traces
from pydelivery.qc import plot_qc, plot_stack_qc, posterior_sections

pd.set_option("display.precision", 3)
STACKS = ["near", "mid", "far"]
summary = pickle.load(open("norton_wavelets/tie_summary.pkl", "rb"))
wavelets = {s: read_traces(f"norton_wavelets/wavelet_{s}.h5") for s in STACKS}
markers = nd.load_markers()
work = Path("norton_inversion_data")
line = npj.build_project(work, wavelets, summary["noise"], summary["ties"])
x = line["xline"]
times = line["times"]
well_x = line["well_xl"]
print(f"{line['n']} traces (every 2nd crossline, {x[0]:.0f}-{x[-1]:.0f}); window {times[0]:.3f}-{times[-1]:.3f} s")
print("noise rms per stack (from the tie):", {k: round(v) for k, v in summary["noise"].items()})
""")

md("""
## Step 1: the line and the data

The line runs straight through NORTON_3 (crossline 2095) and NORTON_2
(crossline 2249) and continues to both edges of the survey, using every second
crossline: 126 traces. The map shows the Jubilee horizon time.
""")

code("""
near = nd.load_stack("near")
hz = nd.load_horizons()
fig, ax = plt.subplots(figsize=(12, 3.4))
im = ax.imshow(1e3 * hz["Jubilee"], aspect="auto", origin="lower", cmap="viridis_r",
               extent=[near.xlines[0], near.xlines[-1], near.inlines[0], near.inlines[-1]])
ax.plot(x, line["inline"], "w-", lw=1.5, label="inversion line")
for name in ["NORTON_2", "NORTON_3"]:
    ax.plot(well_x[name], line["well_il"][name], "r*", ms=14)
    ax.annotate(name, (well_x[name], line["well_il"][name]), xytext=(5, 5), textcoords="offset points", color="w")
ax.set_xlabel("crossline")
ax.set_ylabel("inline")
plt.colorbar(im, label="Jubilee TWT (ms)")
plt.show()

fig, axes = plt.subplots(1, 3, figsize=(18, 4.2), sharey=True)
clip = np.percentile(np.abs(line["data"]["near"]), 99)
for ax, s in zip(axes, STACKS):
    ax.imshow(line["data"][s].T, aspect="auto", cmap="seismic_r", vmin=-clip, vmax=clip,
              extent=[x[0], x[-1], 1e3 * times[-1], 1e3 * times[0]])
    for h, c in [("Manx", "k"), ("Jubilee", "lime"), ("Atlas", "orange")]:
        ax.plot(x, 1e3 * line["picks"][h], c, lw=1, label=h)
    for name in well_x:
        ax.axvline(well_x[name], color="r", ls="--", lw=0.8)
    ax.set_title(f"{s} stack ({nd.STACKS[s][1]:g}-{nd.STACKS[s][2]:g}°)")
    ax.set_xlabel("crossline")
axes[0].set_ylabel("TWT (ms)")
axes[0].legend(loc="lower left", fontsize=8)
plt.show()
""")

md("""
## Step 2: what the wells say

Using the **marker depths** (no time-depth conversion needed), here is the
Jubilee interval and its neighbours at each well. Facies codes in the LAS
files: 1 = wet sand, 2 = oil sand, 4 = shale.
""")

code("""
rows = []
for w in ["NORTON_3", "NORTON_2"]:
    wl = nd.load_well(w)
    L = wl.las
    z = L["DEPT"]
    vp, vs, rho = wl.curve("VP_V"), wl.curve("VS_V"), wl.curve("RHO_V") * 1000
    fac, sw = L["Facies_Facies_upd"], L["Sw"]
    for a, b in [("Upper_Manx", "Jubilee"), ("Jubilee", "Upper_Atlas"), ("Upper_Atlas", "Lower_Atlas")]:
        za, zb = markers[w][a]["tvdss"], markers[w][b]["tvdss"]
        k = (z >= za) & (z < zb) & np.isfinite(vp)
        rows.append({"well": w, "interval": f"{a} - {b}", "thickness (m)": zb - za,
                     "TWT thickness (ms)": 1e3 * (markers[w][b]["twt"] - markers[w][a]["twt"]),
                     "wet sand": np.mean(fac[k] == 1), "oil sand": np.mean(fac[k] == 2), "shale": np.mean(fac[k] == 4),
                     "Sw": np.nanmean(sw[k]), "AI (10^6)": np.nanmean(vp[k] * rho[k]) / 1e6,
                     "Vs logged": np.mean(np.isfinite(vs[k]))})
wells_table = pd.DataFrame(rows)
wells_table
""")

md("""
* At **NORTON_3** the Jubilee interval is 53 m (35 ms) of almost pure **oil
  sand** (Sw ≈ 0.31, AI ≈ 6.8 × 10^6).
* At **NORTON_2** it is 25 m (16 ms) of **wet sand** (90%) with some shale.
  This sand is soft (AI ≈ 7.1 × 10^6), almost as soft as the oil sand. Its
  **shear log is missing** over this interval, so its Vs below is from a
  regression (see `wavelet_extraction.ipynb`, log conditioning).
* Above (Manx) and below (Atlas) the wells are shale.

So the inversion has to tell a soft *wet* sand at NORTON_2 from a soft *oil*
sand at NORTON_3. That is the hard case for any AVO method, and a good test of
how much the answer comes from the data and how much from the rock-physics
prior.

## Step 3: rock physics from the wells

Delivery needs, for each rock type, a velocity trend with depth, a vs-vp
relation and either a density relation (shale) or a porosity relation
(sand). For the sand these trends must describe *brine-filled* sand: Delivery
puts the oil in with Gassmann.

* **Shale** (facies 4, both wells, below 1500 m) is fitted directly.
* **Reservoir sand.** The wet sands logged at these wells are mostly shallow
  (1500-1870 m at NORTON_2) and much softer than the reservoir. So we
  **fluid-substitute the NORTON_3 oil sands to brine** (Gassmann, quartz
  grains, brine 1600 m/s and 1030 kg/m3, oil 1250 m/s and 780 kg/m3) and fit
  the sand trend to those points together with the deep wet sands below
  1850 m. Those include NORTON_2's Jubilee sand, which has Vp and porosity but
  no Vs, so it helps fix the Vp-depth and porosity trends but not the Vs-Vp
  relation.

The fitted numbers are in `norton_project.py` (`SHALE`, `SAND`).
""")

code("""
Kq, Gq, Rq = 2649 * (6110 ** 2 - 4 / 3 * 4131 ** 2), 2649 * 4131 ** 2, 2649.0
KB, RB, KO, RO = 1030 * 1600 ** 2, 1030.0, 780 * 1250 ** 2, 780.0


def gassmann(vp, vs, rho, phi, Kf1, rf1, Kf2, rf2):
    K, G = rho * (vp ** 2 - 4 / 3 * vs ** 2), rho * vs ** 2
    Kd = (K * (phi * Kq / Kf1 + 1 - phi) - Kq) / (phi * Kq / Kf1 + K / Kq - 1 - phi)
    K2 = Kd + (1 - Kd / Kq) ** 2 / (phi / Kf2 + (1 - phi) / Kq - Kd / Kq ** 2)
    rho2 = rho + phi * (rf2 - rf1)
    return np.sqrt((K2 + 4 / 3 * G) / rho2), np.sqrt(G / rho2), rho2


logs = {}
for w in ["NORTON_2", "NORTON_3"]:
    wl = nd.load_well(w)
    L = wl.las
    logs[w] = pd.DataFrame(dict(z=L["DEPT"], vp=wl.curve("VP_V"), vs=wl.curve("VS_V"), rho=wl.curve("RHO_V") * 1000,
                                facies=L["Facies_Facies_upd"], phi=wl.curve("PHIE_upd", "PHIE"), sw=L["Sw"]))
df = pd.concat(logs, names=["well"]).reset_index(level=0).dropna(subset=["vp", "vs", "rho", "facies"])
df = df[df.z > 1500]
oil = df[(df.facies == 2) & (df.phi > 0.05)].copy()
Kf = 1 / (oil.sw / KB + (1 - oil.sw) / KO)
rf = oil.sw * RB + (1 - oil.sw) * RO
oil["vp_b"], oil["vs_b"], oil["rho_b"] = gassmann(oil.vp, oil.vs, oil.rho, oil.phi, Kf, rf, KB, RB)

zz = np.linspace(1500, 2400, 10)
S, H = npj.SAND, npj.SHALE
fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
for f, c, lab in [(4, "0.6", "shale (4)"), (1, "tab:blue", "wet sand (1)"), (2, "tab:green", "oil sand (2), as logged")]:
    d = df[df.facies == f]
    axes[0].plot(d.vp, d.z, ".", ms=1, color=c, label=lab)
    axes[1].plot(d.vp, d.vs, ".", ms=1, color=c)
    axes[2].plot(d.vp * d.rho / 1e6, d.vp / d.vs, ".", ms=1, color=c)
axes[0].plot(oil.vp_b, oil.z, ".", ms=1, color="tab:red", label="oil sand substituted to brine")
axes[1].plot(oil.vp_b, oil.vs_b, ".", ms=1, color="tab:red")
axes[2].plot(oil.vp_b * oil.rho_b / 1e6, oil.vp_b / oil.vs_b, ".", ms=1, color="tab:red")
axes[0].plot(H["vp"][0] + H["vp"][1] * zz, zz, "k-", lw=2, label="shale trend")
axes[0].plot(S["vp"][0] + S["vp"][1] * zz, zz, "r-", lw=2, label="reservoir sand trend (brine)")
vv = np.linspace(2200, 3800, 10)
axes[1].plot(vv, H["vs"][0] + H["vs"][1] * vv, "k-", lw=2)
axes[1].plot(vv, S["vs"][0] + S["vs"][1] * vv, "r-", lw=2)
axes[0].invert_yaxis()
axes[0].set(xlabel="vp (m/s)", ylabel="TVDss (m)")
axes[1].set(xlabel="vp (m/s)", ylabel="vs (m/s)")
axes[2].set(xlabel="AI (10^6 kg/m2s)", ylabel="vp/vs", ylim=(1.5, 2.6))
axes[0].legend(markerscale=10, fontsize=8)
plt.tight_layout()
plt.show()
""")

md("""
The cross-plot on the right is the AVO picture. Oil sand (green) has low AI
*and* low vp/vs (about 1.74). Substituted to brine (red) it keeps its low
vp/vs (about 1.83), because its frame is stiff, and only its AI rises. Shale
sits at higher AI and vp/vs about 1.95. The shallow wet sands (blue) are a
different rock: soft and with high vp/vs.

**The catch for NORTON_2.** The refitted brine-sand trend gives AI ≈ 7.25 ×
10^6 at 2200 m, close to the logged 7.1, so the trend can represent this sand's
impedance. What we cannot check is its **vp/vs**, because there is no shear log
there. The regression gives about 1.88. The far stacks are what separate oil
from brine here: if the real sand is stiffer in shear (lower vp/vs), its
far-stack response looks more like oil.

## Step 4: the model

Four layers, with times from the horizons (prior sd ±6-8 ms) and depths from
the wells' time-depth relations:

1. **overburden shale**, starting 50 ms above Upper_Manx;
2. **Manx unit** (Upper_Manx to Jubilee): mostly shale, sand fraction (NG)
   0.2 ± 0.15, oil probability 0.2;
3. **Jubilee reservoir** (Jubilee to Upper_Atlas): NG 0.6 ± 0.3, oil
   probability 0.5 (an even prior), oil saturation 0.7 ± 0.1;
4. **Atlas shale**, down to 80 ms below Upper_Atlas.

Aki-Richards reflectivity averaged over each stack's angles. The tables show
the parametrisation at NORTON_3.
""")

code("""
inv = Inversion.from_files(work / "ModelDescription.xml", work / "priors.h5")
k3 = int(np.argmin(np.abs(x - well_x["NORTON_3"])))
k2 = int(np.argmin(np.abs(x - well_x["NORTON_2"])))
table = read_prior_table(work / "priors.h5", inv.cfg)
_ = show(apply_prior_trace(inv.cfg, table, k3))
""")

md("""
## Step 5: invert

300 posterior samples per trace, all cores. The results are saved, so
re-running the notebook only repeats the inversion if you delete
`norton_inversion_data/results.pkl`.
""")

code("""
def run_or_load(inv, folder, **kw):
    # Invert, or reload a previous run. results.pkl keeps the full result objects;
    # results.h5 is the standard pydelivery results file for other tools.
    cache = Path(folder) / "results.pkl"
    if cache.exists():
        return pickle.load(open(cache, "rb"))
    start = time.time()
    res = inv.run(**kw)
    print(f"inverted {len(res)} traces in {time.time() - start:.0f} s")
    inv.save(Path(folder) / "results.h5", res)
    pickle.dump(res, open(cache, "wb"))
    return res


results = run_or_load(inv, work, n_samples=300, seed=1, n_jobs=-1)
""")

md("""
## Step 6: QC

The standard five panels. Real data have no "true" impedance, so panel 1 shows
your **reference AI inversion** along the same line. It is a different method
with its own low-frequency model, so expect agreement in the pattern, not in
every value. The residual panel is what to watch: it should look like noise.
""")

code("""
sec = {k: posterior_sections(results, times, stack=k) for k in range(3)}
ai = nd.load_volume("AI.sgy")
ref = ai.data[line["il_idx"], line["xl_idx"]]
ref_ai = np.stack([np.interp(times, ai.times, r) for r in ref]) * 1000     # (m/s)(g/cc) -> kg/m2s
ref_ai[ref_ai <= 0] = np.nan          # the reference volume is zero (no data) below its own base horizon
fig, stats = plot_qc(times, line["data"]["near"], ref_ai, sec[0]["Zp_mean"], sec[0]["synthetic_mean"], x=x,
                     title="Norton line, near stack", Z_label="P impedance")
for ax in fig.axes:
    if ax.get_title().startswith("1."):
        ax.set_title("1. Reference AI inversion (for comparison; blank = no data)", fontsize=10)
plt.show()
synth = {s: sec[k]["synthetic_mean"] for k, s in enumerate(STACKS)}
fig, rms = plot_stack_qc(times, line["data"], synth, x=x, title="Fit to each stack")
plt.show()
# residual inside the reservoir interval (Jubilee - 20 ms to Upper_Atlas + 20 ms) against the whole window
T = times[None, :]
inres = (T > line["picks"]["Jubilee"][:, None] - 0.02) & (T < line["picks"]["Atlas"][:, None] + 0.02)
pd.DataFrame({"residual rms, whole window": rms,
              "residual rms, reservoir interval": {s: np.sqrt(np.mean((line["data"][s] - synth[s])[inres] ** 2))
                                                   for s in STACKS},
              "seismic rms, reservoir interval": {s: np.sqrt(np.mean(line["data"][s][inres] ** 2)) for s in STACKS},
              "noise rms used": summary["noise"]}).round(0)
""")

md("""
**Reading the QC.**

* The synthetic (panel 4) contains only the reflections the four-layer model
  can make: the top of the Manx unit, the Jubilee sand, and the top of the
  Atlas shale. The thick Manx and Atlas shales have internal reflections of
  their own, which the model cannot produce, so they appear in the residual.
  That is why the residual over the whole window is larger than the noise
  estimated at the tie.
* Inside the reservoir interval the residual is about half the seismic
  amplitude (the table). The model explains roughly 75-80% of the energy
  there, but the residual is still well above the tie noise. Where Jubilee is
  thick, a single layer cannot reproduce its internal reflections (see the
  thickness plot in Step 7).
* The posterior-mean impedance (panel 3) is blocky by design. The Jubilee
  sand is the low-impedance band. The vertical striping is the trace-by-trace
  inversion: neighbouring traces are inverted independently.
  `delivery_massager.ipynb` shows how to add lateral continuity afterwards.

## Step 7: the answers along the line

For the Jubilee reservoir layer:

* **P(oil)** and **P(brine)**, counted where the layer is present;
* **P(sand present)**: the probability that the layer has not pinched out;
* **net-to-gross** (posterior mean and 10-90% range);
* **time thickness** (median and 10-90% range).
""")

code("""
RES = 2   # layer index of the Jubilee reservoir (0 = overburden)


def answers(results):
    fp = np.array([r.fluid_probabilities()[RES] for r in results])     # [absent, brine, oil, lsg, gas]
    th = np.array([np.quantile(np.diff(r.samples["t"], axis=1)[:, RES], [0.1, 0.5, 0.9]) for r in results])
    ng = np.array([np.quantile(r.samples["NG"][:, RES], [0.1, 0.5, 0.9]) for r in results])
    return dict(p_absent=fp[:, 0], p_brine=fp[:, 1], p_oil=fp[:, 2], thick_ms=1e3 * th, ng=ng)


A = answers(results)
fig, axes = plt.subplots(3, 1, figsize=(13, 9), sharex=True)
axes[0].plot(x, A["p_oil"], "g", label="P(oil)")
axes[0].plot(x, A["p_brine"], "b", label="P(brine)")
axes[0].plot(x, 1 - A["p_absent"], "k:", label="P(sand layer present)")
axes[0].set_ylabel("probability")
axes[0].legend(fontsize=8)
axes[1].fill_between(x, A["ng"][:, 0], A["ng"][:, 2], color="tab:orange", alpha=0.3)
axes[1].plot(x, A["ng"][:, 1], color="tab:orange")
axes[1].set_ylabel("NG (median, 10-90%)")
axes[2].fill_between(x, A["thick_ms"][:, 0], A["thick_ms"][:, 2], color="0.7")
axes[2].plot(x, A["thick_ms"][:, 1], "k", label="inversion")
axes[2].plot(x, 1e3 * (line["picks"]["Atlas"] - line["picks"]["Jubilee"]), "m--", label="horizon picks")
axes[2].set_ylabel("Jubilee thickness (ms)")
axes[2].set_xlabel("crossline")
axes[2].legend(fontsize=8)
for ax in axes:
    for name in well_x:
        ax.axvline(well_x[name], color="r", ls="--", lw=0.8)
axes[0].text(well_x["NORTON_3"], 1.02, "NORTON_3", color="r", ha="center")
axes[0].text(well_x["NORTON_2"], 1.02, "NORTON_2", color="r", ha="center")
plt.show()
""")

code("""
def at_wells(results, A):
    rows = []
    for name, k in [("NORTON_3", k3), ("NORTON_2", k2)]:
        wt = wells_table[(wells_table.well == name) & (wells_table.interval == "Jubilee - Upper_Atlas")].iloc[0]
        rows.append({"well": name, "P(oil) inversion": A["p_oil"][k], "P(brine) inversion": A["p_brine"][k],
                     "well fluid": "oil" if wt["oil sand"] > 0.5 else "brine",
                     "NG inversion (median)": A["ng"][k, 1], "sand fraction in well": wt["wet sand"] + wt["oil sand"],
                     "thickness inversion (ms)": A["thick_ms"][k, 1], "thickness markers (ms)": wt["TWT thickness (ms)"]})
    return pd.DataFrame(rows)


at_wells(results, A)
""")

md("""
**Reading the answers.**

* At **NORTON_3** the inversion finds the oil sand: P(oil) ≈ 1.0, NG 0.95
  (0.98 in the well), and a thickness of 31 ms against 35 ms between the
  markers. Its layer AI (5.7 × 10^6, table in Step 8) is softer than the
  logged oil sand (6.8). The reservoir event there is still about 20% stronger
  than the log synthetic (`wavelet_extraction.ipynb`, section 3c), and the
  inversion makes up for that with a softer sand.
* At **NORTON_2** it leans towards **oil**, P(oil) ≈ 0.77, and that is
  **wrong**: the well found wet sand. NG (0.83 against 0.90) and thickness
  (13 ms against 16 ms) are close. Note that the misreading is a lean, not a
  certainty: P(brine) is about 0.23 there, against 0.003 at NORTON_3.
* Along the line, P(oil) is high almost everywhere the sand is present. So by
  this model, the NORTON_2-like response (soft sand, bright on the far stack)
  is "oil-like" everywhere.
* Between crosslines 2060 and 2160 the time thickness sometimes collapses to
  5-10 ms, where the picks say 30-50 ms. There the Jubilee interval is
  thickest and shows internal reflections. A single reservoir layer cannot
  represent them, so neighbouring traces choose different compromises (a thin
  layer, or NG near 0). Splitting Jubilee into two layers would be the fix.

Before believing a P(oil) map from this setup, test the explanation from
Step 3. If we widen the sand trend's uncertainty, does the answer at NORTON_2
change?

## Step 8: how much of the answer is prior? A sensitivity run

Same data, same wavelets. Only the sand-trend residual sds change, from
vp ±141 / vs ±108 m/s to **vp ±250 / vs ±150 m/s**.
""")

code("""
work_b = Path("norton_inversion_wide_sand")
npj.build_project(work_b, wavelets, summary["noise"], summary["ties"], sand_sd=(250.0, 150.0))
inv_b = Inversion.from_files(work_b / "ModelDescription.xml", work_b / "priors.h5")
results_b = run_or_load(inv_b, work_b, n_samples=300, seed=1, n_jobs=-1)
B = answers(results_b)
fig, ax = plt.subplots(figsize=(13, 3.2))
ax.plot(x, A["p_oil"], "g", label="P(oil), sand trend as fitted")
ax.plot(x, B["p_oil"], "g--", label="P(oil), wide sand trend")
ax.plot(x, 1 - A["p_absent"], "k:", lw=0.8, label="P(sand present), as fitted")
for name in well_x:
    ax.axvline(well_x[name], color="r", ls="--", lw=0.8)
ax.set_xlabel("crossline")
ax.set_ylabel("probability")
ax.legend(fontsize=8)
plt.show()
pd.concat({"as fitted": at_wells(results, A).set_index("well"),
           "wide sand trend": at_wells(results_b, B).set_index("well")}, axis=1)[
    [("as fitted", "P(oil) inversion"), ("wide sand trend", "P(oil) inversion"),
     ("as fitted", "well fluid")]]
""")

code("""
# Posterior of the reservoir sand's vp/vs and the layer's effective AI at each well
rows = []
for label, res in [("as fitted", results), ("wide sand trend", results_b)]:
    for name, k in [("NORTON_3", k3), ("NORTON_2", k2)]:
        s = res[k].samples
        present = np.diff(s["t"], axis=1)[:, RES] > 0
        rows.append({"run": label, "well": name,
                     "sand vp/vs (brine frame)": np.median(s["vp_s"][present, RES] / s["vs_s"][present, RES]),
                     "layer AI (10^6)": np.median(s["Z_eff"][present, RES]) / 1e6,
                     "P(oil)": res[k].fluid_probabilities()[RES][2]})
pd.DataFrame(rows)
""")

md("""
## Summary

* The workflow runs end to end on real data: Bayesian wavelets and noise from
  the tie, horizons as the layer framework, rock physics from the wells, and a
  three-stack Delivery inversion. The fit to all three stacks is at about the
  noise level the tie predicted.
* The oil sand at NORTON_3 is found with confidence and with the right
  thickness.
* The wet sand at NORTON_2 is **misread as oil** (P(oil) ≈ 0.77). Widening
  the sand prior barely moves that (≈ 0.73), so the cause is not how wide the
  sand trend is. It is what the far stacks see: at NORTON_2 they brighten
  about as much as at the oil-filled NORTON_3, more than our brine-sand model
  (vp/vs ≈ 1.88 from a regression) can make. Read the high P(oil) along the
  line in that light: it says "oil-like AVO", and at the one wet well we can
  check, that was not oil.
* What would help, in order: a **shear log over the NORTON_2 Jubilee sand**,
  to show whether this wet sand really has a low vp/vs (then the far-stack
  brightening is lithology, not fluid, and the brine-sand trend should
  change); **two reservoir layers** in Jubilee, for the thick, internally
  layered part of the line; and **more wells**.
* Two earlier problems in this workflow, now fixed, are worth remembering:
  NORTON_2's missing shear log had removed its reservoir sand from the well
  tie, and a wavelet extracted over a wide window underpredicted the reservoir
  event. Both pushed the inversion towards "oil everywhere".

`delivery_massager.ipynb` takes the inversion further: from trace-by-trace
posteriors to maps and realisations that honour the wells.
""")

nb = nbf.v4.new_notebook()
nb["cells"] = cells
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, "norton_inversion.ipynb")
print("wrote norton_inversion.ipynb")
