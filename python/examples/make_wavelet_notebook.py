"""Writes wavelet_extraction.ipynb (run it, then execute the notebook with nbconvert)."""
import nbformat as nbf

cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))   # noqa: E731
code = lambda s: cells.append(nbf.v4.new_code_cell(s.strip("\n")))   # noqa: E731

md("""
# Bayesian wavelet extraction (well tie)

This notebook walks through `pydelivery.welltie`, a Python port of the core of
James Gunning's **WaveletExtractor** (`Docs/WaveletExtraction.pdf`, Gunning &
Glinsky 2006). It is the step that comes *before* a Delivery inversion: the
inversion needs a wavelet and a noise level for every stack, and the extractor
estimates both from wells, seismic and a time-depth relation, **with their
uncertainties**.

Three examples, from easy to hard:

1. **A single reflection** (Java test `SimpleSingleReflection`): the true wavelet
   is known, so we can check the answer.
2. **Bonnie House and Bonnie Hut** (Java test, real data, two wells): we compare
   with the Java code's own outputs.
3. **Norton** (your data): two wells inside the survey, with checkshots and
   markers, and three partial stacks. This produces the wavelets for
   `norton_inversion.ipynb`.

## What the extractor estimates

For a given **wavelet span** (how far the wavelet reaches before and after
t = 0), the unknowns are:

| Unknown | Prior | Notes |
|---|---|---|
| Wavelet coefficients | Gaussian, mean 0, sd = 3 x RMS seismic / 0.1 | Knots spaced at the "Nyquist" rate of the seismic band (0.253 / f_peak); a cubic spline with zero end slopes joins them, so the wavelet tapers to zero at both ends. |
| Time-depth knots (checkshots, markers) | Gaussian on time, sd from the checkshot file | "Stretch and squeeze". Knots with sd = 0 are fixed. |
| Registration shift of the seismic at each well | Gaussian | Systematic timing error between seismic and well. |
| Noise level of each stack | weak prior on log(noise) | Noise = everything the convolutional model does not explain. |

Optional terms: an **interval-velocity likelihood** (the time-depth knots must
not imply velocities far from the sonic), a **peak-arrival constraint** (the
wavelet's main peak sits at t = 0, so timing errors go into the shift rather
than into a displaced wavelet), and an AVO angle factor B.

For each span the code finds the most probable point (maximum a posteriori,
MAP) and fits a Gaussian there (Laplace approximation, paper Appendix 1). The
same Gaussian gives the **marginal likelihood** (evidence) of the span, so
*the span itself gets a posterior probability*. Longer wavelets always fit
better; the evidence asks whether the better fit is worth the extra
coefficients (paper section 4.1).
""")

code("""
import pickle
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pydelivery.io import read_su, write_traces
from pydelivery.welltie import (ExtractionSettings, StackData, WellTieData, extract_wavelet,
                                load_java_extraction)

TESTS = Path("../../au/csiro/JamesGunning/Tests/WaveletExtractorTests")
pd.set_option("display.precision", 4)


def span_table(res):
    rows = []
    for r in res.spans:
        a, b = r.span
        rows.append({"span (ms)": f"{1e3 * a * res.dt_coarse:.1f} to {1e3 * b * res.dt_coarse:.1f}",
                     "knots": r.n_coeffs, "log evidence": r.log_evidence, "P(span)": r.probability,
                     **{f"noise {s.name}": v for s, v in zip(r.problem.wells[0].stacks, r.noise)}})
    return pd.DataFrame(rows)


def plot_wavelet(ax, res, stack=0, n=40, label="most likely", **kw):
    r = res.most_likely
    t, W = res.wavelet_realisations(n, rng=1, stack=stack)
    ax.plot(1e3 * t, W.T, color="0.8", lw=0.6)
    ax.plot(1e3 * r.wavelet_t, r.wavelet_for(stack), "k", lw=2, label=label, **kw)
    sd = r.wavelet_sd_for(stack)
    ax.fill_between(1e3 * r.wavelet_t, r.wavelet_for(stack) - 2 * sd, r.wavelet_for(stack) + 2 * sd,
                    color="tab:blue", alpha=0.2, label="MAP ± 2 sd")
    ax.axvline(0, color="0.5", lw=0.5)
    ax.set_xlabel("time (ms)")
""")

md("""
## 1. A single reflection, with known truth

The fake well has one step in impedance (R ≈ 0.1 at 8000 ft). The seismic is
then a scaled copy of the wavelet, so the extracted wavelet should be the true
one. The Java distribution has two versions of the seismic: noise-free, and
with noise added.
""")

code("""
SSR = TESTS / "SimpleSingleReflection"
true = read_su(SSR / "wavelet.true.su")
t_true = true.t0[0] + true.dt * np.arange(true.n_samples)
results_ssr = {}
for label, f in [("noise-free", "noise=0"), ("noisy", "noise=0.8")]:
    s = read_su(SSR / f"synth_seis.straight-fake_well.{f}.stack.1.su")
    wells, settings = load_java_extraction(
        SSR / "WaveletExtraction.xml", seismic_override={("fake_well", 0): (s.data[0], s.t0[0], s.dt)})
    results_ssr[label] = extract_wavelet(wells, settings)
print(settings)
span_table(results_ssr["noise-free"])
""")

md("""
With noise-free data the evidence picks, with probability 1, the shortest span
that still contains the whole true wavelet (±57 ms; the true wavelet is about
±50 ms long). Longer spans fit just as well but pay for their extra
coefficients. Shorter spans cannot fit.
""")

code("""
span_table(results_ssr["noisy"])
""")

code("""
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
for ax, (label, res) in zip(axes, results_ssr.items()):
    plot_wavelet(ax, res)
    ax.plot(1e3 * t_true, true.data[0], "r--", lw=1.5, label="true wavelet")
    r = res.most_likely
    ax.set_title(f"{label}: most likely span {r.n_coeffs} knots, P = {r.probability:.2f}")
axes[0].legend()
plt.show()
""")

md("""
**Reading the result.** Without noise the wavelet is recovered almost exactly.
With noise:

* the most likely wavelet is close to the truth, which lies inside the ±2 sd
  band nearly everywhere;
* the span probability spreads over the 5-, 7- and 9-knot spans. The data no
  longer say exactly how long the wavelet is.

The grey lines are draws from the full posterior, *including* the span
uncertainty. Those are the wavelets a stochastic inversion should use if it
wants to propagate wavelet uncertainty.
""")

md("""
## 2. Bonnie House and Bonnie Hut: real data, compared with Java

Two wells with good checkshots. One checkshot point at Bonnie House is
uncertain (sd 4 ms); each well has a registration shift (prior sd 10 ms); the
wavelet peak is constrained to arrive at 0 ± 1 ms. These are the README's
settings (`--constrain-peak-arrival 0 1 -c -NLR --fake-Vs`).

Two details of the test data:

* **Bonnie House's seismic minicube is not in the repository.** The Java run's
  plotting file `MLgraphing-file.MOST_LIKELY.BonnieHouse.txt` contains the
  observed trace on the seismic time axis, so we rebuild the House trace from
  it. For Bonnie Hut we interpolate the minicube at the well ourselves. Our
  trace matches Java's to a correlation of 0.988.
* Hut's density log has a 0.4 m gap at 2146.5 m MD. Java uses only the log
  above the first gap, so its Hut tie stops at about 2.17 s.
  `first_log_run_only=True` copies that behaviour. We also use Java's knot
  spacing (5.83 ms), so the spans are identical.
""")

code("""
BON = TESTS / "Bonnie"
g = np.loadtxt(BON / "MLgraphing-file.MOST_LIKELY.BonnieHouse.txt", skiprows=2)
ts, S_true = g[:, 1], g[:, 10]
ok = np.abs(S_true) > 1e-6
grid = np.arange(np.ceil(ts[ok][0] / 0.004) * 0.004, ts[ok][-1], 0.004)
house_trace = np.interp(grid, ts[ok], S_true[ok])

wells_b, settings_b = load_java_extraction(
    BON / "BonnieHousePlusBonnieHut.xml",
    seismic_override={("BonnieHouse", 0): (house_trace, grid[0], 0.004)},
    first_log_run_only=True, peak_arrival=(0.0, 0.001), dt_coarse=0.00583216)
res_b = extract_wavelet(wells_b, settings_b)

java = []
for i in range(6):
    txt = (BON / f"MLparameters.mode.{i}.txt").read_text().splitlines()
    vals = {ln.split()[0]: float(ln.split()[2]) for ln in txt[2:] if ln.split()}
    java.append({"Java noise": vals["noise_stack_0"],
                 "Java shift House (ms)": 1e3 * vals["t_shift_BonnieHouse_0_3sec.su"],
                 "Java shift Hut (ms)": 1e3 * vals["t_shift_BonnieHut_0_3sec.su"]})
tab = span_table(res_b)
tab["shift House (ms)"] = [1e3 * r.value("t_shift_BonnieHouse_BonnieHouse_0_3sec") for r in res_b.spans]
tab["shift Hut (ms)"] = [1e3 * r.value("t_shift_BonnieHut_BonnieHut_0_3sec") for r in res_b.spans]
pd.concat([tab, pd.DataFrame(java)], axis=1)
""")

md("""
**Comparison with Java.**

* **Noise levels agree** to a few percent for the long spans (63.6-64.3
  against 66.5-67.5). Our fits are slightly *better*. Where the two codes
  differ most is the short spans, where we find much better optima.
* **The House registration shift agrees**: −5.9 to −6.9 ms here, against
  Java's −6.0 to −6.4 ms.
* **The Hut shift differs**: +1.3 to +1.4 ms for the long spans and −1.6 ms
  for the most likely span here, against Java's −4.9 to −5.3 ms. The misfit
  at Hut is nearly flat in the shift, with local minima at about −5, −2 and
  +2 ms. The two codes settle in different minima.
* **The most likely span differs**: 3 knots here, 5 knots in Java.

Is our answer just a different local optimum, or a better one? Below we pin
the Hut shift at Java's value and re-run. The fit gets worse (noise rises from
64.4 to 68.1 for the 3-knot span) and the best evidence falls by about 6 log
units. So our optimum is the better one, and the shorter wavelet follows from
it. This is a real-data illustration of the paper's warning: span, timing and
noise are coupled, and the most likely span can change with a few
milliseconds of registration.
""")

code("""
wells_p, settings_p = load_java_extraction(
    BON / "BonnieHousePlusBonnieHut.xml",
    seismic_override={("BonnieHouse", 0): (house_trace, grid[0], 0.004)},
    first_log_run_only=True, peak_arrival=(0.0, 0.001), dt_coarse=0.00583216)
wells_p[1].stacks[0].shift_mean, wells_p[1].stacks[0].shift_sd = -0.00526, 1e-5
res_p = extract_wavelet(wells_p, settings_p)
pd.DataFrame({"knots": [r.n_coeffs for r in res_b.spans],
              "noise, Hut shift free": [r.noise[0] for r in res_b.spans],
              "noise, Hut shift = Java": [r.noise[0] for r in res_p.spans],
              "log evidence, free": [r.log_evidence for r in res_b.spans],
              "log evidence, Java shift": [r.log_evidence for r in res_p.spans]})
""")

code("""
jw = read_su(BON / "MLwavelet.MOST_LIKELY.su")
fig, axes = plt.subplots(1, 3, figsize=(16, 3.8), gridspec_kw=dict(width_ratios=[1, 1.4, 1.4]))
plot_wavelet(axes[0], res_b)
axes[0].plot(1e3 * (jw.t0[0] + jw.dt * np.arange(jw.n_samples)), jw.data[0], "r--", label="Java most likely")
axes[0].legend(fontsize=8)
axes[0].set_title("Bonnie wavelet")
for ax, well, tie in zip(axes[1:], wells_b, res_b.most_likely.ties()):
    d = tie[0]
    ax.plot(d["t"], d["observed"], "k", lw=1, label="observed")
    ax.plot(d["t"], d["synthetic"], "tab:red", lw=1, label="synthetic")
    cc = np.corrcoef(d["observed"], d["synthetic"])[0, 1]
    ax.set_title(f"{well.name}: correlation {cc:.2f}")
    ax.set_xlabel("time (s)")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
""")

md("""
The Bonnie ties are modest (correlations of about 0.4-0.6, as in the Java
run's own outputs). The README calls these "realistic levels of noise". The
wavelet's main trough sits at t = 0, as the peak-arrival constraint asks.
""")

md("""
## 3. Norton: two wells, three partial stacks

Norton has five wells, but only **NORTON_2** and **NORTON_3** lie inside the
seismic cube. NORTON_4 is about 170 m outside its edge; NORTON_1 and NORTON_5
are 0.7-3.7 km away. The stacks are near (8-19°), mid (19-30°) and far
(30-41°). Velocity logs start at about 1430 m TVDss. Both wells have a
checkshot set (`Checkshots.txt`, TVDss and TWT) and markers (`Markers.txt`).

### 3a. Time-depth: checkshots, markers and horizons

The markers are the interpreted tops. Their TWT, the checkshot TWT at the
same depth, and the seismic horizon time at the well agree to within about
4 ms. So the checkshots and the horizons are consistent, and the horizons
are the Upper_Manx, Jubilee and Upper_Atlas tops.
""")

code("""
import norton_data as nd

cs = nd.load_checkshots()
markers = nd.load_markers()
hz = nd.load_horizons()
near = nd.load_stack("near")
rows = []
for name in ["NORTON_2", "NORTON_3"]:
    w = nd.load_well(name)
    fi, fj = near.fractional_index(w.x, w.y)
    i, j = int(round(fi - near.inlines[0])), int(round(fj - near.xlines[0]))
    z, t = cs[name]
    for m, v in markers[name].items():
        h = {"Upper_Manx": "Manx", "Big_Four": "Big Four", "Upper_Atlas": "Atlas"}.get(m, m)
        rows.append({"well": name, "marker": m, "TVDss (m)": v["tvdss"], "marker TWT (ms)": 1e3 * v["twt"],
                     "checkshot TWT (ms)": 1e3 * np.interp(v["tvdss"], z, t),
                     "horizon TWT (ms)": 1e3 * hz[h][i, j] if h in hz else np.nan})
pd.DataFrame(rows).round(1)
""")

md("""
**Log conditioning.** NORTON_2 has **no shear log over the whole Jubilee
sand** (2187-2212 m TVDss) and no density over 2085-2153 m. A sample needs Vp,
Vs and density to enter the synthetic, so without repair the reservoir sand
would simply be missing from the NORTON_2 tie. (A first version of this
notebook had exactly that bug, and NORTON_2 tied badly because of it.)
`norton_data.load_well` fills such gaps from regressions fitted to the same
facies in both wells: Vs from Vp (sand or shale relation) and density from
Vp (shale relation). These are the same regressions the inversion uses.
""")

code("""
rows = []
for name in ["NORTON_2", "NORTON_3"]:
    w = nd.load_well(name)
    z = w.las["DEPT"]
    for curve, mask in w.filled.items():
        if mask.any():
            rows.append({"well": name, "curve": curve, "samples filled": int(mask.sum()),
                         "from (m)": z[mask].min(), "to (m)": z[mask].max()})
pd.DataFrame(rows)
""")

md("""
**Without checkshots**, a first version of this notebook anchored the sonic
on the reference AI inversion instead (it found the log-top time that best
lined up log and inversion impedance). The checkshots show that this anchor
was 11 ms early at NORTON_2 and 36 ms early at NORTON_3. Given a free
registration shift, the extraction moved NORTON_3 by +30 ms, most of the way
back, but it went the wrong way at NORTON_2. Lesson: a few milliseconds
matter, and checkshots are worth having.

### 3b. The tie

One extraction for all three stacks (`sync_stacks=True`): each stack has its
own wavelet (`wavelet_per_stack=True`), but each well has **one** registration
shift, because a well has one time-depth relation whichever stack you look at.
A **peak-arrival constraint** (main peak at 0 ± 2 ms) stops a long wavelet
sliding in time to absorb timing errors. Registration shift prior: ±10 ms.

First, how much should the checkshot knots be allowed to move? Fixed knots
and knots with ±2 or ±3 ms of "stretch and squeeze" use the same data, so
their evidences can be compared directly.
""")

code("""
vols = {s: nd.load_stack(s) for s in ["near", "mid", "far"]}


def norton_wells(knot_sd):
    out = []
    for name in ["NORTON_2", "NORTON_3"]:
        w = nd.load_well(name)
        z, t = cs[name]
        sd = np.where(z < 1000, 0.0, knot_sd)     # shallow knots far above the logs stay fixed
        stacks = [StackData(s, v.trace_at_xy(w.x, w.y), v.t0, v.dt, min_angle=nd.STACKS[s][1],
                            max_angle=nd.STACKS[s][2], shift_sd=0.010) for s, v in vols.items()]
        out.append(WellTieData(name, w.logs, z, t, sd, stacks))
    return out


def norton_settings(**kw):
    return ExtractionSettings(t_start=1.5, t_end=2.25, max_precursor=0.06, max_coda=0.06, sync_stacks=True,
                              wavelet_per_stack=True, peak_arrival=(0.0, 0.002), **kw)


comparison = []
for label, knot_sd in [("fixed knots", 0.0), ("±2 ms stretch", 0.002), ("±3 ms stretch", 0.003)]:
    res = extract_wavelet(norton_wells(knot_sd), norton_settings())
    r = res.most_likely
    comparison.append({"time-depth model": label, "best log evidence": r.log_evidence, "knots": r.n_coeffs,
                       **{f"PEP {s}": p for s, p in zip(vols, r.pep())}})
pd.DataFrame(comparison)
""")

md("""
Letting the knots move by a few milliseconds is strongly supported: the log
evidence rises by about 25 log units, a Bayes factor of order e^25. On its own,
though, a ±3 ms freedom on knots about 20 ms apart could imply interval
velocities far from the sonic. So the final tie adds the paper's
**interval-velocity likelihood** (the knots must imply velocities within about
5% of the upscaled sonic). That adds data, so its evidence is no longer
comparable with the table above; it is the physically safer choice.
""")

code("""
wells_n = norton_wells(0.003)
res_n = extract_wavelet(wells_n, norton_settings(vint_sd_fraction=0.05))
print(res_n.summary())
r_n = res_n.most_likely
shifts = {n: 1e3 * r_n.value(f"t_shift_{n}") for n in ["NORTON_2", "NORTON_3"]}
print("registration shifts (ms):", {k: round(v, 1) for k, v in shifts.items()})
moved = np.array([1e3 * (v - p.mean) for p, v in zip(r_n.problem.params, r_n.m) if p.kind == "knot"])
print(f"checkshot knots moved by {np.mean(np.abs(moved)):.1f} ms on average (largest {np.max(np.abs(moved)):.1f} ms)")
""")

code("""
rows = []
for well, tie in zip(wells_n, r_n.ties()):
    for st, d in zip(well.stacks, tie):
        rows.append({"well": well.name, "stack": st.name,
                     "correlation": np.corrcoef(d["observed"], d["synthetic"])[0, 1],
                     "PEP (energy predicted)": 1 - np.sum(d["residual"] ** 2) / np.sum(d["observed"] ** 2)})
pd.DataFrame(rows).pivot(index="well", columns="stack")
""")

md("""
**Reading the Norton tie.**

* The registration shifts are **about +2 ms** at both wells. The checkshots
  were already good, and the extraction barely moves them.
* The evidence chooses a **short wavelet**: 3 knots, a span of about ±14 ms
  at a 7.2 ms knot spacing. Longer wavelets fit only marginally better (the
  noise per span is in the table). A short most-likely wavelet means the data
  pin down the main lobe and not much of the side lobes. It is not the
  "everything on the shortest span" warning sign: the 1-knot wavelet is
  decisively worse.
* **Both wells tie about equally well**: correlations of about 0.72-0.76 on
  the near and mid stacks, and about 0.63 on the far stack. Before the log
  conditioning above, NORTON_2 tied much worse (0.61, 0.57 and 0.35), because
  its reservoir sand was missing from the synthetic.
* The **far stack** ties worst at both wells and has the highest noise. That
  is common (NMO stretch, residual moveout, anisotropy), and the inversion
  will weight the far stack less because its noise is larger.
""")

code("""
fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), sharey=True)
for k, (ax, s) in enumerate(zip(axes, vols)):
    plot_wavelet(ax, res_n, stack=k)
    ax.set_title(f"{s} stack wavelet ({nd.STACKS[s][1]:g}-{nd.STACKS[s][2]:g}°)")
axes[0].legend(fontsize=8)
plt.show()

fig, axes = plt.subplots(2, 3, figsize=(15, 6), sharex="row")
for i, (well, tie) in enumerate(zip(wells_n, r_n.ties())):
    for k, d in enumerate(tie):
        ax = axes[i, k]
        ax.plot(d["t"], d["observed"], "k", lw=1, label="observed")
        ax.plot(d["t"], d["synthetic"], "tab:red", lw=1, label="synthetic")
        ax.set_title(f"{well.name}, {well.stacks[k].name}: r = {np.corrcoef(d['observed'], d['synthetic'])[0, 1]:.2f}")
axes[0, 0].legend(fontsize=8)
for ax in axes[1]:
    ax.set_xlabel("well time (s)")
plt.tight_layout()
plt.show()
""")

md("""
### 3c. Which window? Centre it on the inversion target

Look at the big Jubilee event in the ties above. At both wells the synthetic
**underpredicts** it: by about 1.1-1.4 times on the near and mid stacks, and
about 2 times on the far. The 1.5-2.25 s window holds many weak reflections
that the log synthetic matches only roughly. A least-squares wavelet scale is
then biased low (an imperfect predictor attenuates the fitted scale), and the
strong reservoir event is the casualty. An inversion run with such a wavelet
has to make the reservoir too soft to match it.

The paper's advice is to extract the wavelet for inversion in a window
centred on the inversion target (section 2.1). The table compares the full
window with 1.80-2.20 s, which brackets Upper_Manx to below Upper_Atlas at
both wells.
""")

code("""
res_t = extract_wavelet(wells_n, ExtractionSettings(
    t_start=1.80, t_end=2.20, max_precursor=0.06, max_coda=0.06, sync_stacks=True, wavelet_per_stack=True,
    peak_arrival=(0.0, 0.002), vint_sd_fraction=0.05))
print(res_t.summary())
rows = []
for label, res in [("1.50-2.25 s", res_n), ("1.80-2.20 s (target)", res_t)]:
    r = res.most_likely
    for well, tie in zip(wells_n, r.ties()):
        tj, ta = markers[well.name]["Jubilee"]["twt"], markers[well.name]["Upper_Atlas"]["twt"]
        for st, d in zip(well.stacks, tie):
            win = (d["t"] > tj - 0.025) & (d["t"] < ta + 0.025)
            rows.append({"window": label, "well": well.name, "stack": st.name,
                         "correlation": np.corrcoef(d["observed"], d["synthetic"])[0, 1],
                         "reservoir RMS observed / synthetic": np.sqrt(np.mean(d["observed"][win] ** 2))
                         / np.sqrt(np.mean(d["synthetic"][win] ** 2))})
pd.DataFrame(rows).pivot_table(index=["window", "well"], columns="stack").round(2)
""")

md("""
The target window ties better on every stack (correlations of about 0.8-0.9),
and the reservoir event is now predicted at about its observed strength
(ratios of 0.9-1.2). Its noise levels are lower, and its wavelets are larger,
by about a third on the far stack. The evidence prefers 5 knots here. These
are the wavelets and noise levels the inversion uses.
""")

code("""
fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), sharey=True)
for k, (ax, s) in enumerate(zip(axes, vols)):
    plot_wavelet(ax, res_t, stack=k, label="target window")
    ax.plot(1e3 * res_n.most_likely.wavelet_t, res_n.most_likely.wavelet_for(k), "r--", lw=1, label="full window")
    ax.set_title(f"{s} stack wavelet ({nd.STACKS[s][1]:g}-{nd.STACKS[s][2]:g}°)")
axes[0].legend(fontsize=8)
plt.show()
""")

md("""
### 3d. Save the wavelets and noise levels for the inversion

The most likely target-window wavelet of each stack is written as an HDF5
trace (t0 < 0, the format `pydelivery` reads). Each well's time-depth
relation (from the full-window tie, which spans the whole log) is saved in
*seismic* time (the MAP checkshot times plus the registration shift), so the
inversion notebook can convert horizon times to depth. The noise levels are
the noise at the tie, which includes every modelling error; we use them as
Delivery's `noise_rms`.
""")

code("""
out = Path("norton_wavelets")
out.mkdir(exist_ok=True)
names = list(vols)
r_t = res_t.most_likely
for k, s in enumerate(names):
    write_traces(out / f"wavelet_{s}.h5", res_t.to_traceset(stack=k))
# time-depth over the whole logged interval: the full-window tie's checkshot knots and shift
_, knots_map, shifts_map, _ = r_n.problem._unpack(r_n.m)
ties = {w.name: (knots_map[i] + shifts_map[i, 0], w.knot_z) for i, w in enumerate(wells_n)}
summary = dict(noise={s: float(r_t.noise[k]) for k, s in enumerate(names)}, ties=ties, shifts=shifts,
               span_ms=1e3 * r_t.span[1] * res_t.dt_coarse, window=(1.80, 2.20))
pickle.dump(summary, open(out / "tie_summary.pkl", "wb"))
pd.Series(summary["noise"], name="noise rms at the tie").to_frame()
""")

md("""
## What is ported, and what is not

Ported: multi-span extraction with Laplace evidence, all three span modes
(`centred`, `longest`, `all`), uncertain checkshot and marker knots,
registration shifts (per well, per stack, shared), noise estimation, the
interval-velocity likelihood, the peak-arrival constraint, the AVO B factor,
log blocking (Hawkins-style aggregative segmentation and Backus averaging),
fake Vs, reading of the Java XML, LAS and geoEAS files and SU minicubes, and
posterior wavelet realisations.

Two additions over the Java code: **per-stack wavelets with one registration
shift per well**, which the Norton tie needed, and **continuation between
spans** (each span is also started from the previous span's timing), which
removes most of the local-optimum noise in the span evidence.

Not yet ported: lateral positioning errors and deviated wells (wells are
treated as vertical at the trace used), phase constraints, the far-stack
stretch-and-scale coupling, Zoeppritz and Shuey reflectivity, PS data, and the
Monte Carlo significance test with simulated minicubes (paper section 5).
""")

nb = nbf.v4.new_notebook()
nb["cells"] = cells
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, "wavelet_extraction.ipynb")
print("wrote wavelet_extraction.ipynb")
