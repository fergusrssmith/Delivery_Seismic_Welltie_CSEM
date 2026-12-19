# Delivery: Bayesian seismic inversion, well ties and the massager, with a Python port

This repository is a fork of CSIRO's
[Delivery_Seismic_Welltie_CSEM](https://github.com/csiro/Delivery_Seismic_Welltie_CSEM),
the open-source suite by James Gunning (CSIRO) and Mike Glinsky (BHP Billiton).
The original suite is written in Java, C and Fortran. It contains:

* **Delivery**, a trace-by-trace Bayesian seismic inverter;
* a **wavelet extractor** for well ties;
* **DeliveryMassager**, a post-processor;
* **Delivery4D**, a time-lapse version;
* a **1-D CSEM** inverter.

This fork adds **`pydelivery`** in [`python/`](python/), an AI-assisted
rewrite in pure Python of three parts of the suite:

| Part | Original | Python | Example notebooks |
|---|---|---|---|
| Seismic inverter | `delivery` (Java) | [`pydelivery`](python/src/pydelivery/) | `synthetic_wedge`, `fluid_contacts`, `partial_stacks`, `brine_sand_avo`, `lateral_continuity`, `norton_inversion` |
| Bayesian wavelet extractor (well tie) | `waveletExtractor` (Java) | [`pydelivery.welltie`](python/src/pydelivery/welltie/) | `wavelet_extraction` |
| Post-processor to maps and volumes | `deliveryMassager` (C) | [`pydelivery.massager`](python/src/pydelivery/massager.py) | `delivery_massager` |

Each part is checked against the original's own test problems where there are
any. No Java or Seismic Unix is needed. Seismic is read and written as HDF5,
NumPy or SEG-Y, and wells as LAS. The Java, C and Fortran code is unchanged
from the CSIRO original. Its README is kept as
[`README_ORIGINAL.txt`](README_ORIGINAL.txt).

**Where to find things**

* The code: [`python/src/pydelivery/`](python/src/pydelivery/). Start with
  [`python/README.md`](python/README.md), the reference for installation, XML
  controls, data formats, the command line and validation against Java.
* Method notes for the wavelet extractor and the massager, with the
  comparison against Java:
  [`python/docs/WAVELET_EXTRACTION.md`](python/docs/WAVELET_EXTRACTION.md).
* The notebooks: [`python/examples/`](python/examples/), all committed with
  their outputs (see [Notebooks](#notebooks)).
* The method papers: [`Docs/`](Docs/).

All figures on this page come from those notebooks. The
[synthetic examples](#examples) have a known truth. The
[real-data examples](#real-data-the-norton-training-set) use the Norton
training data set: two wells, checkshots, horizons and three partial stacks.

---

## What Delivery does

Most seismic inversions turn a seismic trace into a smooth impedance log.
Delivery instead inverts each trace into a **small stack of geological
layers**. It does not return one "best" model. It returns **thousands of
posterior samples**, and each sample is a complete layered earth model that
fits the seismic within the noise and agrees with the prior geology.

For every layer, a sample contains:

| Quantity | Meaning |
|---|---|
| Top time and depth | Where the layer is. Layers can **pinch out** (zero thickness). |
| Net-to-gross (NG) | Sand fraction of a sand/shale laminate. It can be exactly 0 or 1. |
| Rock properties | vp, vs and density of the sand and shale members, drawn about depth trends |
| Pore fluid | Brine, oil, low-saturation gas or gas, chosen from **discrete fluid states** |
| Effective properties | Impedances, reflection coefficients and synthetics for each stack |

You then ask geological questions directly of the samples:

* How thick is the sand, and how sure are we?
* What is the probability that it has pinched out?
* What is the probability of gas rather than brine?
* Where is the gas-oil contact?

The method is set out in [`Docs/DeliveryPaper.pdf`](Docs/DeliveryPaper.pdf)
(Gunning & Glinsky, *Computers & Geosciences*, 2004).

### Why the discrete geology matters

A smooth inversion cannot say "this sand is absent at this trace with 70 %
probability", and it cannot say "this layer holds gas or brine but nothing in
between". Delivery can, because its model is built from:

* **Discrete fluid states.** Each combination of fluids across the layers is
  a separate model. Density ordering can be enforced, so gas never lies
  beneath brine in a connected unit.
* **Pinch-outs** through time truncation. A layer whose base would sit above
  its top gets zero thickness, so "absent" carries real probability.
* **Truncated NG and saturations.** Values pile up at 0 or 1 instead of being
  smeared across them.
* **Fluid contacts in depth.** A layer crossed by a contact splits into
  sub-layers, and the contact itself reflects.

The Python port keeps all of these.

---

## The workflow

The three ported parts make one chain. The **well tie** turns wells and
seismic into a wavelet and a noise level for each stack. The **inversion**
turns seismic, horizons and rock physics into posterior samples, trace by
trace. The **massager** turns those samples into maps, realisations and
volumes that honour the wells.

```mermaid
flowchart LR
    L[Well logs,<br/>checkshots, markers] --> WT
    S[Partial stacks] --> WT[Bayesian well tie<br/>pydelivery.welltie]
    WT --> W[Wavelet and noise<br/>for each stack]
    W --> D[Delivery inversion<br/>trace by trace]
    S --> D
    H[Horizons,<br/>rock-physics trends] --> D
    D --> P[Posterior samples]
    P --> MS[Massager<br/>pydelivery.massager]
    L --> MS
    MS --> R[Maps, realisations,<br/>volumes]
```

The rest of this section is about the inversion itself.

```mermaid
flowchart LR
    subgraph Inputs
        X[ModelDescription.xml<br/>layers, rock trends,<br/>fluids, stacks]
        S[Seismic stacks<br/>near / mid / far]
        W[Wavelets<br/>+ noise levels]
        P[Prior table<br/>picked horizons,<br/>areal priors]
    end
    X & S & W & P --> T[For each trace]
    T --> F[Enumerate<br/>fluid states]
    F --> M[Find modes<br/>LM + global time scan]
    M --> R[RJ-MCMC sampling<br/>across modes and<br/>fluid states]
    R --> O[Posterior samples<br/>results.h5]
    O --> Q[QC and answers<br/>impedance sections,<br/>thickness, P pinch-out,<br/>P gas, contacts]
```

### 1. Describe the problem

There are four inputs:

* **`ModelDescription.xml`**: the same format the Java code uses. It holds:
  * the layer framework, top to bottom;
  * a rock-physics trend for each rock type (vp, vs and density against depth);
  * fluid properties, with the prior probability of each fluid in each layer;
  * the seismic stacks, with their wavelets and noise levels.
* **Seismic**: one or more PP stacks. A stack is defined either as Delivery
  defines it (an offset range plus a stacking velocity) or as an **angle
  range** (for example 5–15°, 15–25° and 25–35°).
* **Wavelets**: one per stack.
* **A prior table**: values that change from trace to trace, chiefly the
  interpreter's horizon picks with their uncertainty. Any XML value can be
  overridden trace by trace.

`pydelivery.describe.show(cfg)` lays the whole parametrisation out as grouped
tables (seismic, framework, trends, fluids, contacts and the implied rock
properties), so you don't have to read raw XML.

### 2. Forward model

Each sample is turned into synthetic seismic in five steps:

1. Take the rock properties from the trends, plus a residual for each sample.
2. Substitute the pore fluid into the sand with **Gassmann**'s equation.
3. Mix sand and shale by NG with **Backus** averaging.
4. Compute the reflection coefficient at each layer top. This uses Delivery's
   small-angle form or Aki–Richards averaged over each stack's angle range.
5. Spread the reflections onto the seismic samples and convolve them with the
   wavelet.

Pinched-out layers drop out of the reflectivity. The likelihood compares the
synthetic with the data at roughly independent sample points spaced
0.253 / f_peak apart, so correlated noise is not over-counted.

### 3. Find the modes

The posterior is strongly **multimodal**. There is one family of solutions for
each fluid state, and within a family there are loop-skip alternatives,
where a layer is placed one cycle too early or too late. For every fluid
state, Levenberg–Marquardt optimisation runs from many starts, including:

* deliberately pinched-out starts;
* a **global scan in time**, which stops about 3 % of wedge traces from
  locking onto a loop-skip.

A Laplace approximation weights each mode.

### 4. Sample the posterior

A batched **reversible-jump, mode-jumping MCMC** (64 chains at once) samples
within each mode and jumps between modes and fluid states. The result is a
set of samples whose fluid-state frequencies are the posterior fluid
probabilities. Traces are independent, so they run in parallel on all cores.

### 5. QC and interpret

A synthetic test uses the standard five-panel QC:

1. true impedance;
2. input seismic;
3. estimated impedance;
4. synthetic from the estimate;
5. the residual.

The residual should look like the added noise. After that, the samples give
thickness ranges, pinch-out and fluid probabilities, contact depths, AI–SI
cross-plots and K-means facies.

---

## Examples

### A gas-sand wedge (`synthetic_wedge.ipynb`)

The model is a 200-trace gas sand in shale, thinning from 40 ms to nothing at
trace 130. Noise is added, and the inversion starts from deliberately noisy
horizon picks with a 50/50 prior on gas against brine.

![True model: a gas sand wedge](Docs/images/wedge_truth.png)

The five-panel QC shows the inverted impedance (panel 3) reproducing the wedge.
The synthetic matches the data, and the residual (panel 5) is noise only.
Vertical striping in the shale is trace-by-trace scatter in the rock
properties, which the seismic does not constrain.

![Five-panel inversion QC](Docs/images/wedge_qc.png)

The geological answers are as follows:

* The median thickness follows the truth closely, and much more tightly than
  the picks it started from.
* Beyond the tip the inversion does not invent a thickness. It gives a
  **probability of pinch-out**, mostly 60–95 %.
* Where the sand is thick, the 50/50 prior becomes **about 99 % gas**.

![Thickness and pinch-out probability](Docs/images/wedge_thickness_pinchout.png)

![Fluid probabilities](Docs/images/wedge_fluid_probabilities.png)

### Fluid contacts (`fluid_contacts.ipynb`)

This example is `Simple3LayerContactsTestProblem` from the Java distribution.
A dipping sand crosses a gas-oil contact at 2050 m and an oil-brine contact at
2120 m. The contacts split the sand into sub-layers, and each sub-layer
reflects.

![Ground truth: gas, oil and brine legs](Docs/images/contacts_truth.png)

The inversion starts with both contacts 20–25 m wrong. Where a contact cuts
the sand, the seismic sees it:

* the gas-oil contact homes in on 2050 m, to about ±10 m;
* the weaker oil-brine contact moves most of the way, to 2122–2129 m.

Where a contact lies outside the sand, the estimate rightly stays close to
the prior.

![Contacts recovered from wrong starting guesses](Docs/images/contacts_recovered.png)

### Partial-angle stacks: a brine sand (`brine_sand_avo.ipynb`, `partial_stacks.ipynb`)

A brine sand with the same P impedance as shale is nearly invisible on a near
stack. Here the same wedge is recorded as three partial stacks (5–15°, 15–25°
and 25–35°), and inverting all three is compared with inverting the near
stack alone. The far angles see the sand through its **S-impedance**
contrast:

| | Near only | Three stacks |
|---|---|---|
| Thickness error (RMS) | 6.4 ms | 2.0 ms |
| P10–P90 thickness width | 21 ms | 6 ms |
| P(sand present) at the thin end | 0.51 | 0.76 |
| False sand beyond the pinch-out | 0.28 | 0.14 |
| Brine sand found by K-means | 83 % | 90 % |

![Brine wedge: near only vs three partial stacks](Docs/images/brine_near_vs_partial.png)

For the gas wedge, the near stack already settles the fluid, and the far
stacks mainly tighten **vp/vs**: its standard deviation falls from 0.14 to
0.08. The AI–SI cross-plot shows why this matters. With the near stack alone,
S impedance simply follows the rock-physics trend, so the tidy cross-plot is
mostly prior. With partial stacks, the shear information comes from the data.

![AI-SI cross-plot with K-means clusters](Docs/images/partial_stacks_crossplot.png)

Seismic of any angle measures **contrasts**, not absolute levels. Absolute
impedance still comes from the prior trends, or from wells.

### Experimental: lateral continuity (`lateral_continuity.ipynb`)

Delivery inverts every trace independently, which leaves vertical striping in
poorly constrained properties. `pydelivery.lateral` adds a correlated prior
along the line (an AR(1) chain with correlation length L traces) on rock
properties only. It combines the traces with an exact Gaussian smoother and
then re-inverts each trace.

The shale impedance jitter falls 5–6×. Fit, geometry, pinch-outs and fluids
are essentially unchanged, because times and fluid states are still decided
trace by trace.

![Lateral prior: trace-by-trace vs L = 10 and L = 50](Docs/images/lateral_prior_sections.png)

---

## Real data: the Norton training set

These three notebooks run the whole chain on real data. Only **NORTON_2** and
**NORTON_3** of the five Norton wells lie inside the seismic survey, which has
near (8-19°), mid (19-30°) and far (30-41°) stacks. The target is the
**Jubilee** interval: oil sand at NORTON_3 (53 m, Sw ≈ 0.31) and wet sand at
NORTON_2 (25 m). The data are not in the repository; the notebooks are
committed with their outputs.

### Bayesian well tie and wavelet extraction (`wavelet_extraction.ipynb`)

The extractor estimates a wavelet for each stack together with its
uncertainty, the noise level, small timing shifts between well and seismic,
and a little "stretch and squeeze" of the checkshots. It does not ask you to
choose the wavelet length. Each candidate length gets a **posterior
probability** from the Bayesian evidence: longer wavelets always fit better,
but they have to earn their extra coefficients.

First, the Java test problem with a single reflection, where the true wavelet
is known. Without noise the wavelet is recovered almost exactly, and the
evidence picks the shortest length that contains it. With noise, the posterior draws
(grey) show what the data cannot pin down.

![Single-reflection test: recovered against true wavelet](Docs/images/welltie_single_reflection.png)

On **Bonnie**, two real wells shipped with the Java code, the House timing
shift agrees with the Java outputs. The noise levels are close, and slightly
lower, because the fits are better. At Hut the Python code finds a better
optimum than the Java run did (higher evidence by about 6 log units), so it
prefers a shorter wavelet.

At **Norton**, the checkshots, markers and horizons agree to about 4 ms. One
extraction covers all three stacks: each stack gets its own wavelet, but
each well has one timing shift. Two lessons came out of the tie:

* **Condition the logs.** NORTON_2 has no shear log over its reservoir sand.
  Unrepaired, that sand silently dropped out of the synthetic. Filling Vs and
  density gaps from facies regressions fixed the tie.
* **Centre the window on the target.** Over a wide 1.5-2.25 s window the
  fitted wavelets underpredict the bright reservoir event, by up to 2 times
  on the far stack. A 1.80-2.20 s window ties at correlations of 0.81-0.89 on
  every stack at both wells. Those are the wavelets the inversion uses.

![Norton ties: observed against synthetic, both wells, near, mid and far](Docs/images/welltie_norton_ties.png)

*Ties over the full 1.5-2.25 s window, after log conditioning.*

![Norton wavelets: target window against full window](Docs/images/welltie_norton_wavelets.png)

*Wavelets from the target window (black, with posterior draws and a ±2 sd
band) against the full-window wavelets (red dashes).*

### A three-stack inversion through two wells (`norton_inversion.ipynb`)

The inversion runs along a straight line through both wells, 126 traces,
inverting the near, mid and far stacks together. The model has four layers
whose times come from the horizons: overburden shale, the Manx unit, the
Jubilee reservoir and the Atlas shale.

![Near, mid and far stacks along the well line, with horizons](Docs/images/norton_sections.png)

The rock physics comes from the logs. The shallow wet sands are much softer
than the reservoir, so the reservoir's brine-sand trend is built by
**fluid-substituting the NORTON_3 oil sands to brine** (Gassmann); Delivery
then puts the oil back for each sample that holds oil.

![Rock physics from the wells: vp-depth, vs-vp, and AI against vp/vs](Docs/images/norton_rock_physics.png)

The QC compares the posterior-mean impedance with your reference AI
inversion (a different method, shown for comparison, not as truth). The
four-layer model reproduces most of the Jubilee event on all three stacks
(about 75-80% of its energy). The thick shales' own internal reflections stay
in the residual, because the model has no layers to make them.

![Five-panel QC along the Norton line](Docs/images/norton_qc.png)

The answers along the line: P(oil) in the Jubilee reservoir, its net-to-gross
and its thickness.

![P(oil), net-to-gross and thickness of the Jubilee reservoir along the line](Docs/images/norton_line_answers.png)

| | NORTON_3 | NORTON_2 |
|---|---|---|
| Well | oil sand; 98% sand; 35 ms | **wet** sand; 90% sand; 16 ms |
| Inversion | P(oil) 1.0; NG 0.95; 31 ms | P(oil) **0.77**; NG 0.83; 13 ms |

The oil sand at NORTON_3 is found. **The wet sand at NORTON_2 is misread as
oil**, though with much less certainty. Widening the sand prior barely
changes that (P(oil) 0.73). At NORTON_2 the far stack brightens about as much
as at the oil-filled NORTON_3, more than the brine-sand model can make. So a
high P(oil) on this line means "oil-like AVO", and at the one wet well we can
check, that was not oil. A shear log over the NORTON_2 sand would settle it.
Where Jubilee is thickest and internally layered, one reservoir layer is not
enough, and the thickness collapses at some traces. Two reservoir layers
would fix that.

### The massager: from trace posteriors to maps and volumes (`delivery_massager.ipynb`)

Delivery's traces are inverted independently, so its samples have **no
lateral correlation**. The massager does five things:

1. takes each trace's median (not its mean, which invents thin sand where
   layers pinch out) and its covariance;
2. smooths both onto a map grid;
3. kriges the trend through the wells;
4. applies the truncation rules (net sand ≤ thickness, NG = net sand /
   thickness);
5. draws realisations that combine the inversion's vertical correlations
   with a geological variogram.

A synthetic lobe with a known truth shows each step:

![Massager steps on a synthetic lobe](Docs/images/massager_steps.png)

The point for volumes: **naive resampling of independent trace posteriors
understates the volume uncertainty about five times**, and here its range
misses the truth by a wide margin. The massaged range without wells contains
it. All the estimates are biased high where the lobe pinches out (the paper's
"thin-layer" problem), and with only two wells the conditioned range misses
the truth too. The notebook quantifies both.

![Net sand volume: naive resampling against massaged realisations](Docs/images/massager_volumes.png)

On Norton, a coarse-grid inversion (234 traces over the survey) is massaged
onto the full grid and conditioned to both wells.

![Norton: P(oil) at the inverted traces, thickness, and net oil column before and after well conditioning](Docs/images/massager_norton_maps.png)

The oil-filled pore volume of the Jubilee reservoir conditioned to the wells
is **P10 / P50 / P90 = 17.1 / 19.6 / 22.0 million m3**. Naive resampling
gives 17.2 / 18.1 / 19.0, a range about 3 times too narrow. As the inversion
notebook warns, the volume is only as good as the fluid answer behind it.

---

## Quick start (Python)

```bash
git clone https://github.com/fergusrssmith/Delivery_Seismic_Welltie_CSEM
cd Delivery_Seismic_Welltie_CSEM/python
pip install -e ".[test,notebook]"
pytest                                   # 62 tests, about a minute
jupyter notebook examples/synthetic_wedge.ipynb
```

From the command line:

```bash
pydelivery import-java ModelDescription.xml project_py -m prior_traces.su   # one-off, from a Java project
pydelivery invert project_py/ModelDescription.xml -m project_py/priors.h5 -N 500 -o results.h5
pydelivery summary results.h5 --property NG
```

From Python:

```python
from pydelivery import Inversion
inv = Inversion.from_files("ModelDescription.xml", "priors.h5")
results = inv.run(n_samples=500, seed=1, n_jobs=-1)
r = results[0]
r.fluid_probabilities()          # per layer: [absent, brine, oil, lsg, gas]
r.pinchout_probability()
r.quantile("thickness", [0.1, 0.5, 0.9])
```

The wavelet extractor runs Java `WaveletExtraction.xml` projects directly, and
the massager takes posterior samples at any set of trace positions:

```bash
pydelivery extract-wavelet WaveletExtraction.xml --fake-Vs --constrain-peak-arrival 0 1 -o wavelet.h5
```

```python
from pydelivery.welltie import load_java_extraction, extract_wavelet
wells, settings = load_java_extraction("WaveletExtraction.xml", peak_arrival=(0.0, 0.001))
res = extract_wavelet(wells, settings)
print(res.summary())                 # every wavelet length: evidence, probability, noise per stack

from pydelivery.massager import Variogram, massage
mm = massage(x, y, samples, ["thickness", "net_sand"], gx, gy,
             trend_variogram=Variogram(300.0), interp_variogram=Variogram(1200.0), wells=observations)
mm.trend, mm.sd_map("thickness"), mm.realisations(100)
```

[`python/README.md`](python/README.md) is the full reference. It covers XML
controls, data formats, output properties, validation against Java and design
notes. [`python/docs/WAVELET_EXTRACTION.md`](python/docs/WAVELET_EXTRACTION.md)
covers the wavelet extractor and the massager.

### Notebooks

| Notebook | What it shows | Runtime (4 cores) |
|---|---|---|
| [`synthetic_wedge`](python/examples/synthetic_wedge.ipynb) | Tutorial: build, invert and QC a gas-sand wedge step by step, with guidance on choosing every parameter | ~5 min |
| [`fluid_contacts`](python/examples/fluid_contacts.ipynb) | Gas/oil/brine contacts with known truth: contacts known, contacts wrong, depth control | ~3 min |
| [`partial_stacks`](python/examples/partial_stacks.ipynb) | Gas wedge from three angle stacks against the near stack alone; AI–SI and K-means | ~12 min |
| [`brine_sand_avo`](python/examples/brine_sand_avo.ipynb) | Brine wedge (AI same as shale): where partial stacks change the answer | ~15 min |
| [`lateral_continuity`](python/examples/lateral_continuity.ipynb) | Experimental lateral prior between traces | ~13 min |
| [`wavelet_extraction`](python/examples/wavelet_extraction.ipynb) | Bayesian well tie and wavelet extraction (`pydelivery.welltie`): Java test problems, comparison with Java, then three partial stacks at two real wells | ~5 min (2 cores) |
| [`norton_inversion`](python/examples/norton_inversion.ipynb) | Real-data inversion of near, mid and far stacks through two wells; rock physics from logs; a sensitivity run on the sand prior | ~30 min (2 cores) |
| [`delivery_massager`](python/examples/delivery_massager.ipynb) | DeliveryMassager (`pydelivery.massager`): trace posteriors to maps, well-conditioned realisations and volumes | ~20 min (2 cores) |

All notebooks are committed with their outputs, so they can be read on
GitHub without running anything. The three real-data notebooks need the
Norton training data, which is not in the repository (see
[`python/README.md`](python/README.md)). Method notes for the wavelet extractor
and the massager are in
[`python/docs/WAVELET_EXTRACTION.md`](python/docs/WAVELET_EXTRACTION.md).

---

## Repository layout

| Path | Contents |
|---|---|
| [`python/`](python/) | **pydelivery**: the inverter, `welltie` (wavelet extraction) and `massager` in `src/pydelivery`; tests; example notebooks; validation against Java. Start at [`python/README.md`](python/README.md). |
| [`Docs/`](Docs/) | The method papers: Delivery, wavelet extraction, DeliveryMassager, Delivery4D and CSEM 1-D. `Docs/images/` holds the figures on this page. |
| [`au/csiro/JamesGunning/`](au/csiro/JamesGunning/) | Original Java source, including the test problems in `Tests/InverterTests`, `Tests/WaveletExtractorTests` and others |
| [`NativeCodes/`](NativeCodes/) | Original C/Fortran source for DeliveryMassager |
| [`XMLeditor/`](XMLeditor/) | Original GUI XML editor for model files |
| [`schemas/`](schemas/) | XSD schemas for the XML files |
| [`scripts/`](scripts/), [`jars/`](jars/) | Launch scripts and libraries for the Java tools |
| [`README_ORIGINAL.txt`](README_ORIGINAL.txt) | The original CSIRO README: Java setup, examples, rebuilding |

## Status and limitations of the Python port

* **Ported:** the seismic inverter (`delivery`), with every XML control except
  PS (converted-wave) data. This includes fluid contacts, vertical model
  stacking, isopach constraints, hard-rock mixtures and multiple PP stacks
  defined by angle or offset.
* **Ported (core):** the Bayesian wavelet extractor (`pydelivery.welltie`:
  multi-span evidence, checkshot stretch, registration shifts, noise,
  interval-velocity and peak-arrival terms, per-stack wavelets) and
  DeliveryMassager (`pydelivery.massager`: smoothing, well conditioning,
  p-field realisations on regular grids). Their limitations are in
  `python/docs/WAVELET_EXTRACTION.md`.
* **Not yet ported:**
  * Delivery4D;
  * the CSEM inverter.

  These remain available in the original Java and C code.
* **Not implemented:** depth self-consistency, which is also switched off in
  the Java build.
* **Experimental:** the lateral prior. It is 1-D, along a line, and couples
  rock properties only.
* **Speed:** about 1–3 s per trace for 1000 samples on a CPU. The code is
  batched NumPy, so a GPU backend (JAX or CuPy) is possible but has not been
  written.

## Credits and licence

Delivery and its method are the work of **James Gunning** (CSIRO), with the
overall design concept by **Mike Glinsky** (BHP Billiton). The wavelet
extractor is by Gunning and Glinsky (2006), and DeliveryMassager by Gunning,
Glinsky and White (2007). See [`CREDITS`](CREDITS) for the full list of
contributors to the original code.
The Python port is an independent, AI-assisted rewrite by the maintainer of
this fork.

The licence terms are those of the original. Delivery is © 2006 BHP Billiton
and distributed under the GNU GPL version 2, with some portions under BSD; see
[`LICENCE.README.TXT`](LICENCE.README.TXT) and [`LICENCE_GPL`](LICENCE_GPL).
`pydelivery` is released under the GPL v2 or later.
