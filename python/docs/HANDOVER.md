# Handover: pydelivery (Python port of CSIRO Delivery)

**Update (2026-12-19, branch `claude/welltie-norton`, fast-forwarded to master the same day).**
* New `pydelivery.welltie`: Bayesian wavelet extraction, a port of the core of
  the Java WaveletExtractor. Additions over Java: per-stack wavelets with one
  registration shift per well, and continuation across spans. CLI:
  `pydelivery extract-wavelet`. Tests: `tests/test_welltie.py`.
* New `pydelivery.massager`: a port of the DeliveryMassager core (trend
  smoothing, well conditioning by simple kriging, truncation, FFT p-field
  realisations). Tests: `tests/test_massager.py`.
* New real-data notebooks on the user's Norton data: `wavelet_extraction`,
  `norton_inversion` and `delivery_massager`. They are built by
  `make_*_notebook.py`; edit the generator, then re-run it and re-execute.
  `norton_data.py` holds the data loaders (env vars `NORTON_DIR`,
  `NORTON_WELLS`), and `norton_project.py` the layer model, rock-physics fits
  and project builder.
* Norton facts:
  * only NORTON_2 and NORTON_3 are inside the cube;
  * the checkshots, markers and horizons agree to about 4 ms;
  * NORTON_3 has 53 m of oil sand in Jubilee-Upper_Atlas, NORTON_2 25 m of
    wet sand with no Vs log;
  * NORTON_2 has no Vs over the Jubilee sand and no density over 2085-2153 m;
    `norton_data.load_well` fills them from facies regressions. Without that,
    the reservoir sand silently dropped out of the NORTON_2 tie.
  * Inversion wavelets come from a 1.80-2.20 s target window. The wider
    1.5-2.25 s window underpredicted the reservoir event by 1.1-2.2 times.
  * Results: NORTON_3 oil found (P(oil) 1.0). NORTON_2 wet sand read as oil
    (P(oil) 0.77, or 0.73 with a wider sand prior). The far stack at NORTON_2
    is brighter than the brine-sand model makes it; a Vs log there would
    settle it.
  * Massager Norton volume (oil-filled pore volume): P10/P50/P90 of 17.1 /
    19.6 / 22.0 million m3 conditioned to the wells; naive resampling gives
    17.2 / 18.1 / 19.0.
* Method notes and the Java comparison: `docs/WAVELET_EXTRACTION.md`.

State as of 2026-12-13. Everything below is committed, and all 49 tests pass.
`master` and the working branch `claude/practical-hamilton-a9bn2h` are kept at
the same commit.

**Update (2026-12-13, documentation pass).**
* The top-level page is now `README.md`. It is an illustrated write-up of the
  workflow, with figures taken from the notebooks and stored in `Docs/images/`.
* The original CSIRO README is restored, byte-identical, as
  `README_ORIGINAL.txt`.
* This file moved to `python/docs/`.
* A top-level `.gitignore` was added.
* `pyproject.toml` now uses an SPDX licence string, which clears a setuptools
  deprecation warning.

If you re-run a notebook and its figures change, refresh the PNGs in
`Docs/images/`. Each PNG is the image output of one notebook cell, counted
from zero:

| Image | Notebook, cell |
|---|---|
| `wedge_truth.png` | `synthetic_wedge`, cell 10 |
| `wedge_qc.png` | `synthetic_wedge`, cell 18 |
| `wedge_thickness_pinchout.png` | `synthetic_wedge`, cell 21 |
| `wedge_fluid_probabilities.png` | `synthetic_wedge`, cell 23 |
| `contacts_truth.png` | `fluid_contacts`, cell 10 |
| `contacts_recovered.png` | `fluid_contacts`, cell 21 |
| `brine_near_vs_partial.png` | `brine_sand_avo`, cell 10 |
| `partial_stacks_crossplot.png` | `partial_stacks`, cell 15 |
| `lateral_prior_sections.png` | `lateral_continuity`, cell 7 |
| `welltie_single_reflection.png` | `wavelet_extraction`, cell 6 |
| `welltie_norton_ties.png` | `wavelet_extraction`, cell 24 (second image) |
| `welltie_norton_wavelets.png` | `wavelet_extraction`, cell 28 |
| `norton_sections.png` | `norton_inversion`, cell 3 (second image) |
| `norton_rock_physics.png` | `norton_inversion`, cell 7 |
| `norton_qc.png` | `norton_inversion`, cell 13 (first image) |
| `norton_line_answers.png` | `norton_inversion`, cell 15 |
| `massager_steps.png` | `delivery_massager`, cell 7 |
| `massager_volumes.png` | `delivery_massager`, cell 11 |
| `massager_norton_maps.png` | `delivery_massager`, cell 16 |

The new figures (from `welltie_single_reflection.png` down) are scaled to
1600 px wide and saved with a 256-colour palette (Pillow,
`quantize(256, MEDIANCUT, dither=NONE)`), which keeps each under about 450 kB.

The work has also been run on Windows, with Python 3.14 in a virtual
environment, and all tests passed. Commits made from that machine use the same
`Claude <noreply@anthropic.com>` identity as earlier commits.

## 1. What the project is

This repository is a fork of CSIRO's `Delivery_Seismic_Welltie_CSEM` (James
Gunning's Java code). The `python/` folder is an AI-assisted rewrite in Python
of the **seismic inverter** only. That is Delivery's Bayesian, trace-by-trace
inversion of stacked seismic into a layered model, with posterior samples of
layer times, net-to-gross (NG), rock properties and fluids. The top-level
`README.md` describes the fork and the workflow.

The method reference is `Docs/DeliveryPaper.pdf`. Its appendix numbers are
cited throughout the code. Convert it with
`pdftotext -layout Docs/DeliveryPaper.pdf out.txt` when you need the text.

## 2. What the user wants (priorities and preferences)

- **Geology comes first.** The discrete structure is what makes Delivery worth
  keeping, so never replace it with a smooth generic inversion. That structure is:
  - fluid states with density ordering;
  - pinch-outs through time truncation;
  - truncated NG and saturations;
  - fluid contacts.

  Speed and GPU use are secondary. GPU has not been done; the README explains why.
- **Wholly Python at run time.** No Java and no Seismic Unix. Data are read and
  written as HDF5, NPZ or SEG-Y. SU files are import-only (`pydelivery import-java`).
- **All the XML controls except PS (converted-wave) data.**
- **The QC the user expects** on synthetic tests is five panels: true impedance,
  input seismic, estimated impedance, synthetic from the estimate, and the
  residual. `qc.plot_qc` draws them. Use 200 traces, not 20, for smooth sections.
- **Parameters are shown as grouped tables**, not raw XML (`describe.show`).
  The user is learning how to parametrise the inversion, so explain things simply.
- **Notebooks are step-by-step**, committed *with outputs*, and written up honestly.
  - Report numbers that disagree with the hoped-for story.
  - Retract claims a full run does not support.
  - Say when an answer is mostly prior.
- **Interests in partial stacks:** they are used to inverting 3–4+ partial stacks
  (e.g. 5–15°, 15–25°, 25–35°). They also asked whether AI–SI cross-plots are
  meaningful: with a near stack alone, SI is mostly prior.
- **Usability.** The user is thinking about turning this workflow into an app.
  The RokDoc Delivery wrapper manual was shared earlier as a source of
  usability ideas.

## 3. Git conventions used so far

- Develop on `claude/practical-hamilton-a9bn2h`. The user asked for every finished
  piece to go to `master` as well. Do that as a fast-forward only, after checking:
  ```bash
  git fetch origin master
  git merge-base --is-ancestor origin/master HEAD && git push origin HEAD:refs/heads/master
  ```
  Do not create pull requests unless asked.
- Commit messages end with the attribution trailers the session requires. No model
  names go in commits or files.
- A stop hook demands that untracked or uncommitted changes be committed. While a
  long notebook run is in progress, commit a WIP version to the **branch only**, then
  commit the executed notebook and fast-forward master.

## 4. Layout (`python/`)

| Path | Contents |
|---|---|
| `src/pydelivery/io.py` | `TraceSet`/`Trace`. `read_traces`/`write_traces` for h5, npz, sgy and su. SEG-Y reading and writing, with IBM floats. Prior tables, where NaN means "use the XML value" and `varies_areally` is honoured. `write_results`/`read_results`. `import_java_project`. |
| `src/pydelivery/config.py` | XML into dataclasses (`Fluid`, `RockTrend`, `Layer`, `Stack`, `Contact`, `FluidUnit`, `StackingInfo`, `ModelConfig`). `apply_prior_trace(cfg, table, i)`. `Stack` takes angle ranges (`min_angle`/`max_angle` in degrees); `angle_terms()` returns the averages of θ², sin²θ and tan²θ. `ModelConfig.reflectivity` is `"delivery"` or `"aki-richards"`. `ModelConfig.lateral` holds the lateral-prior rows. |
| `src/pydelivery/rockphysics.py` | Gassmann substitution, Backus mixing, hard-rock mix, and `reflection_coefficient(..., A, sin_sq, tan_sq=None)`. |
| `src/pydelivery/seismic.py` | `Wavelet`. `StackModel` holds the per-stack G matrix (Lagrange 4-point spread), observed data, the error-sampling interval (0.253/f_peak per wavelet) and `angle_terms`. `build_seismic_model` puts the model grid on the seismic samples. `exclusion_windows` implements Appendix 10, eq. 101. |
| `src/pydelivery/model.py` | `StateModel`: one fluid state → one parameter vector. Holds keys, the Gaussian prior (trend residual factors), truncation and time ordering, physical properties (both normal and contacts mode), reflections, likelihood, synthetics and `time_traces`. |
| `src/pydelivery/fluids.py` | `enumerate_fluid_states`, with density ordering none, partial or full. |
| `src/pydelivery/modes.py` | Levenberg–Marquardt mode finding from many starts, plus a **global time scan** that avoids loop-skips. Laplace mode weights. |
| `src/pydelivery/sampler.py` | Batched reversible-jump, mode-jumping MCMC with 64 chains. |
| `src/pydelivery/inversion.py` | `invert_trace`. `TraceResult` provides `fluid_probabilities(present_only=True)`, `pinchout_probability`, `quantile`, `mean`, `std` and `time_traces`. `Inversion.from_files(...).run(n_samples, traces, seed, n_jobs)` runs traces in parallel, forking a process pool with one SeedSequence per trace. |
| `src/pydelivery/lateral.py` | Experimental lateral prior (`LateralCoupling`, `invert_lateral`); see §6. |
| `src/pydelivery/qc.py` | `posterior_sections`, `plot_qc`, `plot_stack_qc` (per stack: input, synthetic, residual), `kmeans`, `model_facies`, `facies_present`, `classify_facies`. |
| `src/pydelivery/describe.py` | `describe`/`show`: grouped parameter tables (seismic, framework, mixture, trends, fluids, layer fluids, fluid states, contacts, coupling, per-trace values, implied properties with reflection per stack). |
| `src/pydelivery/cli.py` | `pydelivery invert | summary | import-java | convert`. The `-IVS` flag switches off vertical-stacking coupling. |
| `tests/` | 49 tests in about 50 s. `helpers.py` builds small XML models. `test_stacks.py` covers partial stacks and Aki–Richards. |
| `validation/compare_with_java.py` | Compares posterior statistics side by side with a Java realisations file. |
| `examples/` | The notebooks and `wedge_example.py` (the shared wedge builder); see §5. |

Install and test:
```bash
cd python
pip install -e .[test,notebook]
pytest
```
Notebooks are executed with
`jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=3600 X.ipynb`,
run in the background. They write data folders (`*_data/`) that are gitignored.

## 5. Notebooks (all committed with outputs)

| Notebook | What it shows | Runtime (4 cores) |
|---|---|---|
| `synthetic_wedge.ipynb` | The 200-trace gas-sand wedge, step by step, with parameter tables, five-panel QC, thickness, pinch-out and fluid probabilities. | ~5 min |
| `fluid_contacts.ipynb` | Java's `Simple3LayerContactsTestProblem` with known truth. Contacts known, then contacts started wrong and recovered. | ~3 min |
| `lateral_continuity.ipynb` | Experimental. Trace-by-trace against lateral prior L = 10 and L = 50. K-means QC with 2 clusters (shale, gas sand) and cluster-membership sections. | ~13 min |
| `partial_stacks.ipynb` | The gas wedge as three partial stacks (5–15°, 15–25°, 25–35°; Ricker 30/27/24 Hz; noise 0.01; Aki–Richards), inverted against the 5–15° stack alone. | ~12 min |
| `brine_sand_avo.ipynb` | The same wedge filled with brine, whose AI is about that of shale. Near-only against three stacks. | ~15 min |

`wedge_example.build_wedge(work, n_traces=200, seed=42, noise=0.01, angles=None, frequencies=None, fluid="gas")`
reproduces exactly the data in `synthetic_wedge.ipynb` when `angles=None`.
`partial_stack_xml(angles)` writes the XML for any set of angle stacks.

Key results, as written in the notebooks:

- **Gas wedge, partial stacks vs near only:** sd of the S-impedance contrast ×0.59;
  sd of sand vp/vs 0.14 → 0.08. Absolute SI error is *not* improved, because seismic
  constrains contrasts. Gas was already certain from the near stack, and K-means
  results are the same in both runs.
- **Brine wedge:**
  - thickness RMS error 6.4 → 2.0 ms, and 10–90% width 21 → 6 ms;
  - P(sand present) at the thin end 0.51 → 0.76;
  - false sand beyond the pinch-out 0.28 → 0.14 (the remainder is prior);
  - K-means finds 83% → 90% of the brine sand.
- **Lateral prior:** jitter in shale impedance falls about 5–6×. Fit, geometry,
  fluid and pinch-out answers are essentially unchanged. K-means shows the jitter
  does not change the gas/shale interpretation.

## 6. Design decisions and why (including rejected alternatives)

- **Fluid probabilities** are counted only where the layer is present:
  `[absent, brine, oil, lsg, gas]`. This came from the user's catch that a pinched-out
  sand showed P(gas) = 50% from the prior. With `present_only=False` you get the
  old four columns.
- **Global time scan** in `modes.starting_points`. Without it, about 3% of wedge traces
  locked onto loop-skips.
- **Model grid aligned to the seismic samples.** A grid offset caused a coherent
  residual.
- **Lateral prior (`lateral.py`):**
  - Each property's departure from its trend mean follows a stationary AR(1)
    chain along the line, with ρ = exp(−1/L). Every trace's own prior stays
    exactly Delivery's.
  - The method has three parts:
    1. Gaussian summaries of each trace's likelihood (posterior ÷ prior).
    2. A Kalman / Gaussian belief-propagation smoother gives each trace the
       information from all the other traces, as an extra Gaussian prior.
    3. One re-inversion per trace.
  - The method was verified exact against a dense solve.
  - Rock properties only. Times, fluids and pinch-outs stay trace by trace,
    because coupling the discrete states would be combinatorial.
  - **Rejected:** mean-field coupling (overconfident, ±17k) and an independent-prior
    BP (over-averaged, ±50k).
- **K-means facies QC:**
  - K-means runs on posterior-mean Zp and Zs. Each cluster is named after the
    nearest facies in the implied-properties table. A one-to-one name matching
    gave misleading scores, so it was dropped.
  - Facies count rule: shale always counts. A sand facies counts if
    P > 0.5 at ≥ 5% of traces. In the lateral notebook the facies set is
    decided once, from the trace-by-trace run.
  - The user said to discount brine at only a handful of traces, which gives
    2 clusters in the gas wedge.
- **Partial stacks:**
  - Reflectivity: R = A·½(Δρ+Δvp) + ½·tan²θ·Δvp − 2β²·sin²θ·(Δρ+2Δvs).
    - `delivery` uses θ² for both sin² and tan², as in the original.
    - `aki-richards` uses averages over the stack's angle range.
  - For offset-defined stacks, the angle from Dix is treated as sin²θ.
  - Stacks are sorted near to far.
  - Per-stack noise in prior tables uses `noise_rms_<stack name>`. With two or
    fewer stacks, the Java `near`/`far` names also work.

## 7. Clarification owed to the user (Appendix 10)

An earlier message suggested that Appendix 10 of the paper is a Gaussian Markov
random field. It is not described that way. Appendix 10 is **vertical model
stacking**:
- several locations' layer models are stacked in one trace to couple them
  *laterally* ("a clandestine way to study … transverse correlations");
- layer mappings link the stacked models;
- a Gaussian prior penalty on property differences, eq. 98, is absorbed into
  the prior by eq. 99;
- a thickness-difference likelihood, eq. 100;
- seismic exclusion windows, eq. 101.

Pairwise Gaussian difference penalties are *mathematically* a GMRF on the
layer-mapping graph. The paper does not use that term. Vertical continuity in
Delivery comes from the blocky layer model and shared trend curves, not from a
smoothing prior. This was explained to the user in the last exchange.

## 8. Known limitations

- PS stacks are not supported, by request. Depth self-consistency is not
  implemented (it is also off in the Java build).
- The wavelet extractor is now ported (`pydelivery.welltie`, 2026-12-19); its own
  limitations are listed in `docs/WAVELET_EXTRACTION.md`.
- No GPU path. The NumPy code is batched, so JAX or CuPy are possible later.
- `lateral.py` is experimental. It is 1-D (along a line) and couples rock
  properties only.
- Absolute impedance levels remain prior-driven. The notebooks say so; well ties
  or a lateral prior are what help.
- There is no automated notebook execution in CI. There is no CI at all.

## 9. Possible next steps (none requested yet)

1. Port the **wavelet extractor**, which was in the original scope.
2. Brine against low-saturation gas, or a class II AVO case, to test fluid
   discrimination from partial stacks.
3. Combine partial stacks with the lateral prior, and extend the lateral prior to
   2-D maps (a GMRF on a grid).
4. Usability and an app: a thin UI over `describe.show`, `Inversion.run` and the QC
   plots. See the RokDoc wrapper manual ideas the user shared.
5. Per-stack wavelet scaling and AVO terms A and B for each stack, which real
   partial-stack data usually need.
