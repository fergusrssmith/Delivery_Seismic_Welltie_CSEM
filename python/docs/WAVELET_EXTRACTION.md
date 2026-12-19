# Wavelet extraction and the massager: notes on the Python ports

This page is the technical reference for `pydelivery.welltie` (the Bayesian
wavelet extractor) and `pydelivery.massager` (DeliveryMassager). The example
notebooks show them in use:

| Notebook | What it shows |
|---|---|
| `examples/wavelet_extraction.ipynb` | The Java test problems `SimpleSingleReflection` (known truth) and Bonnie (comparison with the Java outputs), then a three-stack tie at NORTON_2 and NORTON_3 that writes the wavelets for the inversion |
| `examples/norton_inversion.ipynb` | A real-data Delivery inversion along a line through both Norton wells, with a sensitivity run on the sand prior |
| `examples/delivery_massager.ipynb` | Each massager step on a synthetic sand lobe, then Norton maps and volumes from a coarse-grid inversion |

## `pydelivery.welltie`

Method: `Docs/WaveletExtraction.pdf` (Gunning & Glinsky 2006). Paper section
and equation numbers are cited in the code.

### Model

For one wavelet span, the unknowns are:

* the wavelet coefficients at knots spaced `dt_coarse` apart. Both end knots
  are zero, and a cubic spline with zero end slopes joins the knots
  (`clamped_spline_matrix`). The prior is N(0, (3 x RMS / 0.1)^2);
* free time-depth knots (checkshot or marker times with sd > 0);
* registration shifts: one per well and stack, one per well
  (`sync_stacks`), or one overall (`shared_shift`);
* optionally the AVO factor B per stack (`B_sd > 0`);
* log noise per stack, with a weak N(log RMS, 3^2) prior.

The forward model works in four steps:

1. Blocked logs are reflected at the block edges, with the small-angle
   Zoeppritz form. An angle-defined stack uses its mean θ²; an
   offset-defined stack uses Dix, θ² = vp² <X²> / (V⁴ T²).
2. Interface times come from linear interpolation of the knots in TVD.
3. The reflections are spread onto the seismic grid with 4-point Lagrange
   weights and convolved with the wavelet.
4. The synthetic is compared with the trace at the well, sampled at
   t + shift.

Misfits are weighted by sqrt(dt / dt_coarse), as in the Java code, so the
effective number of data is the number of independent samples.

### Posterior and evidence

The optimiser alternates two steps: Levenberg-Marquardt on the non-noise
parameters at fixed noise, then an exact Newton update of each log noise.
The posterior covariance at the MAP is the inverse of the Gauss-Newton
Hessian with the exact noise blocks of Appendix 1 (eqs. 12-15). The evidence
of a span is -F(MAP) + 1/2 log det(2π C), with every prior and likelihood term
normalised. So evidences are comparable across spans, and across models that
use the same data (for example, fixed against free checkshot knots). Models
that add data, such as the interval-velocity term, cannot be compared with
models that do not.

Two things make the optimisation robust on real data:

* **Starting scan.** The registration shifts are scanned over ±2 prior sd.
  At each trial value the wavelet is solved linearly, and the trial is scored
  on the profile objective, which includes the shift prior and the
  peak-arrival term.
* **Continuation across spans.** The spans run from longest to shortest, and
  each is also started from the previous span's timing parameters; the better
  optimum is kept.

The **peak-arrival constraint** uses a smooth estimate of the main peak's
offset, -w'(t̂) / w''(t̂). That is a ratio of two linear functions of the
coefficients, used when t̂ is near the main peak (|w(t̂)| ≥ 0.7 max |w|).
Otherwise it falls back to the position of the largest sample, as the Java
code does.

### Comparison with the Java outputs (Bonnie)

To compare like with like, the knot spacing is fixed at Java's 5.83 ms, the
Hut log is cut at its first gap, and the House trace is rebuilt from Java's
plotting file:

* noise per span 63.5-69.1 against Java's 66.5-81.2 (better fits, most of all
  for the short spans);
* House registration shift -5.9 to -6.9 ms against -6.0 to -6.4 ms;
* Hut registration shift +1.3 to -1.6 ms against -4.9 to -5.3 ms. Hut's
  misfit is nearly flat in the shift, with several local minima. Pinning Hut
  at Java's value lowers the best log evidence by about 6, so this optimum is
  the better one;
* most likely span: 3 knots against Java's 5.

### Known limitations

* Wells are vertical at the trace used: lateral positioning errors and
  deviated well paths are not modelled (the loader refuses non-zero
  positioning sds).
* Not ported: phase constraints, the far-stack stretch and scale coupling,
  full Zoeppritz, Shuey, PS data, broadband and time-lapse options, and the
  Monte Carlo significance test of paper section 5.
* The knot spacing follows the Java rule, min(0.253 / f_peak, 1 / (2 f_95%)).
  It can be too coarse for a very sharp wavelet; override it with
  `ExtractionSettings.dt_coarse`.
* The Java code keeps only the first unbroken run of logs; the Python code
  skips gaps (`first_log_run_only=True` copies Java).

### Command line

```bash
pydelivery extract-wavelet WaveletExtraction.xml --fake-Vs --constrain-peak-arrival 0 1 -o wavelet.h5
```

## `pydelivery.massager`

Method: `Docs/DeliveryMassager.pdf` (Gunning, Glinsky & White 2007).

`massage(x, y, samples, names, gx, gy, trend_variogram, interp_variogram,
wells, truncation)` does five things:

1. computes the trace medians and covariances of the posterior samples;
2. kernel-smooths them onto a regular output grid. The weights are the
   trend-smoothing covariance, and the squared weights are used for the
   covariance;
3. adjusts the trend by simple kriging of the well residuals, with the
   interpolation covariance at unit sill, and keeps the kriging sd;
4. applies the truncation rules;
5. returns a `MassagedModel`, whose `realisations(n)` draws generalised
   p-field realisations (eq. 15).

The unconditional fields come from FFT circulant embedding, which is exact on
a regular grid, with geometric anisotropy (`Variogram(range_major,
range_minor, azimuth)`).

Not ported: ECLIPSE cornerpoint grids, fault segments and fault-sensitive
smoothing, sequential simulation on irregular grids, and the truncated
Gaussian downscaling of shales ("decoration").
