# Wavelength dependence of GJ 1214 b’s MIRI phase offset

## Research question

Do the reported phase offsets admit a single offset across wavelength, and
how large would additional bin-specific uncertainty have to be to change that
assessment?

## Data and analysis

Use all 14 binned `phi_med` values and their asymmetric marginal errors from
`result.txt`, released by [Kempton et al. (2023)](https://doi.org/10.1038/s41586-023-06159-5)
via [Zenodo 7703086](https://doi.org/10.5281/zenodo.7703086). The repository
pins the source file hash. The underlying JWST MIRI/LRS observation is
program 1803. Offsets are on one angular branch, with negative values
indicating a peak before secondary eclipse under the publication convention.
The retained table medians run from −71.4° to −16.3°. This audit does not
repeat the time-domain phase-curve fit.

The primary likelihood uses Gaussian errors with each standard deviation
equal to the average of its published lower and upper errors. The plot
retains the asymmetric error bars. Generalised least squares fits a constant
or a straight line in wavelength. Compare the minimised quadratic residual
to chi-square with 13 or 12 degrees of freedom, respectively, conditional
on each adopted covariance. In addition to leave-one-bin-out checks, evaluate
124 combinations of adjacent correlation −0.25, 0, 0.35 or 0.7 and independent
error floors 0–30° at 1° spacing. The covariance is
`C[i,j] = sigma[i] sigma[j] rho**|i-j| + floor**2 delta[i,j]`. The 0.05 crossing
can be solved continuously. It is a sensitivity threshold under one
covariance family and has no independent noise calibration.

For all 91 unordered pairs under the diagonal covariance, simulate 50,000
Gaussian noise vectors with a common mean and fixed seed 20261227. Take the
largest absolute standardized pair difference in each draw, accounting for
shared bins across comparisons. Use its 95th percentile (3.2705) for
simultaneous intervals. This targets phase contrast only, with covariance and
uncertainties held fixed.

## Findings

- A constant has χ² = **109.61 / 13 dof** under the diagonal model, and a linear
  wavelength trend still gives **84.27 / 12 dof**. The least discrepant
  one-bin deletion gives constant-model p = **7.3 × 10⁻¹²** under that model.
- The most standardized pair among the 91 contrasts is **7.746 minus
  10.240 µm**, with a difference of **31.46°**, a conditional standard error
  of 4.59° and a simulated simultaneous 95% interval of **16.43°–46.48°**.
  Zero of the 50,000 null draws exceeds its statistic. The plus-one lower
  resolution of the Monte Carlo p-value is 1/50,001; the calculation does
  not resolve the tail below that point.
- Under independent errors an additional per-bin phase uncertainty of
  **10.14°** brings the constant model to p = 0.05. The crossing falls within
  **10.02°–10.39°** for the four correlation choices.

![GJ 1214 b phase offsets and conditional covariance sensitivity](phase_offset.png)

The paper flags peak-offset sensitivity to time-dependent systematics.
The published marginal intervals supply neither cross-wavelength
covariance nor uncertainty from alternative ramp fits. Asymmetry is
approximated in the likelihood and the archive contains one visit.
Wavelength variation in these fit summaries is therefore distinct from a
physical inference about circulation, pressure level, or aerosol abundance.
The benchmark Nature paper and the [Gao et al. (2025) phase-curve modelling study](https://doi.org/10.3847/1538-4357/adc99a)
use atmospheric simulations to connect different observables; none are fit
here.

## Reproduce

```bash
python -m pip install -r requirements.txt
python scripts/phase_offset_audit.py
python -m pytest -q tests/test_phase_offset_audit.py
```

[Summary](summary.json) · [Covariance grid](covariance_sensitivity.csv) · [Leave-one-bin-out fits](leave_one_bin_out.csv) · [All 91 pairs](pair_contrasts.csv) · [PDF](phase_offset.pdf) · [SVG](phase_offset.svg) · [300 DPI PNG](phase_offset.png)

Analysis code and documentation were developed with computational assistance.
