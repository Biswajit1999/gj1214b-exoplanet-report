# Nightside brightness lower-bound fraction

**Evidence review — 2027-01-01**

## Retained input

- Repository artifact: `figures/summary_statistics.csv`
- Git blob SHA: `575b9352ddd7c4af1cf22ae8f66982b467af22a2`

This review uses the retained artifact at the revision identified above. Numerical comparisons are secondary calculations from the archived values, where applicable; no raw-observation reprocessing or fresh pipeline/test execution is claimed.

## Finding

4/14 bins have unconstrained nightside lower temperature bounds (28.571%).

## Interpretation boundary

Per-bin weighted brightness temperature is not the published full-spectrum effective temperature.

## Next validation experiment

Propagate asymmetric flux posterior draws through Planck inversion, retaining nonpositive draws as censored constraints.

Record the input revision, analysis configuration, exclusions, and uncertainty definition alongside future results; retain the archived baseline for comparison.
