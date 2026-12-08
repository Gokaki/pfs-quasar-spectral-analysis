# Research methods and the portable subset

## From spectra to a line measurement

The research began with reduced one-dimensional PFS spectra. Relevant arrays
were wavelength, flux density, variance and mask information. Pixel masks and
positive variance determine which pixels can enter a weighted objective.
The portable input function takes these arrays directly and preserves the
original-length selector.

The broad-line backend used observed-frame vacuum wavelengths in Angstrom and
F_lambda values scaled to 1e-17 erg s^-1 cm^-2 Angstrom^-1. The source conversion
uses 1 nJy = 1e-32 erg s^-1 cm^-2 Hz^-1 and

`F_lambda = F_nu * c_A_per_second / wavelength_A**2`.

The same linear conversion applies to one-sigma errors, after taking the square
root of variance. A spectrum supplied as F_nu must not be integrated over
wavelength and called an energy flux without this conversion.

## Fitting and component membership

A line model can contain continuum, Fe emission, broad components and narrow components. The supplied configuration identifies the components and fitting window explicitly. The fit context and the profile-measurement window have different purposes.

`fitting.broad_profile` retains the research expression

`sum(scale * exp(-0.5 * ((ln(wavelength) - center_log) / sigma_log)**2))`

over explicitly selected broad components. Narrow Mg II, Fe and continuum are
outside that primary profile. The portable adaptation rejects incomplete or
invalid selected components rather than accepting a partial reconstruction.

`fit_and_measure` follows the original public `QSOFit(...)` / `Fit(...)` call
structure, using an external parameter file and explicit context. Its output
includes component membership, the evaluated broad-only array and grid
convergence. This adapter does not reproduce the complete research runner's
sample-permission, environment, recipe and quality-gate machinery.

## Peak, widths and numerical checks

The retained `profile_observables` and `adaptive_measure` functions measure the
total supplied emission profile in a finite wavelength window. They clip
negative profile values to zero, find the global maximum, and measure moments
and cumulative-profile quantiles. The input must already represent the selected
emission components.

The original grid begins at 2,001 points and refines intervals until the changes
in peak, centroid, FWHM and line dispersion remain below 1 km/s for consecutive
steps, subject to the recorded refinement limit. This is numerical grid
convergence, not a measurement-error estimate. Separate competing peaks or a
half-maximum crossing outside the window can invalidate a width even when a
peak position is available. The source's `fwhm_observed_kms` field is not
corrected for instrumental broadening.

The general profile area retains the input backend's density units integrated
over Angstrom. Its physical interpretation depends on the supplied density
convention. The example deliberately uses arbitrary units.

## Relative line coordinates

The retained historical formulas use vacuum reference wavelengths
2798.75 Angstrom for blended Mg II and 5008.240 Angstrom for [O III].

```text
1 + z_MgII = lambda_MgII_peak_observed / 2798.75
1 + z_core = lambda_OIII_core_observed / 5008.240
1 + z_proxy = (1 + z_core) / (1 - 37 / c_kms)
delta_v = c_kms * ((1 + z_MgII) / (1 + z_proxy) - 1)
```

Negative delta_v means a Mg II blueshift relative to the proxy. The -37 km/s
population mean correction came from the research's prior-literature convention;
it is not a calibrated systemic truth for each object. The source also computes
a relativistic Doppler alternative as a convention sensitivity. These formulas
are retained for correspondence with that development code, and should not be
silently replaced by a log-redshift coordinate in a historical comparison.

Monte Carlo draws in the research quantified conditional measurement scatter;
tracer population scatter and model sensitivity were tracked separately.
The coordinate helpers do not qualify either reference or science measurement.

## Sky-pixel sensitivity

The selector ranks supplied sky F_nu values among valid pixels in the chosen context and excludes pixels at or above the 95th percentile. It does not expand the mask to neighboring pixels. The caller chooses the context and any subsequent fitting procedure.

The portable `sky_mask` retains that threshold rule exactly. Its input must be
the intended valid-pixel window. Equal values at the threshold can exclude more
than five percent; the all-equal case is covered by a test. The included example
shows selection only. The example contains no observational result or interpretation.

## Earlier catalog matching

The geometry helper compares supplied sky-coordinate arrays.
The retained spherical-separation function uses the haversine expression and
clips its floating-point argument to [0, 1]. It returns a pairwise matrix in
arcseconds. For example, `np.where(separation <= radius_arcsec)` retains all
positional candidates before checking multiplicity.

A positional match must be interpreted together with identifier uniqueness, multiplicity and the coordinate definition of each supplied catalogue. The geometry function calculates angular separation; physical association and false-match probability require separate analysis.
