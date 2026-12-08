# Spectral methods

## Prepare observed pixels

Supply aligned wavelength, flux density, variance and mask arrays. `prepare_pixels` retains rows with finite positive wavelength, finite flux, finite positive variance and no caller-selected rejection bits. It returns those rows in their original order, with the original-length Boolean selector and quality counts. See [input preparation](input-quality.md) for accepted types and units.

The backend input uses observed-frame vacuum wavelengths in Angstrom and F_lambda scaled to `1e-17 erg s^-1 cm^-2 Angstrom^-1`. The conversion uses `1 nJy = 1e-32 erg s^-1 cm^-2 Hz^-1` and

```text
wavelength_A = wavelength_nm * 10
F_lambda = flux_njy * 1e-32 * 2.99792458e18 / wavelength_A**2
```

Apply the same linear conversion to `sqrt(variance_njy2)` to obtain one-sigma errors. Integrating a flux density over wavelength requires this F_nu-to-F_lambda conversion first.

## Configure a fit

Install PyQSOFit and supply the parameter and template files required by that installation. Load your prepared arrays and call the adapter with explicit settings:

```python
import numpy as np
from pfs_methods.fitting import fit_and_measure

with np.load("artifacts/prepared_pixels/prepared_pixels.npz", allow_pickle=False) as source:
    pixels = {name: source[name] for name in
              ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")}

configuration = {
    "parameter_file": "local_fit/qsopar.fits",
    "fit_range_A": [1970, 3400],
    "science_window_A": [2700, 2900],
    "reference_A": 2798.75,
    "science_prefixes": ["MgII_br1", "MgII_br2"],
    "fit_arguments": {"Fe_uv_op": True, "poly": False, "BC": False},
    "resources": {"max_evaluated_points": 254007},
}
result = fit_and_measure(pixels, z_initial=1.0, configuration=configuration)
print(result["component_membership"])
print(result["observables"], result["grid_convergence"])
```

Replace the local parameter path, redshift, windows, component prefixes and Fit arguments for your spectrum and backend version. The parameter file above is a user-supplied file. The initial redshift defines the initial-rest coordinate, `wavelength_obs_A / (1 + z_initial)`. Both windows use that coordinate; the science window must lie within the fitting range. The backend receives observed-frame arrays.

Supply at least three retained pixels in strictly increasing wavelength order, including at least three within the fitting range. Reorder all aligned arrays together before calling the adapter. It checks array structure, finite values, positive wavelengths/errors and configuration fields before constructing the backend.

The adapter calls `QSOFit(...)` and `Fit(...)`. It sets `wave_range` from `fit_range_A`, `param_file_name` from the local parameter file and `epsilon_jitter=0`; these keys are reserved in `fit_arguments`. Other Fit arguments pass through to your backend. Resource limits apply to profile measurement after the fit; configure the backend's own iteration or sampling limits through its supported arguments.

## Select the broad profile

A model can contain continuum, Fe emission, broad components and narrow components. `broad_profile` sums the explicitly selected broad-component prefixes using

```text
sum(scale * exp(-0.5 * ((ln(wavelength_A) - center_log) / sigma_log)**2))
```

A component's centre is in natural-log Angstrom and its sigma is in log-wavelength units. The sum retains the original density expression, without a `1 / wavelength` factor. The broad Mg II measurement uses this sum after continuum/Fe treatment. Narrow Mg II is kept outside the selected broad profile.

The component list returned with the measurements lets you check which fitted terms entered the sum. Incomplete, complex or invalid selected parameters raise an error. Inspect residuals, parameter boundaries and alternative component choices when assessing a fitted spectrum.

## Peak, widths and numerical checks

`profile_observables` clips negative profile samples to zero, locates the global maximum, and measures moments and cumulative-profile quantiles over the supplied finite wavelength window. The input profile must already contain the intended emission components.

`adaptive_measure` begins with 2,001 points. It refines the grid until changes in peak velocity, centroid velocity, FWHM and line dispersion are strictly below 1 km/s for two consecutive comparisons, or a resource limit stops further refinement. The result records the actual grids and stopping reason. [Resource controls](resources.md) give the defaults and budget settings.

A split half-maximum region or a crossing outside the window leaves FWHM undefined even when the peak is available. Python results use `NaN` for an undefined width; the example's strict JSON uses `null` and lists the affected paths in `undefined_fields`. The ambiguity flags remain available. A budget stop saves the last complete grid with `converged: false`.

Grid stability measures numerical resolution. Estimate observational uncertainty and model sensitivity separately. `fwhm_observed_kms` retains the source field name and includes instrumental broadening. Profile area has the input backend's density unit integrated over Angstrom; the constructed example uses arbitrary units.

## Relative line coordinates

The retained formulas use vacuum reference wavelengths 2798.75 Angstrom for blended Mg II and 5008.240 Angstrom for [O III]:

```text
1 + z_MgII = lambda_MgII_peak_observed / 2798.75
1 + z_core = lambda_OIII_core_observed / 5008.240
1 + z_proxy = (1 + z_core) / (1 - 37 / c_kms)
delta_v = c_kms * ((1 + z_MgII) / (1 + z_proxy) - 1)
```

Negative delta_v means a Mg II blueshift relative to the proxy. The -37 km/s correction is the prior-literature population mean adopted in the research. An individual narrow-line core can differ from that mean. The code also returns a relativistic Doppler alternative for comparing conventions.

Check the broad-line measurement and chosen narrow-line reference before interpreting their velocity difference. Conditional measurement scatter, tracer population scatter and model sensitivity require separate estimates.

## Sky-pixel sensitivity

`sky_mask` ranks supplied sky F_nu values within the caller's valid-pixel context and excludes values at or above the 95th percentile. It leaves neighbouring pixels unchanged. Equal values at the threshold can exclude more than five percent; an all-equal array is covered by a test.

Keep the resulting exclusion mask aligned with the original pixel rows when setting up a sensitivity comparison. The example plots selection on constructed pixels; fitting a masked spectrum requires the corresponding fitting configuration.

## Catalogue geometry

The spherical-separation helper uses the haversine expression, clips the floating-point argument to [0, 1] and returns pairwise separations in arcseconds. `np.where(separation <= radius_arcsec)` retains every positional candidate within the chosen radius.

Check identifier uniqueness, multiplicity and coordinate definitions when interpreting those candidates. Physical association and false-match probability require additional analysis.
