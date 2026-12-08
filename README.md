# PFS quasar spectral analysis

Portable methods for analysing locally supplied quasar spectra: preparing pixel arrays, measuring emission-line profiles, comparing relative line velocities and inspecting sky-pixel selection. The package grew from summer research experience and uses constructed inputs for its published examples.

I worked on the scientific question, literature reading, spectrum-field interpretation and analysis checks with supervisor guidance. This edition organises selected project methods and a configurable fitting interface. [Contributions and source correspondence](docs/provenance.md) describe that work and the separately supplied upstream software.

## How the files work together

Follow [the implementation and data flow](docs/architecture.md) from local input through processing to the output you inspect.

## A practical route through the spectral methods

This repository is for a researcher or developer checking how a quasar line profile becomes a velocity measurement, and how pixel selection or component membership can change that measurement. A broad-line peak, the center of one fitted Gaussian and a narrow-line reference are different quantities. Making the chosen observable explicit is the central use of this portable subset.

Start with the constructed example before connecting a fitting backend:

1. Run the method tests and example command below. The new output directory contains its configuration hash, constructed profile/pixel tables, measured quantities and a figure. The checked example is shown below as [the existing method plot](artifacts/example_run/methods_example.png).
2. Compare the broad-only maximum with the maximum after adding a narrow component. Inspect which broad components enter the sum and whether adaptive measurement converged. The example's arbitrary-unit profile is a method demonstration, not one of the research spectra.
3. Inspect the sky-flux selection alongside the excluded-pixel table. Threshold ties and the valid-pixel window are part of the rule; excluding the nominal top tail need not remove exactly five percent.
4. To fit an authorized spectrum, provide observed-frame arrays, variance/mask information, the external parameter file and explicit fit/component settings through the [fit adapter](pfs_methods/fitting.py). A separate approved backend/template installation is required. The example and injected-backend tests do not perform this observational fit.

| Input | Operation | Output for review |
| --- | --- | --- |
| Wavelength, flux density, variance and mask arrays | Validate pixels and convert the stated unit convention | Selected arrays with their original-length selector |
| Explicitly selected broad components | Reconstruct the summed profile and refine the measurement grid | Broad-only array, peak/width observables and convergence information |
| Observed science peak and narrow-line reference | Apply the documented relative-coordinate convention | Signed velocity offset relative to that proxy, with the reference qualification kept separate |
| Measured sky flux in the intended valid context | Apply the retained percentile rule | A pixel exclusion mask for a sensitivity comparison |

### Design choices for inspecting one change at a time

The array interface separates data preparation from a backend installation. Explicit component membership keeps a narrow component or continuum term from silently moving the broad-line observable. Configuration hashes and new output directories preserve the inputs to a comparison. Adaptive-grid convergence addresses numerical resolution; it does not replace observational uncertainty or reference-tracer scatter. The [method notes](docs/methods.md) keep those meanings distinct.

The owner worked on the scientific question, literature, spectrum-field interpretation and the checks used to evaluate results, with supervisor guidance. AI assisted code and analysis. The portable package preserves selected methods and documents its adaptations; upstream fitting and PFS reduction software retain their own authorship. Research spectra, target lists and original figures remain outside this package.

## The measurement being compared

Mg II and [O III] trace different emission regions. This method measures the peak of the sum of selected broad Mg II components after continuum/Fe treatment, and compares it with a narrow [O III] core reference. The centre of an individual broad Gaussian is a model parameter; it is not automatically the peak of the summed broad-line profile.

The sky-selection example shows which supplied pixels a percentile rule excludes. A user can use that mask in a separately configured sensitivity comparison. The published examples contain constructed profiles rather than observational conclusions.

## Run the portable methods

Use Python 3.11 or later with the packages in [requirements.txt](requirements.txt).
The checked environment used Python 3.14, NumPy 2.4.4, SciPy 1.17.1 and
Matplotlib 3.10.8.

```sh
python -m unittest discover -s tests -v
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example
```

The output directory must be new. The example saves its configuration hash,
constructed profile/pixel tables, numerical measurements and a figure.

![Constructed-input method example](artifacts/example_run/methods_example.png)

The left panel shows why a narrow component can move the maximum of the total
profile away from the broad-only peak. The right panel displays the original
95th-percentile sky selection rule on constructed pixels. This example performs profile measurement and pixel selection on constructed inputs.

## Methods available for inspection

| Method | Implementation | What to look for |
|---|---|---|
| Pixel preparation | [spectral_input.py](pfs_methods/spectral_input.py) | Positive variance, dataset-specific mask bits, nm-to-Angstrom and F_nu-to-F_lambda conversion |
| Broad-profile reconstruction and fit interface | [fitting.py](pfs_methods/fitting.py) | Explicit component membership, ln(wavelength) Gaussians, external parameter file and fitting configuration |
| Profile measurements | [profiles.py](pfs_methods/profiles.py) | Peak, centroid, finite-window width, competing peaks, half-maximum topology and adaptive grid refinement |
| Line-coordinate comparison | [coordinates.py](pfs_methods/coordinates.py) | Observed wavelengths, reference convention, population mean correction and velocity sign |
| Strong-sky pixel selection | [sky_selection.py](pfs_methods/sky_selection.py) | Threshold within the selected valid-pixel window; ties can exclude more than five percent |
| Catalog geometry | [catalog_geometry.py](pfs_methods/catalog_geometry.py) | Great-circle separation across RA wraparound and retention of multiple positional candidates |

The tests compare known profile widths and centers, check coordinate/sign
conventions, preserve sky-threshold ties, reject invalid pixels and exercise an
injected fitting backend. The injected backend checks argument flow; it does
not execute PyQSOFit. The [method notes](docs/methods.md) explain the actual
research workflow and which parts are included here.

## Using the fit adapter

`fit_and_measure` accepts observed-frame arrays, an initial redshift, an explicit
parameter file, fit context, science window, science-component prefixes and fit
arguments. The initial redshift places the fitting window; it is not an
independent systemic-redshift measurement. A PyQSOFit installation and local parameter/template files must be supplied separately. The automated tests cover the adapter interface and mathematical methods.

For observational work, compare residuals, parameter boundaries, alternative models and conditional uncertainty as appropriate for the supplied spectrum.

## Local inputs and public examples

The runnable example generates its inputs from [the local example configuration](examples/methods_config.json). To analyse other data, supply arrays already available on your own computer. Observatory access, data acquisition, target catalogues, observed-result tables and original research figures are outside this package. [Package contents](docs/release-status.md) records the publication scope.
