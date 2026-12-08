# From local arrays to a reviewed line measurement

## Entry points

Use [the constructed example](../examples/run_methods.py) to inspect the measurement path without an observational dataset. Use [the tests](../tests/test_methods.py) to see inputs with known answers. For other spectra, pass arrays that are already on the local computer to the functions below.

```mermaid
flowchart LR
  A[Local wavelength, flux, variance and mask arrays] --> B[Validate pixels and convert units]
  B --> C[Optional separately installed fitting backend]
  C --> D[Select broad components explicitly]
  D --> E[Reconstruct summed broad profile]
  E --> F[Refine measurement grid]
  F --> G[Peak, widths and convergence record]
  H[Local sky array] --> I[Percentile pixel selector]
  I --> J[Mask for a configured sensitivity comparison]
  G --> K[Relative velocity calculation]
  L[Locally supplied narrow-line reference] --> K
```

## How responsibilities are separated

| Responsibility | Source | Input and result |
| --- | --- | --- |
| Pixel selection and units | [spectral_input.py](../pfs_methods/spectral_input.py) | Equal-length arrays and caller-specified mask bits produce selected observed-frame wavelength, scaled flux, one-sigma error and a selector for the original rows |
| Backend interface | [fitting.py](../pfs_methods/fitting.py), `fit_and_measure` | Explicit local parameter file, fit range and component settings produce a reconstructed broad profile and measured quantities |
| Component reconstruction | [fitting.py](../pfs_methods/fitting.py), `broad_profile` | Selected parameter-name prefixes determine which positive log-wavelength Gaussian components enter the sum |
| Profile measurement | [profiles.py](../pfs_methods/profiles.py) | A supplied profile is measured over a finite window; the adaptive route records grid refinement and flags ambiguous widths or competing peaks |
| Relative coordinates | [coordinates.py](../pfs_methods/coordinates.py) | Supplied observed wavelengths or redshifts become relative velocities under the documented reference convention |
| Sky selection | [sky_selection.py](../pfs_methods/sky_selection.py) | Supplied valid-context sky values produce an exclusion mask and threshold |
| Catalogue geometry | [catalog_geometry.py](../pfs_methods/catalog_geometry.py) | Supplied coordinate arrays produce pairwise angular separations |

The mathematical methods do not discover a dataset or acquire one. The optional fitting backend and its parameter/template files are installed and supplied separately.

## Inspect one example

The example reads [methods_config.json](../examples/methods_config.json), constructs broad and narrow emission components, constructs noisy pixels with a fixed random seed and runs the profile and selection functions. Its new output directory contains the configuration hash, profile table, pixel table, JSON measurements and comparison plot. Follow a plotted value back through those outputs and the configuration before changing a component or threshold.

The tests address known Gaussian centres and widths, separated peaks, finite-window crossings, variance and bitmask selection, coordinate signs, percentile ties and the optional backend's argument flow. These checks make it possible to inspect a small change without starting an observational fitting run.
