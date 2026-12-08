# From local arrays to a line measurement

## Choose an entry point

Run `examples.run_methods` to inspect a constructed profile and sky-selection example. Use `--dry-run` to check its configuration and grid plan first. Run `examples.check_pixels` to inspect a local NPZ file and prepare its pixel arrays. Pass the prepared arrays and explicit fit settings to `fit_and_measure` when a local PyQSOFit installation and parameter/template files are available.

```mermaid
flowchart LR
  A[Local NPZ or supplied arrays] --> B[Check array sizes and pixel quality]
  B --> C[Convert units and preserve row selector]
  C --> D[Fit with local backend and explicit settings]
  D --> E[Sum selected broad components]
  E --> F[Measure within the permitted grids]
  F --> G[Peak, widths and stopping reason]
  H[Supplied valid-context sky array] --> I[Percentile exclusion mask]
  G --> J[Relative velocity calculation]
  K[Supplied narrow-line reference] --> J
```

## Responsibilities

| Operation | Implementation | Result |
| --- | --- | --- |
| Configuration checks | `configuration.py` | Validated windows, components and resource limits |
| Local NPZ checks | `local_input.py` | Bounded numeric arrays with named units |
| Pixel selection and conversion | `spectral_input.py` | Selected observed-frame wavelengths, scaled flux and errors, original-row selector and quality counts |
| Backend calls | `fitting.py`, `fit_and_measure` | Fitted parameters from explicitly supplied context |
| Component reconstruction | `fitting.py`, `broad_profile` | Sum of components selected by parameter-name prefixes |
| Profile measurement | `profiles.py` | Finite-window measurements, ambiguity flags, actual grid work and stopping reason |
| Relative coordinates | `coordinates.py` | Velocities under the documented reference convention |
| Sky selection | `sky_selection.py` | Exclusion mask and percentile threshold |
| Catalogue geometry | `catalog_geometry.py` | Pairwise angular separations |

## Inspect a result

The constructed example reads `methods_config.json`, builds broad and narrow emission components, and creates noisy pixels using the configured random seed. Follow a value in the plot through the profile or pixel table to `result.json`, which records the effective settings and calculation work. Change one component, window or resource setting for the next comparison and choose a new output path.

The quality-check command saves `prepared_pixels.npz` and `quality.json` when an output directory is requested. `input_valid_mask_all` links each retained pixel to its original row. Keep this selector when comparing exclusions with other arrays from the same input.
