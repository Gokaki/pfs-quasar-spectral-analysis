# PFS quasar spectral analysis

Measure emission-line profiles and prepare locally supplied quasar-spectrum arrays. The package reconstructs selected broad components, measures their peak and widths, compares relative line velocities and inspects sky-pixel selection. The runnable example generates constructed inputs from a JSON configuration.

## Try the methods

Use Python 3.11 or later with [requirements.txt](requirements.txt). The checked environment is Python 3.14.4, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8.

```sh
python -m unittest discover -s tests -v
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example --dry-run
python -m examples.run_methods --config examples/methods_config.json --output artifacts/local_example
```

The dry run checks the configuration and shows the permitted grid sizes. The calculation writes into a new directory; choose another output path for each comparison.

| File | What to inspect |
| --- | --- |
| `result.json` | Effective configuration and hashes, component membership, peak and width measurements, grid sizes and stopping reason |
| `constructed_profile.csv` | The selected broad profile, added narrow component and their sum |
| `constructed_pixels.csv` | Constructed noisy pixels, sky values and the original-row exclusion mask |
| `methods_example.png` | Profile peaks and sky-threshold exclusions; omit with `--no-plot` |

![Constructed profile and pixel-selection example](artifacts/example_run/methods_example.png)

The left panel shows how an added narrow component moves the combined maximum away from the broad-profile peak. The right panel shows which constructed pixels meet the sky-selection threshold.

## Change a component or calculation budget

Edit [methods_config.json](examples/methods_config.json) to choose the reference wavelength, measurement window, component amplitudes, velocity offsets, log-wavelength widths and random seed. Wavelengths are in Angstrom and velocities in km/s. The command identifies missing or unknown fields and rejects invalid widths before creating output.

Use a point budget to inspect a smaller calculation:

```sh
python -m examples.run_methods --config examples/methods_config.json --output artifacts/small_grid --max-evaluated-points 6002 --no-plot
```

This permits the 2,001-point and 4,001-point grids. The result records 6,002 evaluated points and `converged: false`; the command exits with status 3. At least two consecutive stable comparisons are required for convergence. [Resource controls](docs/resources.md) explain the limits and the unchanged default sequence.

Configuration-file resource settings are overridden by the corresponding command-line options. The result saves the effective settings and their hash alongside the hash of the original configuration file.

## Check your local pixel arrays

Save aligned one-dimensional arrays in an NPZ file with these exact names:

| Array | Unit or type |
| --- | --- |
| `wavelength_nm` | Observed wavelength in nm |
| `flux_njy` | Flux density in nJy; negative finite values are retained |
| `variance_njy2` | Variance in nJy squared |
| `bitmask` | Nonnegative integer mask values |

Choose the rejection flags from your input's mask definitions, then run:

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

The command reports retained and rejected counts, overlapping rejection reasons and wavelength order. It preserves row order and saves the original-length selector with the converted arrays. The default input budget is 64 MiB for the file and 64 MiB for its uncompressed members. [Input preparation](docs/input-quality.md) includes a small file-creation example, output units and mask semantics.

## Fit a supplied spectrum

Pass prepared observed-frame wavelength, flux and one-sigma error arrays to `fit_and_measure`. Supply a local PyQSOFit installation, parameter/template files, an initial redshift, a fitting range, a measurement window and the broad-component prefixes to sum. The adapter checks these settings and the pixel structure before constructing the backend. See the [fit configuration example](docs/methods.md#configure-a-fit).

The broad Mg II observable is the peak of the summed selected broad components after continuum/Fe treatment. An individual Gaussian centre and a narrow [O III] core reference have separate meanings. Check component membership, residuals, parameter boundaries and alternative models when interpreting a fit.

## Follow the implementation

| Operation | Source |
| --- | --- |
| Local file checks and pixel selection | [local_input.py](pfs_methods/local_input.py), [spectral_input.py](pfs_methods/spectral_input.py) |
| Configuration validation | [configuration.py](pfs_methods/configuration.py) |
| Backend calls and broad-component reconstruction | [fitting.py](pfs_methods/fitting.py) |
| Peak, widths and adaptive grids | [profiles.py](pfs_methods/profiles.py) |
| Relative line coordinates | [coordinates.py](pfs_methods/coordinates.py) |
| Sky-percentile selection | [sky_selection.py](pfs_methods/sky_selection.py) |
| Pairwise angular separation | [catalog_geometry.py](pfs_methods/catalog_geometry.py) |

The [data flow](docs/architecture.md) connects these modules. [Method notes](docs/methods.md) give the formulas, reference convention and finite-window conditions. The tests cover known Gaussian widths, ambiguous profiles, mask and unit handling, resource limits, configuration errors and backend argument flow using constructed arrays.

## Project background

This work grew from my supervised summer research. I worked on the scientific question and literature, interpreted spectrum fields, and designed the analysis workflow and checks. I used AI to help write and review the code and documentation. [Contributions and source correspondence](docs/provenance.md) describe the adaptations and upstream software. [Package contents](docs/release-status.md) records the included material and external fitting dependencies.
