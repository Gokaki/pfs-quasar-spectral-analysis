# Contributions and source correspondence

The owner worked on the scientific question, literature reading, interpretation of spectrum fields and analysis checks with supervisor guidance. AI assisted implementation and documentation. This package organises selected methods, explicit local-array interfaces and constructed-input tests.

| Project method | Included implementation |
| --- | --- |
| Emission-profile measurement | `profiles.py` retains the profile definitions and adaptive-grid stability rule |
| Pixel preparation and fitting | `spectral_input.py` and `fitting.py` adapt the methods to supplied arrays and explicit settings |
| Relative line coordinates | `coordinates.py` retains the wavelength and velocity formulas |
| Sky-pixel selection | `sky_selection.py` retains the percentile rule, including threshold ties |
| Catalogue geometry | `catalog_geometry.py` retains pairwise spherical separation |

The selected mathematical definitions were compared with the project records during preparation. This edition adds field-specific input checks, local NPZ inspection, effective-configuration records and limits on adaptive-grid work. The examples generate their inputs mathematically.

The fitting backend is the separately installed [PyQSOFit](https://github.com/legolason/PyQSOFit) package. Its code, templates, authorship and GPL-3.0 licence remain upstream. PFS reduction software is also maintained by its upstream authors. Neither system is redistributed in this package.
