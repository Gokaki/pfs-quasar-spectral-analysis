# Contributions and source correspondence

The owner worked on the scientific question, literature reading, interpretation of spectrum fields and evaluation of analysis checks with supervisor guidance. AI assisted implementation and documentation. The portable edition organises selected project methods and their tests.

| Project method | Included implementation |
| --- | --- |
| Emission-profile measurement | `pfs_methods/profiles.py` retains selected profile and adaptive-grid definitions |
| Array input preparation and fitting interface | `pfs_methods/spectral_input.py` and `pfs_methods/fitting.py` adapt the project methods to explicit local arrays and configuration |
| Relative line coordinates | `pfs_methods/coordinates.py` retains the selected wavelength and velocity formulas |
| Sky-pixel selection | `pfs_methods/sky_selection.py` retains the percentile selection rule |
| Catalogue geometry | `pfs_methods/catalog_geometry.py` retains a pairwise spherical-separation function |

The original project filenames, private source locations and detailed source correspondence are held in the owner's local records. The selected mathematical definitions were compared with those records during preparation. The array and fit adapters add input checks and explicit configuration.

The example and tests use constructed inputs. No research spectra, target identifiers, observed-result tables, private messages or data-acquisition scripts are included.

The fitting backend is the separately installed [PyQSOFit](https://github.com/legolason/PyQSOFit) package. Its code, templates, authorship and GPL-3.0 licence remain upstream. PFS reduction software and observatory infrastructure are not redistributed here. The portfolio does not claim authorship of either upstream system.
