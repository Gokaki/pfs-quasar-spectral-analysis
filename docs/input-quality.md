# Check local spectral pixels

Call `prepare_pixels` with aligned wavelength, flux density, variance and
integer mask arrays. It returns the selected pixels, a selector for the original
rows and a summary of the exclusions.

```python
import numpy as np
from pfs_methods.spectral_input import prepare_pixels

pixels = prepare_pixels(
    wavelength_nm=[500, 501, 502, 503],
    flux_njy=[10, np.nan, -4, 2],
    variance_njy2=[4, 4, 9, 0],
    bitmask=np.array([0, 0, 4, 0], dtype=np.uint32),
    rejected_bits=2,
)
print(np.flatnonzero(pixels["input_valid_mask_all"]).tolist())
print(pixels["wavelength_obs_A"].tolist())
print(pixels["input_quality"]["rejection_counts"])
```

The selected row indices are `[0, 2]`, with observed wavelengths
`[5000.0, 5020.0]` Angstrom. The NaN flux and zero variance exclude the other
rows. Negative finite flux remains eligible. The mask value 4 remains eligible
because this example rejects bit 2; choose the rejection bits from your own
input's mask definitions.

## Check an NPZ file

Save local arrays under the exact argument names. This constructed example
creates `local_pixels.npz`; choose another filename if it already exists.

```python
from pathlib import Path
import numpy as np

with Path("local_pixels.npz").open("xb") as stream:
    np.savez(
        stream,
        wavelength_nm=np.array([500, 501, 502, 503, 504.]),
        flux_njy=np.array([10, np.nan, -4, 2, 8.]),
        variance_njy2=np.array([4, 4, 9, 0, 1.]),
        bitmask=np.array([0, 0, 4, 0, 0], dtype=np.uint32),
    )
```

From the repository directory, run:

```sh
python -m examples.check_pixels local_pixels.npz --rejected-bits 0x2 --output artifacts/prepared_pixels
```

The command retains original rows `[0, 2, 4]` and reports observed wavelengths
from 5000 to 5040 Angstrom. The new output directory contains
`prepared_pixels.npz` with converted arrays and the original-length selector,
and `quality.json` with the counts, units and fit-structure status. Choose a new
output directory for each run.

The loader accepts exactly these four plain numeric arrays in NPY version 1
or 2 members and loads them with `allow_pickle=False`. Its default limit is
64 MiB for the NPZ file and, separately, 64 MiB for the sum of uncompressed NPY
members including headers. It checks the stored and declared sizes before
loading the arrays. Use `--max-input-bytes` to set both limits for a larger file.

An empty or non-increasing selection still produces the diagnostic output;
the command exits with status 3 and gives a next action. Status 0 means that
at least three retained pixels are in increasing order. Input errors exit with
status 2; file-access or missing-dependency errors exit with status 1.

## Supply the stated units

| Argument | Expected values |
| --- | --- |
| `wavelength_nm` | Observed-frame wavelength in nm |
| `flux_njy` | F_nu flux density in nJy |
| `variance_njy2` | Variance in nJy squared |
| `bitmask` | Nonnegative integer mask values, one per pixel |
| `rejected_bits` | Nonnegative integer selecting the bits that exclude a row |

The pixel arrays must be one-dimensional and have equal shapes. Supply real
integer or floating-point measurement arrays and use `np.nan` for missing
measurements. Boolean, complex, date, timedelta, string and object measurement
arrays raise a field-specific error. An empty mask list is accepted when the
pixel arrays are empty.

For a unit-bearing object, first convert to the stated unit, then pass its
numeric values. With Astropy Quantity, for example, use
`wavelength.to_value("nm")`. Match the wavelength convention to your reference
lines: a vacuum-wavelength recipe requires vacuum input wavelengths.

The conversion uses `wavelength_A = wavelength_nm * 10` and
`F_lambda = F_nu * 1e-32 * 2.99792458e18 / wavelength_A**2`.
This wavelength dependence follows the
[spectral-density conversion](https://docs.astropy.org/en/stable/units/equivalencies.html#spectral-flux-and-luminosity-density-units).
After conversion, the helper divides flux and one-sigma error values by `1e-17`.
The returned arrays therefore use `1e-17 erg s^-1 cm^-2 Angstrom^-1` as their
unit. The error conversion starts with
`sqrt(variance_njy2)`. Supply variance rather than standard deviation or inverse
variance.

## Read the selected rows and diagnostics

A row is retained when wavelength is finite and positive, flux is finite,
variance is finite and positive, and `(bitmask & rejected_bits) == 0`.
`input_valid_mask_all` has the original input length; `True` retains a row.
All selected output arrays keep those rows in their original order.

| Returned field | Meaning |
| --- | --- |
| `wavelength_obs_A` | Selected observed-frame wavelengths in Angstrom |
| `flux_obs_scaled` | Selected F_lambda values in units of 1e-17 erg s^-1 cm^-2 Angstrom^-1 |
| `sigma_obs_scaled` | Selected one-sigma errors with the same scaling |
| `input_valid_mask_all` | Original-length Boolean selector; True retains a row |
| `input_quality` | Counts and order information listed below |

`input_quality` contains `input_count`, `retained_count`, `rejected_count`,
`has_retained_pixels`, `rejection_counts` and `retained_wavelength_order`.
The reason counts cover nonfinite wavelength, nonpositive finite wavelength,
nonfinite flux, nonfinite variance, nonpositive finite variance and rejected
mask bits. A row with both NaN flux and zero variance contributes to both reason
counts; `rejected_count` counts that row once.

Empty inputs and selections with no retained rows return empty numeric arrays
and `has_retained_pixels=false`. Inspect the reason counts and your rejection-bit
selection before fitting. The fitting adapter requires at least three retained
pixels in strictly increasing observed wavelength.

`retained_wavelength_order` is `empty`, `single`, `increasing`, `decreasing` or
`nonmonotonic`. Increasing and decreasing are strict; repeated wavelengths in
an array with at least two rows count as nonmonotonic. For a decreasing or
nonmonotonic selection, check the original row order and duplicate wavelengths
before fitting.

## Correct an input error

| Reported problem | Next action |
| --- | --- |
| A field has the wrong shape | Keep one value per pixel and align all arrays to the same original rows. |
| A measurement has an unsupported dtype | Create a real integer or floating-point array explicitly; use np.nan for missing measurements. |
| An array carries units | Convert to the argument's stated unit before passing numeric values. |
| An array contains active masked values | Encode those exclusions in the supplied bitmask, or use np.nan in the affected measurement array. Keep the pixel arrays aligned. |
| The bitmask is floating-point, Boolean or contains negative values | Check the dataset's mask definitions and supply nonnegative integer mask values. |
| Unit conversion exceeds floating-point limits or produces nonfinite values or nonpositive errors | Check the input units and numeric magnitudes before retrying. |

NumPy masked arrays use `True` to exclude values, as described in the
[NumPy masked-array guide](https://numpy.org/doc/stable/reference/maskedarray.generic.html).
Resolve active NumPy masks before calling this helper. Its returned
`input_valid_mask_all` uses `True` for retained rows.

