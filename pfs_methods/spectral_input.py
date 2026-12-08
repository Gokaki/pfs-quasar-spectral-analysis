"""Array-only adaptation of research input preparation (source S2)."""
from __future__ import annotations

import numpy as np

C_ANGSTROM_PER_SECOND = 2.99792458e18


def _plain_array(value, name):
    """Check array shape and metadata before interpreting its values."""
    if (getattr(value, "unit", None) is not None or
            getattr(value, "units", None) is not None):
        raise ValueError(
            f"{name} has attached units. Convert to the documented unit and "
            "pass a plain numeric array."
        )
    if np.ma.is_masked(value):
        raise ValueError(
            f"{name} contains active masked values. Encode exclusions "
            "explicitly before passing plain arrays."
        )
    try:
        array = np.asarray(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(
            f"{name} must be a regular one-dimensional array. "
            "Provide one value per pixel."
        ) from error
    if array.ndim != 1:
        raise ValueError(
            f"{name} must be one-dimensional; received shape {array.shape}."
        )
    return array


def _real_numeric_array(value, name):
    """Return a 1-D float64 array, leaving row selection to the caller.

    Original NaN/Inf entries remain available for selection or validation.
    Integer and floating-point dtypes are accepted; units and active NumPy
    masks require explicit caller handling before conversion.
    """
    array = _plain_array(value, name)
    if array.dtype.kind not in "iuf":
        raise ValueError(
            f"{name} has dtype {array.dtype}. Provide a real integer or "
            "floating-point array and use np.nan for missing measurements."
        )
    try:
        with np.errstate(over="raise", invalid="raise"):
            return np.asarray(array, dtype=float)
    except (TypeError, ValueError, OverflowError, FloatingPointError) as error:
        raise ValueError(
            f"{name} cannot be represented as float64. "
            "Check its units and numeric magnitudes."
        ) from error


def fnu_njy_to_flambda(wavelength_angstrom, flux_njy):
    """Convert F_nu in nJy to F_lambda in erg s^-1 cm^-2 Angstrom^-1."""
    wavelength = np.asarray(wavelength_angstrom, dtype=float)
    if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
        raise ValueError("Wavelengths must be finite and positive")
    return np.asarray(flux_njy, dtype=float) * 1e-32 * C_ANGSTROM_PER_SECOND / wavelength**2


def prepare_pixels(wavelength_nm, flux_njy, variance_njy2, bitmask, rejected_bits):
    """Select finite pixels with positive variance and no rejected mask bits.

    Supply aligned observed wavelength [nm], flux density [nJy], variance
    [nJy^2] and integer mask arrays. Choose rejected_bits from the input's
    mask definitions. Returned flux and one-sigma error are scaled to 1e-17
    erg s^-1 cm^-2 Angstrom^-1. True in input_valid_mask_all retains an
    original row. input_quality reports counts and retained wavelength order;
    its rejection reason counts can overlap. Empty selections are returned.
    """
    wave = _real_numeric_array(wavelength_nm, "wavelength_nm")
    flux = _real_numeric_array(flux_njy, "flux_njy")
    variance = _real_numeric_array(variance_njy2, "variance_njy2")
    bits = _plain_array(bitmask, "bitmask")
    for name, array in (("flux_njy", flux), ("variance_njy2", variance),
                        ("bitmask", bits)):
        if array.shape != wave.shape:
            raise ValueError(
                f"{name} has shape {array.shape}; expected {wave.shape} "
                "to match wavelength_nm. Keep all pixel rows aligned."
            )
    # Empty lists naturally have a floating dtype but contain no mask values.
    if bits.size == 0 and bits.dtype.kind == "f":
        bits = np.empty(0, dtype=np.uint8)
    if bits.dtype.kind not in "iu":
        raise ValueError(
            f"bitmask has dtype {bits.dtype}. Provide an integer array "
            "containing the mask values defined for your input."
        )
    if (isinstance(rejected_bits, (bool, np.bool_)) or
            not isinstance(rejected_bits, (int, np.integer)) or rejected_bits < 0):
        raise ValueError(
            "Set rejected_bits to a nonnegative integer from your input's "
            "mask definitions."
        )
    if np.any(bits < 0):
        raise ValueError(
            "bitmask contains negative values. Check the mask definitions "
            "and supply nonnegative integer values."
        )
    # Valid nonnegative values cannot set bits above this dtype's maximum.
    effective_bits = int(rejected_bits) & int(np.iinfo(bits.dtype).max)
    flagged = (bits & np.asarray(effective_bits, dtype=bits.dtype)) != 0
    good = (np.isfinite(wave) & (wave > 0) & np.isfinite(flux) &
            np.isfinite(variance) & (variance > 0) & ~flagged)
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
            observed_a = wave[good] * 10.0
            converted_flux = fnu_njy_to_flambda(observed_a, flux[good]) / 1e-17
            converted_sigma = fnu_njy_to_flambda(
                observed_a, np.sqrt(variance[good])) / 1e-17
    except FloatingPointError as error:
        raise ValueError(
            "Unit conversion exceeded floating-point limits. Check the "
            "wavelength, flux and variance units and magnitudes."
        ) from error
    if (np.any(~np.isfinite(observed_a)) or
            np.any(~np.isfinite(converted_flux)) or
            np.any(~np.isfinite(converted_sigma)) or np.any(converted_sigma <= 0)):
        raise ValueError(
            "Unit conversion requires finite outputs and positive one-sigma "
            "errors. Check the input units and magnitudes."
        )
    if observed_a.size == 0:
        order = "empty"
    elif observed_a.size == 1:
        order = "single"
    elif np.all(observed_a[1:] > observed_a[:-1]):
        order = "increasing"
    elif np.all(observed_a[1:] < observed_a[:-1]):
        order = "decreasing"
    else:
        order = "nonmonotonic"
    retained = int(np.count_nonzero(good))
    quality = {
        "input_count": int(wave.size),
        "retained_count": retained,
        "rejected_count": int(wave.size) - retained,
        "has_retained_pixels": retained > 0,
        "rejection_counts": {
            "nonfinite_wavelength": int(np.count_nonzero(~np.isfinite(wave))),
            "nonpositive_wavelength": int(np.count_nonzero(np.isfinite(wave) & (wave <= 0))),
            "nonfinite_flux": int(np.count_nonzero(~np.isfinite(flux))),
            "nonfinite_variance": int(np.count_nonzero(~np.isfinite(variance))),
            "nonpositive_variance": int(np.count_nonzero(np.isfinite(variance) & (variance <= 0))),
            "rejected_mask_bits": int(np.count_nonzero(flagged)),
        },
        "retained_wavelength_order": order,
    }
    return {
        "wavelength_obs_A": observed_a,
        "flux_obs_scaled": converted_flux,
        "sigma_obs_scaled": converted_sigma,
        "input_valid_mask_all": good,
        "input_quality": quality,
    }
