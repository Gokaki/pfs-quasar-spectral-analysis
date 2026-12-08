"""Array-only adaptation of research input preparation (source S2)."""
from __future__ import annotations

import numpy as np

C_ANGSTROM_PER_SECOND = 2.99792458e18


def fnu_njy_to_flambda(wavelength_angstrom, flux_njy):
    """Convert F_nu in nJy to F_lambda in erg s^-1 cm^-2 Angstrom^-1."""
    wavelength = np.asarray(wavelength_angstrom, dtype=float)
    if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
        raise ValueError("Wavelengths must be finite and positive")
    return np.asarray(flux_njy, dtype=float) * 1e-32 * C_ANGSTROM_PER_SECOND / wavelength**2


def prepare_pixels(wavelength_nm, flux_njy, variance_njy2, bitmask, rejected_bits):
    """Select finite pixels with positive variance and no rejected mask bits.

    The caller supplies the rejection bits from the dataset's mask-plane map.
    Returned flux and one-sigma error are scaled to 1e-17 cgs per Angstrom.
    The original-length Boolean selector preserves the relation to input rows.
    """
    wave, flux, variance = [np.asarray(x, dtype=float) for x in
                            (wavelength_nm, flux_njy, variance_njy2)]
    bits = np.asarray(bitmask)
    if wave.ndim != 1 or not (wave.shape == flux.shape == variance.shape == bits.shape):
        raise ValueError("Pixel arrays must be one-dimensional and have equal shapes")
    if bits.dtype.kind not in "iu" or not isinstance(rejected_bits, (int, np.integer)) or rejected_bits < 0:
        raise ValueError("Mask values and rejection bits must be nonnegative integers")
    if np.any(bits < 0):
        raise ValueError("Mask values must be nonnegative")
    good = (np.isfinite(wave) & (wave > 0) & np.isfinite(flux) &
            np.isfinite(variance) & (variance > 0) & ((bits & rejected_bits) == 0))
    observed_a = wave[good] * 10.0
    return {
        "wavelength_obs_A": observed_a,
        "flux_obs_scaled": fnu_njy_to_flambda(observed_a, flux[good]) / 1e-17,
        "sigma_obs_scaled": fnu_njy_to_flambda(observed_a, np.sqrt(variance[good])) / 1e-17,
        "input_valid_mask_all": good,
    }
