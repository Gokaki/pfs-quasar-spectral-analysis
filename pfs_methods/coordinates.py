"""Line-coordinate formulas retained from research source S3.

Negative relative velocity denotes blueshift. The -37 km/s [O III] mean is a
historical population calibration, not a measured correction for every object.
"""
from __future__ import annotations
import numpy as np


C_KMS = 299792.458

MGII_REST_A = 2798.75

OIII_REST_A = 5008.24

OIII_CORE_MEAN_KMS = -37.0

def nmad(values: np.ndarray) -> float:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return float('nan')
    center = float(np.median(finite))
    return float(1.4826 * np.median(np.abs(finite - center)))

def redshift_from_observed(wavelength_obs_A: np.ndarray | float, rest_A: float) -> np.ndarray:
    return np.asarray(wavelength_obs_A, dtype=float) / float(rest_A) - 1.0

def systemic_proxy_redshift(z_oiii_core: np.ndarray | float) -> np.ndarray:
    return (1.0 + np.asarray(z_oiii_core, dtype=float)) / (1.0 + OIII_CORE_MEAN_KMS / C_KMS) - 1.0

def pair_velocity(z_mgii: np.ndarray | float, z_sys_proxy: np.ndarray | float) -> np.ndarray:
    return C_KMS * ((1.0 + np.asarray(z_mgii, dtype=float)) / (1.0 + np.asarray(z_sys_proxy, dtype=float)) - 1.0)

def relativistic_velocity(z_mgii: np.ndarray | float, z_sys_proxy: np.ndarray | float) -> np.ndarray:
    ratio = (1.0 + np.asarray(z_mgii, dtype=float)) / (1.0 + np.asarray(z_sys_proxy, dtype=float))
    return C_KMS * (ratio * ratio - 1.0) / (ratio * ratio + 1.0)

def oiii_observed_wavelength(z_initial: np.ndarray | float, core_velocity_kms: np.ndarray | float) -> np.ndarray:
    return OIII_REST_A * (1.0 + np.asarray(z_initial, dtype=float)) * (1.0 + np.asarray(core_velocity_kms, dtype=float) / C_KMS)
