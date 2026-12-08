"""Pairwise spherical separation retained from research source S5.

Input arrays are one-dimensional RA/Dec in degrees; output is arcseconds.
Keep all candidates within the selected radius before reviewing multiplicity.
"""
from __future__ import annotations
import numpy as np


def angular_separation_arcsec(pfs_ra_deg: np.ndarray, pfs_dec_deg: np.ndarray, radio_ra_deg: np.ndarray, radio_dec_deg: np.ndarray) -> np.ndarray:
    pfs_ra = np.deg2rad(pfs_ra_deg)[:, np.newaxis]
    pfs_dec = np.deg2rad(pfs_dec_deg)[:, np.newaxis]
    radio_ra = np.deg2rad(radio_ra_deg)[np.newaxis, :]
    radio_dec = np.deg2rad(radio_dec_deg)[np.newaxis, :]
    delta_ra = radio_ra - pfs_ra
    delta_dec = radio_dec - pfs_dec
    haversine_value = np.sin(delta_dec / 2.0) ** 2 + np.cos(pfs_dec) * np.cos(radio_dec) * np.sin(delta_ra / 2.0) ** 2
    haversine_value = np.clip(haversine_value, 0.0, 1.0)
    separation_rad = 2.0 * np.arcsin(np.sqrt(haversine_value))
    separation_arcsec = np.rad2deg(separation_rad) * 3600.0
    return separation_arcsec
