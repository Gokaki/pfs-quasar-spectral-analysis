"""Configurable public-API fit adapter and broad-profile reconstruction.

Adapted from source S2. The full research recipes, Fe templates and PyQSOFit
installation are external inputs; this file contains no dataset locations.
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
import re

import numpy as np

from .profiles import adaptive_measure


def broad_profile(parameters: Mapping[str, float], prefixes=("MgII_br1", "MgII_br2")):
    """Reconstruct only selected broad components in ln(wavelength).

    Each component has *_scale, *_centerwave and *_sigma fields. Centers are
    natural logs of Angstrom wavelengths; sigma is in ln(wavelength).
    Continuum, Fe and narrow Mg II remain outside the primary science profile.
    """
    components = []
    for prefix in prefixes:
        pattern = re.compile(rf"^{re.escape(prefix)}_(\d+)_scale$")
        for name in sorted(parameters):
            match = pattern.match(name)
            if match is None:
                continue
            label = f"{prefix}_{match.group(1)}"
            keys = (name, label + "_centerwave", label + "_sigma")
            if not all(key in parameters for key in keys):
                raise ValueError(f"Incomplete component: {label}")
            scale, center, sigma = (float(parameters[key]) for key in keys)
            if not np.all(np.isfinite([scale, center, sigma])) or scale < 0 or sigma <= 0:
                raise ValueError(f"Invalid emission component: {label}")
            components.append((scale, center, sigma, label))
    if not components:
        raise ValueError("No selected broad components")

    def evaluate(wavelength_a):
        wave = np.asarray(wavelength_a, dtype=float)
        if np.any(~np.isfinite(wave)) or np.any(wave <= 0):
            raise ValueError("Wavelengths must be finite and positive")
        log_wave = np.log(wave)
        total = np.zeros_like(log_wave)
        for scale, center, sigma, _ in components:
            total += scale * np.exp(-0.5 * ((log_wave - center) / sigma)**2)
        return total

    return evaluate, tuple(row[3] for row in components)


def fit_and_measure(pixels, z_initial, configuration, *, backend_factory=None):
    """Call QSOFit/Fit using an explicit parameter file and measure its profile.

    The configuration supplies parameter_file, fit_range_A, science_window_A,
    reference_A, science_prefixes and fit_arguments. Fit ranges are initial-rest
    coordinates. The backend receives observed-frame wavelength/flux/error.
    A test backend may be injected to check the interface without running fits.
    """
    z = float(z_initial)
    if not np.isfinite(z) or z <= -1:
        raise ValueError("Initial redshift must be finite and greater than -1")
    parameter_file = Path(configuration["parameter_file"])
    if not parameter_file.is_file():
        raise FileNotFoundError(parameter_file)
    wave, flux, sigma = [np.asarray(pixels[key], dtype=float) for key in
                         ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")]
    if wave.ndim != 1 or not (wave.shape == flux.shape == sigma.shape) or wave.size < 3:
        raise ValueError("Fit input arrays must have equal one-dimensional shapes")
    if not np.all(np.isfinite([wave, flux, sigma])) or np.any(wave <= 0) or np.any(sigma <= 0):
        raise ValueError("Fit inputs require finite pixels, positive wavelengths and errors")
    fit_range = np.asarray(configuration["fit_range_A"], dtype=float)
    science_window = np.asarray(configuration["science_window_A"], dtype=float)
    reference = float(configuration["reference_A"])
    for bounds in (fit_range, science_window):
        if bounds.shape != (2,) or not np.all(np.isfinite(bounds)) or not 0 < bounds[0] < bounds[1]:
            raise ValueError("Windows require increasing positive bounds")
    if not fit_range[0] <= science_window[0] < science_window[1] <= fit_range[1]:
        raise ValueError("The science window must lie in the fit context")
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError("The reference wavelength must be finite and positive")
    if backend_factory is None:
        from pyqsofit.PyQSOFit import QSOFit
        backend_factory = QSOFit
    fit = backend_factory(wave, flux, sigma, z, path=str(parameter_file.parent))
    arguments = dict(configuration["fit_arguments"])
    reserved = {"wave_range", "param_file_name", "epsilon_jitter"}
    if reserved.intersection(arguments):
        raise ValueError("Set reserved arguments through the explicit configuration")
    arguments.update(wave_range=fit_range, param_file_name=parameter_file.name, epsilon_jitter=0)
    fit.Fit(**arguments)
    names, values = list(fit.line_result_name), list(fit.line_result)
    if len(names) != len(values) or len(set(map(str, names))) != len(names):
        raise ValueError("Backend parameter names must be unique and match values")
    numeric = {}
    for name, value in zip(names, values):
        try:
            numeric[str(name).strip()] = float(value)
        except (ValueError, TypeError):
            continue
    evaluator, membership = broad_profile(numeric, tuple(configuration["science_prefixes"]))
    measured, convergence, grid, profile = adaptive_measure(evaluator, science_window, reference)
    return {"observables": measured, "grid_convergence": convergence,
            "component_membership": membership, "wavelength_initial_rest_A": grid,
            "broad_only_profile": profile, "backend": fit}
