"""Fit prepared local arrays with explicit settings and measure broad components.

Adapted from source S2. Supply PyQSOFit and its parameter/template files locally.
"""
from __future__ import annotations

from collections.abc import Mapping
import re

import numpy as np

from .profiles import adaptive_measure
from .configuration import _number, validate_fit_configuration
from .spectral_input import _real_numeric_array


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
            if any(np.iscomplexobj(parameters[key]) for key in keys):
                raise ValueError(f"Complex values in emission component {label}; supply real fitted parameters")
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
    An injected backend can check argument flow using constructed arrays.
    """
    z = _number(z_initial, "z_initial")
    if z <= -1:
        raise ValueError("Initial redshift must be finite and greater than -1")
    settings = validate_fit_configuration(configuration)
    parameter_file = settings["parameter_file"]
    if not isinstance(pixels, Mapping):
        raise ValueError("pixels must contain wavelength_obs_A, flux_obs_scaled and sigma_obs_scaled arrays")
    required = ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled")
    for key in required:
        if key not in pixels:
            raise ValueError(f"Missing pixels.{key}; prepare the local pixel arrays first")
    wave, flux, sigma = [_real_numeric_array(pixels[key], key) for key in required]
    if not (wave.shape == flux.shape == sigma.shape):
        raise ValueError("Fit input arrays must have equal one-dimensional shapes")
    if wave.size < 3:
        raise ValueError(f"Fit input has {wave.size} pixels; supply at least 3 retained pixels")
    if not np.all(np.isfinite([wave, flux, sigma])) or np.any(wave <= 0) or np.any(sigma <= 0):
        raise ValueError("Fit inputs require finite pixels, positive wavelengths and errors")
    if np.any(np.diff(wave) <= 0):
        raise ValueError("wavelength_obs_A must be strictly increasing; reorder all pixel arrays together before fitting")
    fit_range = np.asarray(settings["fit_range_A"], dtype=float)
    science_window = np.asarray(settings["science_window_A"], dtype=float)
    reference = settings["reference_A"]
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        try:
            rest_wave = wave / (1 + z)
        except FloatingPointError as exc:
            raise ValueError("z_initial and wavelength_obs_A produce nonfinite initial-rest wavelengths") from exc
    if np.count_nonzero((rest_wave >= fit_range[0]) & (rest_wave <= fit_range[1])) < 3:
        raise ValueError("fit_range_A contains fewer than 3 supplied pixels; check the observed wavelengths, initial redshift and fit range")
    if backend_factory is None:
        try:
            from pyqsofit.PyQSOFit import QSOFit
        except ImportError as exc:
            raise ImportError("This fit needs a compatible local PyQSOFit installation and parameter/template files; see docs/methods.md") from exc
        backend_factory = QSOFit
    fit = backend_factory(wave, flux, sigma, z, path=str(parameter_file.parent))
    arguments = dict(settings["fit_arguments"])
    arguments.update(wave_range=fit_range, param_file_name=parameter_file.name, epsilon_jitter=0)
    fit.Fit(**arguments)
    names, values = [str(x).strip() for x in fit.line_result_name], list(fit.line_result)
    if len(names) != len(values) or len(set(names)) != len(names):
        raise ValueError("Backend parameter names must be unique and match values")
    numeric = {}
    for name, value in zip(names, values):
        if np.iscomplexobj(value):
            raise ValueError(f"Backend parameter {name} is complex; check the fitted parameter values")
        try:
            numeric[str(name).strip()] = float(value)
        except (ValueError, TypeError):
            continue
    evaluator, membership = broad_profile(numeric, settings["science_prefixes"])
    measured, convergence, grid, profile = adaptive_measure(evaluator, science_window, reference, **settings["resources"])
    return {"observables": measured, "grid_convergence": convergence,
            "component_membership": membership, "wavelength_initial_rest_A": grid,
            "broad_only_profile": profile, "backend": fit}
