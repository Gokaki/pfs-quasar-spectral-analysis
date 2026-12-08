"""Finite-window emission-profile measurements retained from research source S1.

Inputs are nonnegative emission profiles after nuisance subtraction. Wavelength
coordinates are Angstrom; velocity fields use the original low-speed convention.
This module measures profiles; it does not fit spectra or certify a reference.
"""
from __future__ import annotations
from collections.abc import Callable
import numpy as np
from scipy.signal import find_peaks


C_KMS = 299792.458

INITIAL_GRID_POINTS = 2001

MAXIMUM_GRID_POINTS = 128001

MAXIMUM_REFINEMENTS = 6

VELOCITY_TOLERANCE_KMS = 1.0

REQUIRED_CONSECUTIVE_STABLE_STEPS = 2

COMPARABLE_PEAK_RELATIVE_HEIGHT = 0.98

COMPARABLE_PEAK_MIN_SEPARATION_KMS = 300.0

def profile_observables(wavelength: np.ndarray, profile_input: np.ndarray, reference_angstrom: float) -> dict[str, object]:
    grid = np.asarray(wavelength, dtype=float)
    profile = np.asarray(profile_input, dtype=float)
    if grid.ndim != 1 or profile.ndim != 1 or grid.size != profile.size or (grid.size < 3):
        raise ValueError('PROFILE_INPUT_SHAPE_INVALID')
    if np.any(~np.isfinite(grid)) or np.any(~np.isfinite(profile)):
        raise ValueError('PROFILE_INPUT_NONFINITE')
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError('PROFILE_GRID_NOT_STRICTLY_INCREASING')
    positive = np.clip(profile, 0.0, None)
    area = float(np.trapezoid(positive, grid))
    if not np.isfinite(area) or area <= 0.0:
        raise ValueError('PROFILE_NONPOSITIVE_AREA')
    peak_index = int(np.argmax(positive))
    peak = float(grid[peak_index])
    centroid = float(np.trapezoid(grid * positive, grid) / area)
    second_moment = float(np.trapezoid((grid - centroid) ** 2 * positive, grid) / area)
    sigma_line_angstrom = float(np.sqrt(max(second_moment, 0.0)))
    half_maximum = 0.5 * float(positive[peak_index])
    above_half = positive >= half_maximum
    starts = np.flatnonzero(above_half & np.concatenate(([True], ~above_half[:-1])))
    stops = np.flatnonzero(above_half & np.concatenate((~above_half[1:], [True])))
    topology_count = int(starts.size)
    left_crossing = np.nan
    right_crossing = np.nan
    if topology_count == 1 and starts[0] > 0 and (stops[0] < grid.size - 1):
        left_index = int(starts[0])
        right_index = int(stops[0])
        left_crossing = float(np.interp(half_maximum, [positive[left_index - 1], positive[left_index]], [grid[left_index - 1], grid[left_index]]))
        right_crossing = float(np.interp(half_maximum, [positive[right_index + 1], positive[right_index]], [grid[right_index + 1], grid[right_index]]))
    fwhm_angstrom = float(right_crossing - left_crossing) if np.isfinite(left_crossing) and np.isfinite(right_crossing) else np.nan
    velocity = C_KMS * (grid - float(reference_angstrom)) / float(reference_angstrom)
    increments = 0.5 * (positive[1:] + positive[:-1]) * np.diff(grid)
    cumulative = np.concatenate(([0.0], np.cumsum(increments))) / area
    v05 = float(np.interp(0.05, cumulative, velocity))
    v50 = float(np.interp(0.5, cumulative, velocity))
    v95 = float(np.interp(0.95, cumulative, velocity))
    local_peak_indices, _ = find_peaks(positive)
    competing_peaks = [int(index) for index in local_peak_indices if index != peak_index and positive[index] >= COMPARABLE_PEAK_RELATIVE_HEIGHT * positive[peak_index] and (abs(velocity[index] - velocity[peak_index]) >= COMPARABLE_PEAK_MIN_SEPARATION_KMS)]
    return {'lambda_peak_rest_initial_angstrom': peak, 'lambda_centroid_rest_initial_angstrom': centroid, 'velocity_peak_initial_frame_kms': C_KMS * (peak - reference_angstrom) / reference_angstrom, 'velocity_centroid_initial_frame_kms': C_KMS * (centroid - reference_angstrom) / reference_angstrom, 'fwhm_observed_kms': C_KMS * fwhm_angstrom / reference_angstrom if np.isfinite(fwhm_angstrom) else np.nan, 'sigma_line_observed_kms': C_KMS * sigma_line_angstrom / reference_angstrom, 'v05_kms': v05, 'v50_kms': v50, 'v95_kms': v95, 'halfmax_topology_count': topology_count, 'peak_ambiguous': bool(competing_peaks), 'fwhm_ambiguous': bool(topology_count != 1 or not np.isfinite(fwhm_angstrom)), 'profile_area_in_backend_units_angstrom': area}

def adaptive_measure(model_function: Callable[[np.ndarray], np.ndarray], measurement_window: tuple[float, float], reference_angstrom: float) -> tuple[dict[str, object], dict[str, object], np.ndarray, np.ndarray]:
    point_count = INITIAL_GRID_POINTS
    previous: dict[str, object] | None = None
    stable_steps = 0
    convergence_history: list[dict[str, float]] = []
    converged = False
    for refinement in range(MAXIMUM_REFINEMENTS + 1):
        grid = np.linspace(float(measurement_window[0]), float(measurement_window[1]), point_count)
        profile = np.asarray(model_function(grid), dtype=float)
        current = profile_observables(grid, profile, reference_angstrom)
        if previous is not None:
            changes = {'peak_kms': abs(float(current['velocity_peak_initial_frame_kms']) - float(previous['velocity_peak_initial_frame_kms'])), 'centroid_kms': abs(float(current['velocity_centroid_initial_frame_kms']) - float(previous['velocity_centroid_initial_frame_kms'])), 'sigma_line_kms': abs(float(current['sigma_line_observed_kms']) - float(previous['sigma_line_observed_kms'])), 'fwhm_kms': abs(float(current['fwhm_observed_kms']) - float(previous['fwhm_observed_kms'])) if np.isfinite(float(current['fwhm_observed_kms'])) and np.isfinite(float(previous['fwhm_observed_kms'])) else np.inf}
            convergence_history.append(changes)
            stable_now = all((value < VELOCITY_TOLERANCE_KMS for value in changes.values()))
            stable_steps = stable_steps + 1 if stable_now else 0
            converged = stable_steps >= REQUIRED_CONSECUTIVE_STABLE_STEPS
        previous = current
        if converged or refinement == MAXIMUM_REFINEMENTS:
            break
        point_count = 2 * (point_count - 1) + 1
        if point_count > MAXIMUM_GRID_POINTS:
            raise RuntimeError('COMMON_GRID_MAXIMUM_POINTS_EXCEEDED')
    audit = {'initial_grid_points': INITIAL_GRID_POINTS, 'final_grid_points': int(point_count), 'number_of_refinements': len(convergence_history), 'converged': bool(converged), 'velocity_tolerance_kms': VELOCITY_TOLERANCE_KMS, 'required_consecutive_stable_steps': REQUIRED_CONSECUTIVE_STABLE_STEPS, 'convergence_history': convergence_history}
    return (current, audit, grid, profile)
