"""Finite-window emission-profile measurements retained from research source S1.

Supply selected emission components after nuisance subtraction. Wavelengths are
in Angstrom; velocity fields use the original low-speed convention.
"""
from __future__ import annotations
from collections.abc import Callable
from numbers import Integral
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

def _positive_reference(value: float) -> float:
    message = 'reference_angstrom must be a finite positive wavelength in Angstrom'
    if isinstance(value, (bool, np.bool_)) or np.iscomplexobj(value):
        raise ValueError(message)
    try:
        reference = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(message) from exc
    if not np.isfinite(reference) or reference <= 0.0:
        raise ValueError(message)
    return reference


def _resource_integer(value, name: str, minimum: int, maximum: int | None = None) -> int:
    bounds = f'from {minimum} to {maximum}' if maximum is not None else f'of at least {minimum}'
    message = f'{name} must be an integer {bounds}'
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise ValueError(message)
    result = int(value)
    if result < minimum or (maximum is not None and result > maximum):
        raise ValueError(message)
    return result


def grid_plan(*, max_grid_points: int = MAXIMUM_GRID_POINTS,
              max_refinements: int = MAXIMUM_REFINEMENTS,
              max_evaluated_points: int | None = None) -> dict[str, object]:
    """List the permitted grids before allocating arrays or evaluating a model.

    Each limit may shorten the default sequence. The plan records the maximum
    total samples and whether enough grids remain to test consecutive stability.
    """
    max_grid_points = _resource_integer(max_grid_points, 'max_grid_points', INITIAL_GRID_POINTS, MAXIMUM_GRID_POINTS)
    max_refinements = _resource_integer(max_refinements, 'max_refinements', 0, MAXIMUM_REFINEMENTS)
    if max_evaluated_points is not None:
        max_evaluated_points = _resource_integer(max_evaluated_points, 'max_evaluated_points', INITIAL_GRID_POINTS)
    grids = []
    total = 0
    point_count = INITIAL_GRID_POINTS
    for refinement in range(max_refinements + 1):
        grids.append(point_count)
        total += point_count
        if refinement == max_refinements:
            reason = 'max_refinements'
            break
        next_count = 2 * (point_count - 1) + 1
        if next_count > max_grid_points:
            reason = 'max_grid_points'
            break
        if max_evaluated_points is not None and total + next_count > max_evaluated_points:
            reason = 'max_evaluated_points'
            break
        point_count = next_count
    return {
        'initial_grid_points': INITIAL_GRID_POINTS,
        'possible_grid_points': grids,
        'max_evaluated_points_for_plan': total,
        'can_meet_stability_rule': len(grids) > REQUIRED_CONSECUTIVE_STABLE_STEPS,
        'termination_reason_if_not_converged': reason,
        'limits': {'max_grid_points': max_grid_points, 'max_refinements': max_refinements,
                   'max_evaluated_points': max_evaluated_points},
    }


def profile_observables(wavelength: np.ndarray, profile_input: np.ndarray, reference_angstrom: float) -> dict[str, object]:
    reference_angstrom = _positive_reference(reference_angstrom)
    if np.iscomplexobj(wavelength) or np.iscomplexobj(profile_input):
        raise ValueError('Wavelength and profile arrays must contain real values')
    grid = np.asarray(wavelength, dtype=float)
    profile = np.asarray(profile_input, dtype=float)
    if grid.ndim != 1 or profile.ndim != 1 or grid.size != profile.size or (grid.size < 3):
        raise ValueError('Wavelength and profile arrays must have equal one-dimensional shapes with at least 3 samples')
    if np.any(~np.isfinite(grid)) or np.any(~np.isfinite(profile)):
        raise ValueError('Wavelength and profile arrays must contain finite values')
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError('The wavelength grid must be strictly increasing')
    positive = np.clip(profile, 0.0, None)
    area = float(np.trapezoid(positive, grid))
    if not np.isfinite(area) or area <= 0.0:
        raise ValueError('The integrated profile must be finite and positive after clipping negative samples to zero')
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
    competing_peaks = [
        int(index) for index in local_peak_indices
        if index != peak_index
        and positive[index] >= COMPARABLE_PEAK_RELATIVE_HEIGHT * positive[peak_index]
        and (abs(velocity[index] - velocity[peak_index]) >= COMPARABLE_PEAK_MIN_SEPARATION_KMS)
    ]
    return {
        'lambda_peak_rest_initial_angstrom': peak,
        'lambda_centroid_rest_initial_angstrom': centroid,
        'velocity_peak_initial_frame_kms': C_KMS * (peak - reference_angstrom) / reference_angstrom,
        'velocity_centroid_initial_frame_kms': C_KMS * (centroid - reference_angstrom) / reference_angstrom,
        'fwhm_observed_kms': (
            C_KMS * fwhm_angstrom / reference_angstrom
            if np.isfinite(fwhm_angstrom) else np.nan
        ),
        'sigma_line_observed_kms': C_KMS * sigma_line_angstrom / reference_angstrom,
        'v05_kms': v05,
        'v50_kms': v50,
        'v95_kms': v95,
        'halfmax_topology_count': topology_count,
        'peak_ambiguous': bool(competing_peaks),
        'fwhm_ambiguous': bool(topology_count != 1 or not np.isfinite(fwhm_angstrom)),
        'profile_area_in_backend_units_angstrom': area,
    }

def adaptive_measure(model_function: Callable[[np.ndarray], np.ndarray],
                     measurement_window: tuple[float, float], reference_angstrom: float, *,
                     max_grid_points: int = MAXIMUM_GRID_POINTS,
                     max_refinements: int = MAXIMUM_REFINEMENTS,
                     max_evaluated_points: int | None = None
                     ) -> tuple[dict[str, object], dict[str, object], np.ndarray, np.ndarray]:
    """Refine a profile grid until the retained stability rule or a budget stops it.

    Return the last measurements, audit, wavelength grid and model profile.
    The audit records the stopping reason and the actual number of samples.
    """
    plan = grid_plan(max_grid_points=max_grid_points, max_refinements=max_refinements,
                     max_evaluated_points=max_evaluated_points)
    message = 'measurement_window must contain two finite positive bounds in increasing order'
    if np.iscomplexobj(measurement_window):
        raise ValueError(message)
    try:
        window = np.asarray(measurement_window, dtype=float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(message) from exc
    if window.shape != (2,) or not np.all(np.isfinite(window)) or not 0.0 < window[0] < window[1]:
        raise ValueError(message)
    reference_angstrom = _positive_reference(reference_angstrom)
    if not callable(model_function):
        raise ValueError('model_function must be callable')
    previous: dict[str, object] | None = None
    stable_steps = 0
    convergence_history: list[dict[str, float]] = []
    evaluated_grid_points: list[int] = []
    converged = False
    for point_count in plan['possible_grid_points']:
        grid = np.linspace(float(window[0]), float(window[1]), point_count)
        if np.any(~np.isfinite(grid)) or np.any(np.diff(grid) <= 0.0):
            raise ValueError(f'The measurement window cannot form a strictly increasing {point_count}-point grid; check its units and spacing')
        model_output = model_function(grid)
        if np.iscomplexobj(model_output):
            raise ValueError('model_function must return real profile values')
        profile = np.asarray(model_output, dtype=float)
        current = profile_observables(grid, profile, reference_angstrom)
        evaluated_grid_points.append(point_count)
        if previous is not None:
            changes = {
                'peak_kms': abs(
                    float(current['velocity_peak_initial_frame_kms'])
                    - float(previous['velocity_peak_initial_frame_kms'])
                ),
                'centroid_kms': abs(
                    float(current['velocity_centroid_initial_frame_kms'])
                    - float(previous['velocity_centroid_initial_frame_kms'])
                ),
                'sigma_line_kms': abs(
                    float(current['sigma_line_observed_kms'])
                    - float(previous['sigma_line_observed_kms'])
                ),
                'fwhm_kms': (
                    abs(float(current['fwhm_observed_kms']) - float(previous['fwhm_observed_kms']))
                    if np.isfinite(float(current['fwhm_observed_kms']))
                    and np.isfinite(float(previous['fwhm_observed_kms'])) else np.inf
                ),
            }
            convergence_history.append(changes)
            stable_now = all((value < VELOCITY_TOLERANCE_KMS for value in changes.values()))
            stable_steps = stable_steps + 1 if stable_now else 0
            converged = stable_steps >= REQUIRED_CONSECUTIVE_STABLE_STEPS
        previous = current
        if converged:
            break
    audit = {
        'initial_grid_points': INITIAL_GRID_POINTS,
        'final_grid_points': int(point_count),
        'number_of_refinements': len(convergence_history),
        'converged': bool(converged),
        'velocity_tolerance_kms': VELOCITY_TOLERANCE_KMS,
        'required_consecutive_stable_steps': REQUIRED_CONSECUTIVE_STABLE_STEPS,
        'convergence_history': convergence_history,
        'termination_reason': 'converged' if converged else plan['termination_reason_if_not_converged'],
        'evaluated_grid_points': evaluated_grid_points,
        'evaluated_points': sum(evaluated_grid_points),
        'model_evaluations': len(evaluated_grid_points),
        'consecutive_stable_steps': stable_steps,
        'limits': plan['limits'],
    }
    return (current, audit, grid, profile)
