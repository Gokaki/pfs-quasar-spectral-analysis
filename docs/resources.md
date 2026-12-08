# Profile measurement budgets

Use `grid_plan` to inspect the wavelength grids and maximum total samples before
evaluating a model. Pass the same options to `adaptive_measure` to apply that
budget.

```python
import numpy as np
from pfs_methods.profiles import adaptive_measure, grid_plan

limits = {"max_evaluated_points": 6002}
print(grid_plan(**limits))

def model(wavelength):
    return np.exp(-0.5 * ((wavelength - 2800.0) / 3.0)**2)

observables, audit, wavelength, profile = adaptive_measure(
    model, (2700.0, 2900.0), 2800.0, **limits
)
print(audit["termination_reason"], audit["converged"])
print(audit["evaluated_grid_points"], audit["evaluated_points"])
```

This example evaluates grids of 2,001 and 4,001 points, for 6,002 samples in
total. It returns the complete 4,001-point result with `converged=False` and
`termination_reason="max_evaluated_points"`. With the default limits, this
Gaussian reaches consecutive stability at the next, 8,001-point grid.

## Choose the limits

All options are keyword-only. The initial grid contains 2,001 points, and each
refinement bisects its intervals: `next_points = 2 * (points - 1) + 1`.

| Option | Default | Accepted values |
| --- | --- | --- |
| `max_grid_points` | 128001 | Integer from 2001 to 128001; bounds the largest single grid |
| `max_refinements` | 6 | Integer from 0 to 6; excludes the initial grid |
| `max_evaluated_points` | `None` | `None` or an integer of at least 2001; bounds samples summed across model calls |

Use integers for the limits; floats and booleans raise `ValueError`. A limit
between refinement levels ends at the last permitted grid. For example,
`max_grid_points=5000` permits 2,001 and 4,001 points.

Each model call evaluates every point in its grid. Wavelengths repeated at a
finer level count again. The complete default sequence contains
`[2001, 4001, 8001, 16001, 32001, 64001, 128001]`, for at most 254,007 samples.
Actual evaluation ends early when the stability rule is met.

The rule compares changes in peak velocity, centroid velocity, FWHM and line
dispersion. Every change must be strictly below 1 km/s for two consecutive
refinements. The earliest opportunity is the 8,001-point grid, after 14,003
samples. `grid_plan(**limits)["can_meet_stability_rule"]` reports whether the selected
budget permits enough comparisons.

The point limits cover samples supplied to `model_function`. Set limits for an
external fitting backend through its own configuration.

## Read the result

`adaptive_measure` returns the last measurements, the audit, the wavelength
grid and the model profile. Inspect these audit fields:

| Field | Meaning |
| --- | --- |
| `converged` | Whether the retained numerical stability rule was met |
| `termination_reason` | `converged`, `max_refinements`, `max_grid_points` or `max_evaluated_points` |
| `evaluated_grid_points` | Actual grid size for each completed model evaluation |
| `evaluated_points` | Sum of those grid sizes |
| `model_evaluations` | Number of calls to the model |
| `consecutive_stable_steps` | Stable comparisons immediately before stopping |
| `limits` | Validated resource options used for this call |
| `convergence_history` | Changes in the measured velocity quantities at each refinement |

A resource stop returns the last result with `converged=False`. When several
limits prevent further work, the reported reason follows this order:
`max_refinements`, `max_grid_points`, then `max_evaluated_points`. Actual
convergence takes precedence over these reasons.

Read numerical stability alongside `peak_ambiguous`, `fwhm_ambiguous` and the
returned profile. A split half-maximum region or a missing crossing leaves the
FWHM undefined (`NaN`) and its convergence change infinite. Inspect the selected
emission components and measurement window when these flags appear. The
[measurement definitions](methods.md#peak-widths-and-numerical-checks) describe
the finite-window observables.

## Correct invalid inputs

Supply finite positive window bounds in increasing order and a finite positive
reference wavelength, all in Angstrom. The wavelength and profile values must be
real. The model must return a finite
one-dimensional array with one value per grid point. If the window is too
narrow to produce distinct floating-point samples, check its units and spacing.

Invalid options fail before the model runs. An invalid later model result also
raises an error; correct that model before repeating the measurement.

## Command results

`examples.run_methods` exits with status 0 after a converged calculation or a
successful dry run. Status 3 means that files were saved but the stability rule
was unmet; inspect `termination_reason`, the window and ambiguity flags. Status
2 indicates invalid input or configuration, or an existing output directory. Status 1
indicates a file or dependency error. A file-writing error can leave partial
output; use a new directory after correcting the problem.

`--no-plot` skips loading Matplotlib and omits the PNG. It retains the same
profile tables and measurements. Command-line budget options override the
configuration file, and `result.json` records the effective settings and hash.
