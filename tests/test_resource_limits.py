"""Check resource stops and numerical rules with constructed profiles."""
import unittest
import warnings
from unittest.mock import Mock, patch

import numpy as np

from pfs_methods.profiles import adaptive_measure, grid_plan, profile_observables


def gaussian(grid):
    return np.exp(-0.5 * ((grid - 2800.0) / 3.0) ** 2)


class ResourceLimitsTests(unittest.TestCase):
    def measure_with_spy(self, **limits):
        sizes = []

        def model(grid):
            sizes.append(grid.size)
            return gaussian(grid)

        result = adaptive_measure(model, (2700.0, 2900.0), 2800.0, **limits)
        return result, sizes

    def test_default_plan_preserves_retained_grid_sequence(self):
        plan = grid_plan()
        self.assertEqual(plan['possible_grid_points'], [2001, 4001, 8001, 16001, 32001, 64001, 128001])
        self.assertEqual(plan['max_evaluated_points_for_plan'], 254007)
        self.assertTrue(plan['can_meet_stability_rule'])
        self.assertEqual(plan['limits'], {
            'max_grid_points': 128001, 'max_refinements': 6,
            'max_evaluated_points': None,
        })

    def test_default_gaussian_stops_after_consecutive_stability(self):
        (observables, audit, grid, profile), sizes = self.measure_with_spy()
        self.assertEqual(sizes, [2001, 4001, 8001])
        self.assertEqual(audit['evaluated_grid_points'], sizes)
        self.assertEqual(audit['evaluated_points'], sum(sizes))
        self.assertEqual(audit['model_evaluations'], len(sizes))
        self.assertEqual(audit['number_of_refinements'], 2)
        self.assertEqual(audit['consecutive_stable_steps'], 2)
        self.assertEqual(audit['termination_reason'], 'converged')
        self.assertTrue(audit['converged'])
        self.assertEqual(grid.size, profile.size)
        self.assertEqual(grid.size, 8001)
        self.assertAlmostEqual(observables['lambda_peak_rest_initial_angstrom'], 2800.0)

    def test_cumulative_budget_is_checked_before_allocating_next_grid(self):
        original_linspace = np.linspace
        with patch('pfs_methods.profiles.np.linspace', wraps=original_linspace) as allocate:
            (_, audit, grid, _), sizes = self.measure_with_spy(max_evaluated_points=6001)
        self.assertEqual([call.args[2] for call in allocate.call_args_list], [2001])
        self.assertEqual(sizes, [2001])
        self.assertEqual(audit['evaluated_points'], 2001)
        self.assertFalse(audit['converged'])
        self.assertEqual(audit['termination_reason'], 'max_evaluated_points')
        self.assertEqual(grid.size, 2001)

    def test_exact_cumulative_budget_returns_complete_last_result(self):
        (observables, audit, grid, profile), sizes = self.measure_with_spy(max_evaluated_points=6002)
        self.assertEqual(sizes, [2001, 4001])
        self.assertEqual(audit['evaluated_points'], 6002)
        self.assertEqual(audit['final_grid_points'], 4001)
        self.assertFalse(audit['converged'])
        self.assertEqual(audit['termination_reason'], 'max_evaluated_points')
        self.assertEqual(profile.size, grid.size)
        self.assertAlmostEqual(observables['lambda_centroid_rest_initial_angstrom'], 2800.0, places=8)

    def test_single_grid_cap_keeps_refinement_formula(self):
        (_, audit, grid, _), sizes = self.measure_with_spy(max_grid_points=5000)
        self.assertEqual(sizes, [2001, 4001])
        self.assertEqual(grid.size, 4001)
        self.assertFalse(audit['converged'])
        self.assertEqual(audit['termination_reason'], 'max_grid_points')

    def test_refinement_cap_preserves_first_grid_and_comparison_count(self):
        for cap, expected in [(0, [2001]), (1, [2001, 4001])]:
            with self.subTest(cap=cap):
                (_, audit, _, _), sizes = self.measure_with_spy(max_refinements=cap)
                self.assertEqual(sizes, expected)
                self.assertEqual(audit['number_of_refinements'], cap)
                self.assertFalse(audit['converged'])
                self.assertEqual(audit['termination_reason'], 'max_refinements')

    def test_actual_convergence_takes_precedence_at_exact_budget(self):
        (_, audit, _, _), sizes = self.measure_with_spy(max_evaluated_points=14003)
        self.assertEqual(sizes, [2001, 4001, 8001])
        self.assertTrue(audit['converged'])
        self.assertEqual(audit['termination_reason'], 'converged')

    def test_plan_reports_insufficient_comparisons_without_running_model(self):
        for limits in [{'max_evaluated_points': 14002}, {'max_grid_points': 8000}, {'max_refinements': 1}]:
            with self.subTest(limits=limits):
                plan = grid_plan(**limits)
                self.assertEqual(plan['possible_grid_points'], [2001, 4001])
                self.assertEqual(plan['max_evaluated_points_for_plan'], 6002)
                self.assertFalse(plan['can_meet_stability_rule'])

    def test_invalid_limits_fail_before_grid_allocation_or_model_call(self):
        bad = [
            ('max_grid_points', 2000), ('max_grid_points', 128002),
            ('max_grid_points', 4001.0), ('max_grid_points', True),
            ('max_grid_points', np.bool_(True)), ('max_grid_points', None),
            ('max_refinements', -1), ('max_refinements', 7),
            ('max_refinements', 2.0), ('max_refinements', False),
            ('max_evaluated_points', 2000), ('max_evaluated_points', -1),
            ('max_evaluated_points', 6002.0), ('max_evaluated_points', True),
            ('max_evaluated_points', np.inf),
        ]
        for key, value in bad:
            with self.subTest(key=key, value=value):
                model = Mock(side_effect=AssertionError('The model must not run'))
                with patch('pfs_methods.profiles.np.linspace', side_effect=AssertionError('No grid may be allocated')) as allocate:
                    with self.assertRaisesRegex(ValueError, key):
                        adaptive_measure(model, (2700.0, 2900.0), 2800.0, **{key: value})
                model.assert_not_called()
                allocate.assert_not_called()

    def test_numpy_integer_limits_are_normalized_to_python_integers(self):
        plan = grid_plan(max_grid_points=np.int64(8001), max_refinements=np.int32(2),
                         max_evaluated_points=np.uint64(14003))
        self.assertEqual(plan['possible_grid_points'], [2001, 4001, 8001])
        self.assertTrue(all(type(value) is int for value in plan['limits'].values()))

    def test_window_and_reference_fail_before_model_evaluation(self):
        cases = [((2900, 2700), 2800), ((2700, 2700), 2800),
                 ((-1, 2), 1), ((2700, np.inf), 2800),
                 ((2700,), 2800), ((2700, 2900), 0),
                 ((2700, 2900), -1), ((2700, 2900), np.nan)]
        for window, reference in cases:
            with self.subTest(window=window, reference=reference):
                model = Mock()
                with patch('pfs_methods.profiles.np.linspace', side_effect=AssertionError('No grid may be allocated')) as allocate:
                    with self.assertRaises(ValueError):
                        adaptive_measure(model, window, reference)
                model.assert_not_called()
                allocate.assert_not_called()

    def test_unrepresentable_float_grid_fails_before_model_call(self):
        model = Mock()
        with self.assertRaisesRegex(ValueError, 'strictly increasing'):
            adaptive_measure(model, (1e16, 1e16 + 2), 1e16)
        model.assert_not_called()

    def test_direct_measurement_requires_positive_finite_reference(self):
        for reference in [0, -1, np.nan, np.inf, True, complex(2800, 1), np.complex128(2800 + 1j)]:
            with self.subTest(reference=reference):
                with self.assertRaisesRegex(ValueError, 'reference_angstrom.*finite positive'):
                    profile_observables(np.array([1., 2., 3.]), np.ones(3), reference)

    def test_complex_reference_fails_before_model_evaluation(self):
        model = Mock()
        with self.assertRaisesRegex(ValueError, 'reference_angstrom'):
            adaptive_measure(model, (2700., 2900.), np.complex128(2800. + 1j))
        model.assert_not_called()

    def test_complex_wavelength_or_profile_cannot_return_measurements(self):
        real_grid = np.array([1., 2., 3.])
        real_profile = np.array([0., 1., 0.])
        for grid, profile in [(real_grid.astype(complex) + 1j, real_profile),
                              (real_grid, real_profile.astype(complex) + 1j)]:
            with self.subTest(grid_dtype=grid.dtype, profile_dtype=profile.dtype):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    with self.assertRaisesRegex(ValueError, 'real values'):
                        profile_observables(grid, profile, 2.)
                self.assertEqual(caught, [])

    def test_complex_model_output_is_rejected_before_float_conversion(self):
        sizes = []

        def model(grid):
            sizes.append(grid.size)
            return gaussian(grid).astype(complex) + 1j

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            with self.assertRaisesRegex(ValueError, 'model_function.*real profile'):
                adaptive_measure(model, (2700., 2900.), 2800.)
        self.assertEqual(sizes, [2001])
        self.assertEqual(caught, [])

    def test_model_failure_is_not_reported_as_a_resource_stop(self):
        sizes = []

        def model(grid):
            sizes.append(grid.size)
            return gaussian(grid) if len(sizes) == 1 else np.full_like(grid, np.nan)

        with self.assertRaisesRegex(ValueError, 'finite'):
            adaptive_measure(model, (2700., 2900.), 2800., max_evaluated_points=6002)
        self.assertEqual(sizes, [2001, 4001])

    def test_undefined_fwhm_preserves_ambiguity_and_nonconvergence(self):
        def edge_profile(grid):
            return np.exp(-0.5 * ((grid - 2701.) / 3.) ** 2)

        observables, audit, _, _ = adaptive_measure(edge_profile, (2700., 2900.), 2800., max_refinements=2)
        self.assertTrue(observables['fwhm_ambiguous'])
        self.assertTrue(np.isnan(observables['fwhm_observed_kms']))
        self.assertFalse(audit['converged'])
        self.assertTrue(all(np.isinf(step['fwhm_kms']) for step in audit['convergence_history']))

    def test_exact_tolerance_resets_consecutive_stability(self):
        measurements = []
        for peak in [0., 0.5, 1.5, 1.5, 1.5]:
            measurements.append({'velocity_peak_initial_frame_kms': peak,
                                 'velocity_centroid_initial_frame_kms': 0.,
                                 'sigma_line_observed_kms': 1., 'fwhm_observed_kms': 2.})
        with patch('pfs_methods.profiles.profile_observables', side_effect=measurements):
            _, audit, _, _ = adaptive_measure(np.ones_like, (2700., 2900.), 2800.)
        self.assertEqual(audit['evaluated_grid_points'], [2001, 4001, 8001, 16001, 32001])
        self.assertEqual([step['peak_kms'] for step in audit['convergence_history']], [0.5, 1., 0., 0.])
        self.assertTrue(audit['converged'])
        self.assertEqual(audit['consecutive_stable_steps'], 2)


if __name__ == '__main__':
    unittest.main()
