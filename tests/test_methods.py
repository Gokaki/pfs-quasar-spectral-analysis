"""Known-input tests for the extracted methods; no research spectra are read."""
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from pfs_methods.catalog_geometry import angular_separation_arcsec
from pfs_methods.coordinates import (
    C_KMS, OIII_CORE_MEAN_KMS, pair_velocity, redshift_from_observed,
    relativistic_velocity, systemic_proxy_redshift, oiii_observed_wavelength,
)
from pfs_methods.fitting import broad_profile, fit_and_measure
from pfs_methods.profiles import adaptive_measure, profile_observables
from pfs_methods.sky_selection import sky_mask
from pfs_methods.spectral_input import prepare_pixels, fnu_njy_to_flambda


class ProfileTests(unittest.TestCase):
    def test_gaussian_known_width_and_center(self):
        wave = np.linspace(2750, 2850, 20001)
        sigma_a, center = 3.0, 2800.0
        obs = profile_observables(wave, np.exp(-0.5*((wave-center)/sigma_a)**2), center)
        self.assertAlmostEqual(obs["lambda_peak_rest_initial_angstrom"], center)
        self.assertAlmostEqual(obs["lambda_centroid_rest_initial_angstrom"], center, places=6)
        self.assertAlmostEqual(obs["fwhm_observed_kms"], 2*np.sqrt(2*np.log(2))*sigma_a/center*C_KMS, delta=0.01)
        self.assertAlmostEqual(obs["sigma_line_observed_kms"], sigma_a/center*C_KMS, delta=0.01)

    def test_disjoint_halfmax_and_comparable_peaks_are_flagged(self):
        wave = np.linspace(2750, 2850, 20001)
        profile = np.exp(-0.5*((wave-2790)/1.5)**2) + np.exp(-0.5*((wave-2810)/1.5)**2)
        obs = profile_observables(wave, profile, 2800)
        self.assertTrue(obs["peak_ambiguous"])
        self.assertTrue(obs["fwhm_ambiguous"])
        self.assertTrue(np.isnan(obs["fwhm_observed_kms"]))

    def test_boundary_crossing_is_not_a_finite_fwhm(self):
        wave = np.linspace(2800, 2810, 1001)
        obs = profile_observables(wave, np.exp(-0.5*((wave-2801)/3)**2), 2800)
        self.assertTrue(obs["fwhm_ambiguous"])

    def test_refinement_and_broad_component_membership(self):
        params = {"MgII_br1_1_scale": 2.0, "MgII_br1_1_centerwave": np.log(2799.1),
                  "MgII_br1_1_sigma": 0.002, "MgII_na_1_scale": 1000.0,
                  "MgII_na_1_centerwave": np.log(2805), "MgII_na_1_sigma": 0.0001}
        model, members = broad_profile(params, ("MgII_br1",))
        self.assertEqual(members, ("MgII_br1_1",))
        obs, audit, _, _ = adaptive_measure(model, (2700, 2900), 2798.75)
        self.assertTrue(audit["converged"])
        self.assertAlmostEqual(obs["lambda_peak_rest_initial_angstrom"], 2799.1, delta=0.01)

    def test_invalid_profile_and_missing_component_fail(self):
        with self.assertRaises(ValueError):
            profile_observables(np.array([1, 1, 2]), np.ones(3), 1)
        with self.assertRaises(ValueError):
            profile_observables(np.arange(3), np.zeros(3), 1)
        with self.assertRaises(ValueError):
            broad_profile({"MgII_br1_1_scale": 1})


class InputAndCoordinateTests(unittest.TestCase):
    def test_variance_mask_and_unit_conversion(self):
        result = prepare_pixels([500, 501, 502, 503, 504], [10]*5, [4, 0, 4, -1, 4],
                                np.array([0, 0, 2, 0, 0]), 2)
        np.testing.assert_array_equal(result["input_valid_mask_all"], [True, False, False, False, True])
        np.testing.assert_allclose(result["wavelength_obs_A"], [5000, 5040])
        np.testing.assert_allclose(result["flux_obs_scaled"]/result["sigma_obs_scaled"], [5, 5])
        self.assertAlmostEqual(float(fnu_njy_to_flambda(5000, 1)), 1e-32*2.99792458e18/5000**2)

    def test_sky_threshold_preserves_original_tie_behavior(self):
        sky = np.arange(100, dtype=float)
        bad, threshold = sky_mask(sky)
        self.assertEqual(int(bad.sum()), 5)
        self.assertEqual(threshold, np.percentile(sky, 95))
        tied, _ = sky_mask(np.ones(20))
        self.assertEqual(int(tied.sum()), 20)

    def test_initial_coordinate_roundtrip_and_proxy_sign(self):
        z_initial, v = 0.9, -150.0
        observed = oiii_observed_wavelength(z_initial, v)
        redshift = redshift_from_observed(observed, 5008.240)
        expected = (1+z_initial)*(1+v/C_KMS)-1
        self.assertAlmostEqual(float(redshift), expected)
        z_sys = 1.1
        z_core = (1+z_sys)*(1+OIII_CORE_MEAN_KMS/C_KMS)-1
        self.assertAlmostEqual(float(systemic_proxy_redshift(z_core)), z_sys)
        z_mgii = (1+z_sys)*(1-200/C_KMS)-1
        self.assertAlmostEqual(float(pair_velocity(z_mgii, z_sys)), -200, places=6)
        self.assertAlmostEqual(float(relativistic_velocity(z_mgii, z_sys)), -200, delta=0.1)

    def test_ra_wrap_pole_and_multiple_candidates(self):
        sep = angular_separation_arcsec(np.array([359.9999]), np.array([0.0]),
                                        np.array([0.0, 359.9998, 180.0]), np.zeros(3))
        np.testing.assert_allclose(sep[0, :2], [0.36, 0.36], atol=1e-5)
        self.assertEqual(int((sep <= 0.5).sum()), 2)
        pole = angular_separation_arcsec(np.array([0.0]), np.array([90.0]),
                                         np.array([180.0]), np.array([90.0]))
        self.assertLess(float(pole[0, 0]), 1e-8)


class BackendInterfaceTests(unittest.TestCase):
    def test_explicit_backend_arguments_and_broad_only_result(self):
        calls = {}

        class FakeBackend:
            def __init__(self, wave, flux, error, z, **kwargs):
                calls.update(wave=wave.copy(), flux=flux.copy(), error=error.copy(), z=z, **kwargs)

            def Fit(self, **kwargs):
                calls["fit_arguments"] = kwargs
                self.line_result_name = ["MgII_br1_1_scale", "MgII_br1_1_centerwave", "MgII_br1_1_sigma"]
                self.line_result = [1.0, np.log(2799), 0.003]

        fixture = Path(__file__).parent / "fixtures" / "parameter_file_placeholder.txt"
        config = {"parameter_file": str(fixture), "fit_range_A": [1970, 3400],
                  "science_window_A": [2700, 2900], "reference_A": 2798.75,
                  "science_prefixes": ["MgII_br1"], "fit_arguments": {"Fe_uv_op": True, "poly": False, "BC": False}}
        pixels = {"wavelength_obs_A": np.array([5000., 5500., 6000.]),
                  "flux_obs_scaled": np.ones(3), "sigma_obs_scaled": np.ones(3)*0.1}
        result = fit_and_measure(pixels, 1.0, config, backend_factory=FakeBackend)
        np.testing.assert_array_equal(calls["wave"], pixels["wavelength_obs_A"])
        self.assertEqual(calls["fit_arguments"]["epsilon_jitter"], 0)
        self.assertEqual(calls["fit_arguments"]["param_file_name"], fixture.name)
        self.assertEqual(result["component_membership"], ("MgII_br1_1",))
        self.assertTrue(result["grid_convergence"]["converged"])


if __name__ == "__main__":
    unittest.main()
