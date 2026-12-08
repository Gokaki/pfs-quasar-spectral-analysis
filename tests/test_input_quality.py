"""Input diagnostics on bounded constructed arrays."""
import json
import unittest

import numpy as np

from pfs_methods.spectral_input import _real_numeric_array, prepare_pixels


class InputQualityTests(unittest.TestCase):
    def test_overlapping_causes_and_original_row_correspondence(self):
        result = prepare_pixels(
            [500, np.nan, -1, 501, 502, 503, 504],
            [10, 10, np.nan, np.inf, -3, 0, 1],
            [4, 0, -1, 4, np.nan, 1, 4],
            np.array([0, 0, 0, 0, 2, 4, 0], dtype=np.uint8), 2,
        )
        np.testing.assert_array_equal(
            result["input_valid_mask_all"], [True, False, False, False, False, True, True])
        np.testing.assert_array_equal(result["wavelength_obs_A"], [5000, 5030, 5040])
        self.assertEqual(result["flux_obs_scaled"][1], 0)
        self.assertEqual(result["input_quality"], {
            "input_count": 7, "retained_count": 3, "rejected_count": 4,
            "has_retained_pixels": True,
            "rejection_counts": {
                "nonfinite_wavelength": 1, "nonpositive_wavelength": 1,
                "nonfinite_flux": 2, "nonfinite_variance": 1,
                "nonpositive_variance": 2, "rejected_mask_bits": 1,
            },
            "retained_wavelength_order": "increasing",
        })
        json.dumps(result["input_quality"], allow_nan=False)

    def test_original_formula_and_negative_flux_are_preserved(self):
        wave = np.array([504, 500, 502, 501.])
        flux = np.array([-10, 0, 20, 30.])
        variance = np.array([4, 9, 16, 25.])
        masks = np.array([4, 0, 2, 0], dtype=np.uint32)
        originals = [item.copy() for item in (wave, flux, variance, masks)]
        result = prepare_pixels(wave, flux, variance, masks, 2)
        selector = np.array([(int(mask) & 2) == 0 for mask in masks])
        expected_wave = wave[selector] * 10.0
        expected_flux = flux[selector] * 1e-32 * 2.99792458e18 / expected_wave**2 / 1e-17
        expected_sigma = np.sqrt(variance[selector]) * 1e-32 * 2.99792458e18 / expected_wave**2 / 1e-17
        np.testing.assert_array_equal(result["wavelength_obs_A"], expected_wave)
        np.testing.assert_array_equal(result["flux_obs_scaled"], expected_flux)
        np.testing.assert_array_equal(result["sigma_obs_scaled"], expected_sigma)
        self.assertLess(result["flux_obs_scaled"][0], 0)
        self.assertEqual(result["input_quality"]["retained_wavelength_order"], "nonmonotonic")
        for before, after in zip(originals, (wave, flux, variance, masks)):
            np.testing.assert_array_equal(before, after)

    def test_empty_and_all_excluded_inputs_return_empty_arrays(self):
        cases = [([], [], [], [], 0),
                 ([], [], [], np.array([], dtype=np.uint32), 2),
                 ([500, 501], [1, 1], [1, 1], np.array([2, 2]), 2)]
        for args in cases:
            with self.subTest(input_count=len(args[0])):
                result = prepare_pixels(*args)
                self.assertFalse(result["input_quality"]["has_retained_pixels"])
                self.assertEqual(result["input_quality"]["retained_count"], 0)
                self.assertEqual(result["input_quality"]["retained_wavelength_order"], "empty")
                for name in ("wavelength_obs_A", "flux_obs_scaled", "sigma_obs_scaled"):
                    self.assertEqual(result[name].shape, (0,))
                self.assertEqual(result["input_valid_mask_all"].shape, (len(args[0]),))

    def test_order_is_reported_without_sorting(self):
        cases = [([], "empty"), ([500], "single"), ([500, 501], "increasing"),
                 ([501, 500], "decreasing"), ([500, 500], "nonmonotonic"),
                 ([502, 500, 501], "nonmonotonic")]
        for wave, order in cases:
            with self.subTest(wave=wave):
                size = len(wave)
                result = prepare_pixels(wave, np.ones(size), np.ones(size),
                                        np.zeros(size, dtype=np.uint32), 0)
                self.assertEqual(result["input_quality"]["retained_wavelength_order"], order)
                np.testing.assert_array_equal(result["wavelength_obs_A"], np.asarray(wave) * 10)
        selected = prepare_pixels([503, 500, 502], [1, 1, 1], [1, 1, 1],
                                  np.array([2, 0, 0]), 2)
        self.assertEqual(selected["input_quality"]["retained_wavelength_order"], "increasing")

    def test_mask_width_matches_python_integer_semantics(self):
        for dtype in (np.int8, np.uint8, np.int16, np.uint16,
                      np.int32, np.uint32, np.int64, np.uint64, ">u2", ">i2", ">u8"):
            maximum = int(np.iinfo(dtype).max)
            masks = np.array([0, 1, maximum], dtype=dtype)
            for rejected in (0, 1, 2, maximum, maximum + 1, 2**100 + 3):
                with self.subTest(dtype=str(dtype), rejected=rejected):
                    result = prepare_pixels([500, 501, 502], [1, 1, 1], [1, 1, 1],
                                            masks, rejected)
                    expected = [(int(value) & rejected) == 0 for value in masks]
                    np.testing.assert_array_equal(result["input_valid_mask_all"], expected)
        result = prepare_pixels([500], [1], [1], np.array([2**63], dtype=np.uint64), 2**63)
        self.assertFalse(result["input_valid_mask_all"][0])

    def test_shape_errors_identify_the_field(self):
        cases = [(0, [[500, 501]], "wavelength_nm"),
                 (1, 1, "flux_njy"), (1, [1], "flux_njy"),
                 (2, [[1, 1]], "variance_njy2"),
                 (3, [[0, 0]], "bitmask"), (3, [0], "bitmask")]
        for index, value, name in cases:
            args = [[500, 501], [1, 1], [1, 1], np.array([0, 0]), 0]
            args[index] = value
            with self.subTest(field=name, value=value), self.assertRaisesRegex(ValueError, name):
                prepare_pixels(*args)
        with self.assertRaisesRegex(ValueError, "flux_njy"):
            prepare_pixels([500, 501], [[1], [2, 3]], [1, 1], [0, 0], 0)

    def test_measurements_require_real_numeric_dtypes(self):
        invalid = [np.array([True, False]), np.array([1 + 0j, 2 + 0j]),
                   np.array(["500", "501"]), np.array([500, 501], dtype=object),
                   np.array(["2026-01-01", "2026-01-02"], dtype="datetime64[D]"),
                   np.array([1, 2], dtype="timedelta64[D]")]
        for index, name in enumerate(("wavelength_nm", "flux_njy", "variance_njy2")):
            for value in invalid:
                args = [[500, 501], [1, 1], [1, 1], np.array([0, 0]), 0]
                args[index] = value
                with self.subTest(field=name, dtype=str(value.dtype)):
                    with self.assertRaisesRegex(ValueError, name):
                        prepare_pixels(*args)

    def test_mask_and_rejection_arguments_have_separate_errors(self):
        for mask in (np.array([0., 0.]), np.array([False, False]), np.array([-1, 0]),
                     np.array([1, 2], dtype="timedelta64[D]")):
            with self.subTest(mask_dtype=str(mask.dtype)), self.assertRaisesRegex(ValueError, "bitmask"):
                prepare_pixels([500, 501], [1, 1], [1, 1], mask, 0)
        for rejected in (-1, 1.0, True, np.bool_(False), "1"):
            with self.subTest(rejected=rejected), self.assertRaisesRegex(ValueError, "rejected_bits"):
                prepare_pixels([500], [1], [1], np.array([0]), rejected)

    def test_active_masks_require_explicit_exclusions(self):
        for index, name in enumerate(("wavelength_nm", "flux_njy", "variance_njy2", "bitmask")):
            args = [[500, 501], [1, 1], [1, 1], np.array([0, 0]), 0]
            args[index] = np.ma.array(args[index], mask=[False, True])
            with self.subTest(field=name), self.assertRaisesRegex(ValueError, name + ".*masked"):
                prepare_pixels(*args)
        result = prepare_pixels([500, 501], np.ma.array([1, 2], mask=False),
                                [1, 1], np.array([0, 0]), 0)
        self.assertEqual(result["input_quality"]["retained_count"], 2)

    def test_unit_metadata_is_checked_before_array_conversion(self):
        class UnitArray:
            unit = "nm"

            def __array__(self, *args, **kwargs):
                raise AssertionError("Unit-bearing input was converted")

        class UnitsArray(UnitArray):
            unit = None
            units = "nm"

        for value in (UnitArray(), UnitsArray()):
            with self.subTest(type=type(value).__name__):
                with self.assertRaisesRegex(ValueError, "wavelength_nm.*units"):
                    _real_numeric_array(value, "wavelength_nm")

    def test_shared_helper_keeps_nonfinite_values_for_the_caller(self):
        values = _real_numeric_array([1, np.nan, np.inf], "flux_njy")
        self.assertEqual(values.dtype, np.dtype(float))
        self.assertEqual(values.shape, (3,))
        self.assertTrue(np.isnan(values[1]))
        self.assertTrue(np.isposinf(values[2]))

    def test_conversion_failures_do_not_return_infinite_or_zero_errors(self):
        error_settings = np.geterr()
        for wavelength in (1e308, 1e-200, 1e160):
            with self.subTest(wavelength=wavelength):
                wave = np.array([wavelength])
                with self.assertRaisesRegex(ValueError, "Unit conversion"):
                    prepare_pixels(wave, [10], [4], np.array([0]), 0)
                self.assertEqual(wave[0], wavelength)
        self.assertEqual(np.geterr(), error_settings)


if __name__ == "__main__":
    unittest.main()
