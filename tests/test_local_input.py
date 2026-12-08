"""Local NPZ size checks run before numeric arrays are loaded."""
from io import BytesIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
from pfs_methods.local_input import load_local_pixels


class LocalInputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "pixels.npz"
        self.arrays = {"wavelength_nm": np.array([500., 501., 502., 503.]),
                       "flux_njy": np.array([-1., 2., 3., 4.]),
                       "variance_njy2": np.array([1., 1., 0., 1.]),
                       "bitmask": np.array([0, 2, 0, 0], dtype=np.uint64)}

    def test_roundtrip_keeps_original_row_identity_and_units(self):
        np.savez(self.path, **self.arrays)
        result = load_local_pixels(self.path, 2)
        np.testing.assert_array_equal(result["input_valid_mask_all"], [True, False, False, True])
        np.testing.assert_array_equal(result["wavelength_obs_A"], [5000, 5030])
        self.assertLess(result["flux_obs_scaled"][0], 0)
        self.assertEqual(result["input_quality"]["retained_count"], 2)

    def test_compressed_input_is_limited_before_numpy_load(self):
        np.savez_compressed(self.path, **{k: np.repeat(v, 1000) for k, v in self.arrays.items()})
        self.assertLess(self.path.stat().st_size, 10000)
        with patch("pfs_methods.local_input.np.load", side_effect=AssertionError("loaded too soon")):
            with self.assertRaisesRegex(ValueError, "Uncompressed arrays"):
                load_local_pixels(self.path, 0, max_input_bytes=10000)

    def test_object_dtype_and_extra_arrays_are_rejected(self):
        np.savez(self.path, **{**self.arrays, "flux_njy": np.array([object()], dtype=object)})
        with self.assertRaisesRegex(ValueError, "plain numeric"):
            load_local_pixels(self.path, 0)
        np.savez(self.path, **self.arrays, extra=np.array([0]))
        with self.assertRaisesRegex(ValueError, "exactly"):
            load_local_pixels(self.path, 0)

    def test_header_shape_cannot_request_more_than_stored_bytes(self):
        with zipfile.ZipFile(self.path, "w") as archive:
            for key, array in self.arrays.items():
                source = BytesIO()
                if key == "flux_njy":
                    np.lib.format.write_array_header_1_0(source, {"descr": "<f8", "fortran_order": False, "shape": (10**9,)})
                else:
                    np.save(source, array, allow_pickle=False)
                archive.writestr(key + ".npy", source.getvalue())
        with self.assertRaisesRegex(ValueError, "inconsistent or over-budget"):
            load_local_pixels(self.path, 0)
