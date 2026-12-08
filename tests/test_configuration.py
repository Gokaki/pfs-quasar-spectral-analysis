"""Configuration errors fail before backend work or output creation."""
import copy
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from pfs_methods.configuration import ConfigurationError, load_example_configuration, validate_example_configuration
from pfs_methods.fitting import broad_profile, fit_and_measure

ROOT = Path(__file__).resolve().parents[1]


class ConfigurationTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads((ROOT / "examples/methods_config.json").read_text())

    def test_invalid_settings_name_the_field(self):
        cases = [("reference_A", True), ("reference_A", float("inf")),
                 ("measurement_window_A", [3000, 2800]), ("seed", -1),
                 ("narrow_sigma_log_lambda", -0.01)]
        for field, value in cases:
            with self.subTest(field=field):
                config = {**self.config, field: value}
                with self.assertRaisesRegex(ConfigurationError, field):
                    validate_example_configuration(config)
        with self.assertRaisesRegex(ConfigurationError, "did you mean 'reference_A'"):
            validate_example_configuration({**self.config, "referene_A": 2})
        config = copy.deepcopy(self.config)
        config["broad_components"][0]["sigma_log_lambda"] = 0
        with self.assertRaisesRegex(ConfigurationError, "sigma_log_lambda"):
            validate_example_configuration(config)

    def test_json_rejects_duplicate_keys_and_nonfinite_constants(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "config.json"
            for text, message in [(' {"seed": 0, "seed": 1}', "Duplicate JSON field"),
                                  ('{"seed": NaN}', "finite JSON number")]:
                path.write_text(text)
                with self.assertRaisesRegex(ConfigurationError, message):
                    load_example_configuration(path)

    def test_complex_fitted_parameters_are_not_truncated_to_real(self):
        parameters = {"MgII_br1_1_scale": np.complex128(1 + 2j),
                      "MgII_br1_1_centerwave": np.log(2800),
                      "MgII_br1_1_sigma": 0.01}
        with self.assertRaisesRegex(ValueError, "Complex values"):
            broad_profile(parameters, ("MgII_br1",))

    def test_preflight_never_calls_backend_on_bad_inputs(self):
        calls = []
        def backend(*args, **kwargs):
            calls.append(args)
            raise AssertionError("backend must not be constructed")
        config = {"parameter_file": ROOT / "tests/fixtures/parameter_file_placeholder.txt",
                  "fit_range_A": [1970, 3400], "science_window_A": [2700, 2900],
                  "reference_A": 2798.75, "science_prefixes": ["MgII_br1"], "fit_arguments": {}}
        pixels = {"wavelength_obs_A": np.array([5000., 5500., 6000.]),
                  "flux_obs_scaled": np.ones(3), "sigma_obs_scaled": np.ones(3)}
        cases = [({**config, "fit_arguments": {"epsilon_jitter": 0}}, pixels, "reserved"),
                 ({**config, "science_prefixes": []}, pixels, "science_prefixes"),
                 (config, {**pixels, "wavelength_obs_A": pixels["wavelength_obs_A"][::-1]}, "strictly increasing"),
                 (config, {k: v[:2] for k, v in pixels.items()}, "at least 3"),
                 (config, {**pixels, "flux_obs_scaled": np.ones(3, dtype=complex)}, "dtype")]
        for settings, arrays, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    fit_and_measure(arrays, 1., settings, backend_factory=backend)
        self.assertEqual(calls, [])
