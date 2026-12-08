"""Run the public commands on constructed inputs in isolated directories."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class CommandTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.output = Path(self.temp.name) / "result"

    def run_example(self, *options, config=None):
        return subprocess.run([sys.executable, "-m", "examples.run_methods", "--config",
                               str(config or ROOT / "examples/methods_config.json"),
                               "--output", str(self.output), *options], cwd=ROOT, capture_output=True, text=True)

    def test_dry_run_reports_overrides_without_creating_output(self):
        result = self.run_example("--dry-run", "--max-evaluated-points", "6002")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(self.output.exists())
        self.assertEqual(json.loads(result.stdout)["grid_plan"]["possible_grid_points"], [2001, 4001])

    def test_budget_stop_saves_last_result_and_distinct_status(self):
        result = self.run_example("--no-plot", "--max-evaluated-points", "6002")
        self.assertEqual(result.returncode, 3, result.stderr)
        saved = json.loads((self.output / "result.json").read_text())
        self.assertEqual(saved["grid_convergence"]["evaluated_points"], 6002)
        self.assertEqual(saved["grid_convergence"]["termination_reason"], "max_evaluated_points")
        self.assertFalse((self.output / "methods_example.png").exists())

    def test_invalid_configuration_leaves_no_output(self):
        config = Path(self.temp.name) / "bad.json"
        config.write_text('{"referene_A": 2798}')
        result = self.run_example(config=config)
        self.assertEqual(result.returncode, 2)
        self.assertIn("did you mean", result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertFalse(self.output.exists())

    def test_no_plot_runs_with_matplotlib_import_blocked(self):
        script = '''
import builtins, runpy, sys
original_import = builtins.__import__
def checked_import(name, *args, **kwargs):
    if name == "matplotlib" or name.startswith("matplotlib."):
        raise AssertionError("Matplotlib was loaded despite --no-plot")
    return original_import(name, *args, **kwargs)
builtins.__import__ = checked_import
sys.argv = ["examples.run_methods", *sys.argv[1:]]
runpy.run_module("examples.run_methods", run_name="__main__")
'''
        result = subprocess.run([sys.executable, "-c", script, "--config",
                                 str(ROOT / "examples/methods_config.json"),
                                 "--output", str(self.output), "--no-plot",
                                 "--max-refinements", "0"], cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(result.returncode, 3, result.stderr)
        self.assertTrue((self.output / "result.json").is_file())

    def test_undefined_fwhm_is_null_and_identified(self):
        config = json.loads((ROOT / "examples/methods_config.json").read_text())
        config["measurement_window_A"] = [2798, 2800]
        path = Path(self.temp.name) / "truncated.json"
        path.write_text(json.dumps(config))
        result = self.run_example("--no-plot", "--max-refinements", "0", config=path)
        self.assertEqual(result.returncode, 3, result.stderr)
        saved = json.loads((self.output / "result.json").read_text())
        self.assertIsNone(saved["profile_observables"]["fwhm_observed_kms"])
        self.assertIn("profile_observables.fwhm_observed_kms", saved["undefined_fields"])
