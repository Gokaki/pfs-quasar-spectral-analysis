"""Measure constructed line profiles and inspect sky-pixel selection."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys


def json_ready(value, path="", undefined=None):
    """Represent undefined floating-point measurements as JSON null."""
    if undefined is None:
        undefined = []
    if isinstance(value, dict):
        return {k: json_ready(v, f"{path}.{k}".lstrip("."), undefined) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_ready(v, f"{path}[{i}]", undefined) for i, v in enumerate(value)]
    if isinstance(value, float) and not math.isfinite(value):
        undefined.append(path)
        return None
    return value


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--config", type=Path, required=True, help="Local example JSON configuration")
    result.add_argument("--output", type=Path, required=True, help="New output directory")
    result.add_argument("--dry-run", action="store_true", help="Show effective settings and grid sizes before starting")
    result.add_argument("--no-plot", action="store_true", help="Save tables and measurements without loading Matplotlib")
    result.add_argument("--max-grid-points", type=int, help="Largest allowed measurement grid (2001 to 128001)")
    result.add_argument("--max-refinements", type=int, help="Allowed refinements after the initial grid (0 to 6)")
    result.add_argument("--max-evaluated-points", type=int, help="Total point budget across all measurement grids")
    return result


def run(args):
    from pfs_methods.configuration import load_example_configuration, resource_settings, configuration_hash
    from pfs_methods.profiles import grid_plan

    config, source_hash = load_example_configuration(args.config)
    overrides = {name: getattr(args, name) for name in
                 ("max_grid_points", "max_refinements", "max_evaluated_points")
                 if getattr(args, name) is not None}
    config["resources"] = resource_settings({**config["resources"], **overrides})
    if args.output.exists():
        raise ValueError(f"Output already exists: {args.output}. Choose a new directory.")
    plan = grid_plan(**config["resources"])
    if args.dry_run:
        print(json.dumps({"effective_configuration": config, "grid_plan": plan,
                          "output": str(args.output), "plot": not args.no_plot}, indent=2, allow_nan=False))
        return 0

    import numpy as np
    from pfs_methods.fitting import broad_profile
    from pfs_methods.profiles import adaptive_measure, C_KMS
    from pfs_methods.sky_selection import sky_mask

    plt = None
    if not args.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

    reference = config["reference_A"]
    params, prefixes = {}, []
    for index, component in enumerate(config["broad_components"], start=1):
        prefix = f"MgII_br{index}"
        prefixes.append(prefix)
        label = prefix + "_1"
        params[label + "_scale"] = component["scale"]
        params[label + "_centerwave"] = np.log(reference * (1 + component["velocity_kms"] / C_KMS))
        params[label + "_sigma"] = component["sigma_log_lambda"]
    evaluate, membership = broad_profile(params, tuple(prefixes))
    measured, convergence, wave, broad = adaptive_measure(
        evaluate, tuple(config["measurement_window_A"]), reference, **config["resources"])
    narrow = config["narrow_scale"] * np.exp(-0.5 * ((np.log(wave) - np.log(reference)) / config["narrow_sigma_log_lambda"])**2)
    whole = broad + narrow
    whole_peak = float(wave[np.argmax(whole)])
    rng = np.random.default_rng(config["seed"])
    pixel_wave = np.linspace(4975.0, 5035.0, 601)
    core = 6 * np.exp(-0.5 * ((pixel_wave - 5008.240) / 1.5)**2)
    wing = 1.5 * np.exp(-0.5 * ((pixel_wave - 5004.0) / 4.0)**2)
    flux = core + wing + rng.normal(0, 0.1, pixel_wave.size)
    sky = rng.uniform(0, 1, pixel_wave.size)
    excluded, threshold = sky_mask(sky)
    result = {
        "input_kind": "constructed_only", "observed_research_data_used": False,
        "full_fitter_executed": False, "config_sha256": source_hash,
        "effective_configuration": config, "effective_config_sha256": configuration_hash(config),
        "component_membership": membership, "profile_observables": measured,
        "grid_convergence": convergence, "combined_profile_peak_A": whole_peak,
        "sky_percentile": 95.0, "sky_threshold": threshold,
        "pixel_count": int(pixel_wave.size), "excluded_count": int(excluded.sum()),
    }
    undefined = []
    result = json_ready(result, undefined=undefined)
    result["undefined_fields"] = undefined
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    args.output.mkdir(parents=True, exist_ok=False)
    np.savetxt(args.output / "constructed_pixels.csv", np.column_stack([pixel_wave, flux, sky, excluded.astype(int)]),
               delimiter=",", header="initial_rest_wavelength_A,constructed_flux,constructed_sky,excluded", comments="")
    np.savetxt(args.output / "constructed_profile.csv", np.column_stack([wave, broad, narrow, whole]),
               delimiter=",", header="initial_rest_wavelength_A,broad_only,narrow,total", comments="")
    if plt is not None:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
        axes[0].plot(wave, whole, color="0.6", label="Broad + narrow")
        axes[0].plot(wave, broad, color="#0072B2", label="Selected broad components")
        axes[0].axvline(measured["lambda_peak_rest_initial_angstrom"], color="#0072B2", ls="--", label="Broad-profile peak")
        axes[0].axvline(whole_peak, color="0.4", ls=":", label="Combined-profile peak")
        axes[0].set(xlim=tuple(config["measurement_window_A"]), xlabel="Initial-rest wavelength [Angstrom]",
                    ylabel="Constructed profile [arbitrary units]", title="Component selection and profile peak")
        axes[0].legend(fontsize=8)
        axes[1].plot(pixel_wave, core + wing, color="0.5", label="Constructed noiseless profile")
        axes[1].scatter(pixel_wave[~excluded], flux[~excluded], s=6, color="#0072B2", label="Retained pixels")
        axes[1].scatter(pixel_wave[excluded], flux[excluded], marker="x", s=18, color="#D55E00", label="Sky-threshold exclusions")
        axes[1].set(xlabel="Initial-rest wavelength [Angstrom]", ylabel="Constructed flux [arbitrary units]", title="95th-percentile sky selection")
        axes[1].legend(fontsize=8)
        fig.suptitle("Method demonstration on constructed inputs")
        try:
            fig.savefig(args.output / "methods_example.png", dpi=160)
        finally:
            plt.close(fig)
    (args.output / "result.json").write_text(encoded, encoding="utf-8")
    print(json.dumps({"output": str(args.output), "grid_converged": convergence["converged"],
                      "termination_reason": convergence["termination_reason"],
                      "evaluated_points": convergence["evaluated_points"],
                      "broad_peak_A": result["profile_observables"]["lambda_peak_rest_initial_angstrom"],
                      "excluded_pixels": int(excluded.sum())}, allow_nan=False))
    return 0 if convergence["converged"] else 3


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        return run(args)
    except (ValueError, KeyError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    except ImportError as exc:
        print(f"Error: {exc}. Install the packages listed in requirements.txt in this Python environment.", file=sys.stderr)
        return 1
    except OSError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
