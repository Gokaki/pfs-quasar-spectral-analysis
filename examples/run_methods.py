"""Run extracted methods on constructed inputs and save an inspectable example."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pfs_methods.fitting import broad_profile
from pfs_methods.profiles import adaptive_measure, C_KMS
from pfs_methods.sky_selection import sky_mask


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    output = args.output
    output.mkdir(parents=True, exist_ok=False)
    reference = float(config["reference_A"])
    params = {}
    prefixes = []
    for index, component in enumerate(config["broad_components"], start=1):
        prefix = f"MgII_br{index}"
        prefixes.append(prefix)
        label = prefix + "_1"
        params[label + "_scale"] = float(component["scale"])
        params[label + "_centerwave"] = np.log(reference*(1 + component["velocity_kms"]/C_KMS))
        params[label + "_sigma"] = float(component["sigma_log_lambda"])
    evaluate, membership = broad_profile(params, tuple(prefixes))
    measured, convergence, wave, broad = adaptive_measure(
        evaluate, tuple(config["measurement_window_A"]), reference)
    narrow = config["narrow_scale"] * np.exp(-0.5*((np.log(wave)-np.log(reference))/config["narrow_sigma_log_lambda"])**2)
    whole = broad + narrow
    whole_peak = float(wave[np.argmax(whole)])
    rng = np.random.default_rng(config["seed"])
    pixel_wave = np.linspace(4975.0, 5035.0, 601)
    core = 6*np.exp(-0.5*((pixel_wave-5008.240)/1.5)**2)
    wing = 1.5*np.exp(-0.5*((pixel_wave-5004.0)/4.0)**2)
    flux = core + wing + rng.normal(0, 0.1, pixel_wave.size)
    sky = rng.uniform(0, 1, pixel_wave.size)
    excluded, threshold = sky_mask(sky)
    np.savetxt(output / "constructed_pixels.csv", np.column_stack([pixel_wave, flux, sky, excluded.astype(int)]),
               delimiter=",", header="initial_rest_wavelength_A,constructed_flux,constructed_sky,excluded", comments="")
    np.savetxt(output / "constructed_profile.csv", np.column_stack([wave, broad, narrow, whole]),
               delimiter=",", header="initial_rest_wavelength_A,broad_only,narrow,total", comments="")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    axes[0].plot(wave, whole, color="0.6", label="Broad + narrow")
    axes[0].plot(wave, broad, color="#0072B2", label="Broad-only science profile")
    axes[0].axvline(measured["lambda_peak_rest_initial_angstrom"], color="#0072B2", ls="--", label="Broad-only peak")
    axes[0].axvline(whole_peak, color="0.4", ls=":", label="Combined-profile peak")
    axes[0].set(xlim=(2770, 2830), xlabel="Initial-rest wavelength [Angstrom]", ylabel="Constructed profile [arbitrary units]",
                title="Constructed Mg II component example")
    axes[0].legend(fontsize=8)
    axes[1].plot(pixel_wave, core+wing, color="0.5", label="Constructed noiseless profile")
    axes[1].scatter(pixel_wave[~excluded], flux[~excluded], s=6, color="#0072B2", label="Retained pixels")
    axes[1].scatter(pixel_wave[excluded], flux[excluded], marker="x", s=18, color="#D55E00", label="Sky-threshold exclusions")
    axes[1].set(xlabel="Initial-rest wavelength [Angstrom]", ylabel="Constructed flux [arbitrary units]",
                title="95th-percentile selection only; no refit")
    axes[1].legend(fontsize=8)
    fig.suptitle("Method demonstration on constructed inputs")
    fig.savefig(output / "methods_example.png", dpi=160)
    plt.close(fig)
    result = {
        "input_kind": "constructed_only", "observed_research_data_used": False,
        "full_fitter_executed": False, "config_sha256": hashlib.sha256(args.config.read_bytes()).hexdigest(),
        "component_membership": membership, "profile_observables": measured,
        "grid_convergence": convergence, "combined_profile_peak_A": whole_peak,
        "sky_percentile": 95.0, "sky_threshold": threshold,
        "pixel_count": int(pixel_wave.size), "excluded_count": int(excluded.sum()),
    }
    (output / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(output), "grid_converged": convergence["converged"],
                      "broad_peak_A": measured["lambda_peak_rest_initial_angstrom"],
                      "excluded_pixels": int(excluded.sum())}))


if __name__ == "__main__":
    main()
