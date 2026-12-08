"""Inspect local NPZ pixel quality and prepare arrays for the fit adapter."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Local NPZ with the documented arrays and units")
    parser.add_argument("--rejected-bits", type=lambda x: int(x, 0), required=True, help="Mask flags to reject; decimal or 0x hexadecimal")
    parser.add_argument("--max-input-bytes", type=int, default=64 * 1024 * 1024, help="Limit for file bytes and total uncompressed member bytes (default: 67108864)")
    parser.add_argument("--output", type=Path, help="New directory for prepared_pixels.npz and quality.json")
    args = parser.parse_args(argv)
    try:
        if args.output is not None and args.output.exists():
            raise ValueError(f"Output already exists: {args.output}. Choose a new directory.")
        from pfs_methods.local_input import load_local_pixels
        import numpy as np
        pixels = load_local_pixels(args.input, args.rejected_bits, max_input_bytes=args.max_input_bytes)
        wave = pixels["wavelength_obs_A"]
        quality = {**pixels["input_quality"], "rejected_bits": args.rejected_bits,
                   "retained_wavelength_range_A": [float(wave.min()), float(wave.max())] if wave.size else None,
                   "flux_and_sigma_unit": "1e-17 erg s^-1 cm^-2 Angstrom^-1",
                   "max_input_bytes": args.max_input_bytes}
        quality["ready_for_fit_structure"] = bool(wave.size >= 3 and quality["retained_wavelength_order"] == "increasing")
        if not quality["ready_for_fit_structure"]:
            quality["next_action"] = "Supply at least 3 retained pixels in strictly increasing wavelength order; reorder all input arrays together if needed."
        encoded = json.dumps(quality, indent=2, allow_nan=False)
        if args.output is not None:
            args.output.mkdir(parents=True, exist_ok=False)
            np.savez(args.output / "prepared_pixels.npz", **{k: v for k, v in pixels.items() if k != "input_quality"})
            (args.output / "quality.json").write_text(encoded + "\n", encoding="utf-8")
        print(encoded)
        return 0 if quality["ready_for_fit_structure"] else 3
    except (ValueError, TypeError) as exc:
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
