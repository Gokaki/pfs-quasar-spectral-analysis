"""Validate method settings before starting a calculation or creating output."""
from __future__ import annotations

from collections.abc import Mapping
import difflib
import hashlib
import json
import math
from numbers import Integral, Real
from pathlib import Path

MAX_CONFIG_BYTES = 1024 * 1024
MAX_EXAMPLE_COMPONENTS = 64
RESOURCE_FIELDS = {"max_grid_points", "max_refinements", "max_evaluated_points"}


class ConfigurationError(ValueError):
    """A configuration field cannot be used as supplied."""


def _mapping(value, name):
    if not isinstance(value, Mapping):
        raise ConfigurationError(f"{name} must be an object with named fields")
    return value


def _fields(value, required, optional, name):
    _mapping(value, name)
    unknown = set(value) - required - optional
    if unknown:
        field = sorted(unknown, key=str)[0]
        matches = difflib.get_close_matches(str(field), sorted(required | optional), n=1)
        hint = f"; did you mean {matches[0]!r}?" if matches else ""
        raise ConfigurationError(f"Unknown field {name}.{field}{hint}")
    missing = required - set(value)
    if missing:
        raise ConfigurationError(f"Missing field {name}.{sorted(missing)[0]}")


def _number(value, name, *, positive=False, nonnegative=False):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ConfigurationError(f"{name} must be a finite number")
    try:
        result = float(value)
    except (ValueError, OverflowError) as exc:
        raise ConfigurationError(f"{name} must be a finite number") from exc
    if not math.isfinite(result):
        raise ConfigurationError(f"{name} must be a finite number")
    if positive and result <= 0:
        raise ConfigurationError(f"{name} must be greater than zero")
    if nonnegative and result < 0:
        raise ConfigurationError(f"{name} must be zero or greater")
    return result


def _window(value, name):
    if isinstance(value, (str, bytes, Mapping)):
        raise ConfigurationError(f"{name} must be [lower_A, upper_A]")
    try:
        if len(value) != 2:
            raise ConfigurationError(f"{name} must contain exactly two bounds")
        lower, upper = [_number(x, name, positive=True) for x in value]
    except TypeError as exc:
        raise ConfigurationError(f"{name} must be [lower_A, upper_A]") from exc
    if lower >= upper:
        raise ConfigurationError(f"{name} requires 0 < lower_A < upper_A")
    return [lower, upper]


def resource_settings(value=None):
    """Return validated limits shared with the actual adaptive-grid calculation."""
    from .profiles import grid_plan

    value = {} if value is None else value
    _fields(value, set(), RESOURCE_FIELDS, "resources")
    try:
        return grid_plan(**value)["limits"]
    except ValueError as exc:
        raise ConfigurationError(f"resources: {exc}") from exc


def validate_example_configuration(value):
    from .profiles import C_KMS

    required = {"reference_A", "measurement_window_A", "broad_components",
                "narrow_scale", "narrow_sigma_log_lambda", "seed"}
    _fields(value, required, {"resources"}, "config")
    reference = _number(value["reference_A"], "reference_A", positive=True)
    components = value["broad_components"]
    if not isinstance(components, (list, tuple)) or not 1 <= len(components) <= MAX_EXAMPLE_COMPONENTS:
        raise ConfigurationError(f"broad_components must contain 1 to {MAX_EXAMPLE_COMPONENTS} components")
    result = []
    for index, component in enumerate(components):
        name = f"broad_components[{index}]"
        _fields(component, {"scale", "velocity_kms", "sigma_log_lambda"}, set(), name)
        scale = _number(component["scale"], name + ".scale", nonnegative=True)
        velocity = _number(component["velocity_kms"], name + ".velocity_kms")
        sigma = _number(component["sigma_log_lambda"], name + ".sigma_log_lambda", positive=True)
        # Keep the existing low-speed construction; its wavelength must be representable.
        center = reference * (1 + velocity / C_KMS)
        if not math.isfinite(center) or center <= 0:
            raise ConfigurationError(f"{name}.velocity_kms gives a nonpositive or nonfinite wavelength")
        result.append({"scale": scale, "velocity_kms": velocity, "sigma_log_lambda": sigma})
    if not any(c["scale"] > 0 for c in result):
        raise ConfigurationError("broad_components needs at least one positive scale")
    seed = value["seed"]
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ConfigurationError("seed must be a nonnegative integer")
    return {"reference_A": reference,
            "measurement_window_A": _window(value["measurement_window_A"], "measurement_window_A"),
            "broad_components": result,
            "narrow_scale": _number(value["narrow_scale"], "narrow_scale", nonnegative=True),
            "narrow_sigma_log_lambda": _number(value["narrow_sigma_log_lambda"], "narrow_sigma_log_lambda", positive=True),
            "seed": int(seed), "resources": resource_settings(value.get("resources"))}


def validate_fit_configuration(value):
    required = {"parameter_file", "fit_range_A", "science_window_A", "reference_A",
                "science_prefixes", "fit_arguments"}
    _fields(value, required, {"resources"}, "fit")
    try:
        parameter_file = Path(value["parameter_file"])
    except TypeError as exc:
        raise ConfigurationError("parameter_file must be a local file path") from exc
    if not parameter_file.is_file():
        raise FileNotFoundError(f"Parameter file is missing: {parameter_file}. Supply your local parameter file.")
    fit_range = _window(value["fit_range_A"], "fit_range_A")
    science_window = _window(value["science_window_A"], "science_window_A")
    if not fit_range[0] <= science_window[0] < science_window[1] <= fit_range[1]:
        raise ConfigurationError("science_window_A must lie within fit_range_A")
    prefixes = value["science_prefixes"]
    if not isinstance(prefixes, (list, tuple)) or not prefixes or not all(isinstance(p, str) and p.strip() for p in prefixes):
        raise ConfigurationError("science_prefixes must be a nonempty list of component-name prefixes")
    if any(p != p.strip() for p in prefixes) or len(set(prefixes)) != len(prefixes):
        raise ConfigurationError("science_prefixes must be unique and have no surrounding whitespace")
    arguments = dict(_mapping(value["fit_arguments"], "fit_arguments"))
    if not all(isinstance(key, str) for key in arguments):
        raise ConfigurationError("fit_arguments keys must be strings")
    reserved = {"wave_range", "param_file_name", "epsilon_jitter"}.intersection(arguments)
    if reserved:
        raise ConfigurationError(f"fit_arguments.{sorted(reserved)[0]} is reserved; use the explicit fit configuration")
    return {"parameter_file": parameter_file, "fit_range_A": fit_range,
            "science_window_A": science_window,
            "reference_A": _number(value["reference_A"], "reference_A", positive=True),
            "science_prefixes": tuple(prefixes), "fit_arguments": arguments,
            "resources": resource_settings(value.get("resources"))}


def load_example_configuration(path):
    """Read a bounded UTF-8 JSON configuration and return it with its source hash."""
    path = Path(path)
    with path.open("rb") as stream:
        data = stream.read(MAX_CONFIG_BYTES + 1)
    if len(data) > MAX_CONFIG_BYTES:
        raise ConfigurationError(f"Configuration exceeds {MAX_CONFIG_BYTES} bytes")

    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ConfigurationError(f"Duplicate JSON field: {key}")
            result[key] = value
        return result

    def constant(value):
        raise ConfigurationError(f"{value} is not a finite JSON number")

    try:
        raw = json.loads(data.decode("utf-8-sig"), object_pairs_hook=pairs, parse_constant=constant)
    except (UnicodeError, json.JSONDecodeError, RecursionError) as exc:
        raise ConfigurationError(f"Cannot read configuration {path.name}: {exc}") from exc
    return validate_example_configuration(raw), hashlib.sha256(data).hexdigest()


def configuration_hash(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()
