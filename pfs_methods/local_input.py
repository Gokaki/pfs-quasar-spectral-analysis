"""Read bounded local NPZ pixel arrays using the documented input units."""
from pathlib import Path
from numbers import Integral
import math
import zipfile

import numpy as np

from .spectral_input import prepare_pixels

PIXEL_KEYS = ("wavelength_nm", "flux_njy", "variance_njy2", "bitmask")
DEFAULT_INPUT_BYTES = 64 * 1024 * 1024


def load_local_pixels(path, rejected_bits, *, max_input_bytes=DEFAULT_INPUT_BYTES):
    """Check stored array sizes before loading and preparing aligned pixels.

    The byte limit applies separately to the NPZ file and the sum of its
    uncompressed NPY members, including their headers.
    """
    if isinstance(max_input_bytes, bool) or not isinstance(max_input_bytes, Integral) or max_input_bytes <= 0:
        raise ValueError("max_input_bytes must be a positive integer")
    path = Path(path)
    if path.suffix.lower() != ".npz":
        raise ValueError("Input must be a local .npz file; see docs/input-quality.md for the array names and units")
    with path.open("rb") as stream:
        if stream.seek(0, 2) > max_input_bytes:
            raise ValueError(f"Input file exceeds the {max_input_bytes}-byte limit; raise --max-input-bytes for this file")
        stream.seek(0)
        try:
            with zipfile.ZipFile(stream) as archive:
                members = archive.infolist()
                expected = {key + ".npy" for key in PIXEL_KEYS}
                if len(members) != len(expected) or {m.filename for m in members} != expected:
                    raise ValueError("NPZ must contain exactly wavelength_nm, flux_njy, variance_njy2 and bitmask arrays")
                if sum(m.file_size for m in members) > max_input_bytes:
                    raise ValueError(f"Uncompressed arrays exceed the {max_input_bytes}-byte limit; raise --max-input-bytes for this file")
                for member in members:
                    with archive.open(member) as source:
                        version = np.lib.format.read_magic(source)
                        if version == (1, 0):
                            shape, fortran, dtype = np.lib.format.read_array_header_1_0(source)
                        elif version == (2, 0):
                            shape, fortran, dtype = np.lib.format.read_array_header_2_0(source)
                        else:
                            raise ValueError("Use NPY version 1 or 2 members; resave plain numeric arrays with np.savez")
                        allowed = "iu" if member.filename == "bitmask.npy" else "iuf"
                        if len(shape) != 1 or dtype.kind not in allowed or dtype.hasobject or dtype.fields:
                            raise ValueError(f"{member.filename} must be a one-dimensional plain numeric array with the documented dtype")
                        declared = math.prod(shape) * dtype.itemsize
                        if declared > max_input_bytes or source.tell() + declared != member.file_size:
                            raise ValueError(f"{member.filename} has an inconsistent or over-budget array size")
            stream.seek(0)
            with np.load(stream, allow_pickle=False) as arrays:
                return prepare_pixels(*(arrays[key] for key in PIXEL_KEYS), rejected_bits)
        except (zipfile.BadZipFile, EOFError) as exc:
            raise ValueError("Cannot read this NPZ file; save the complete numeric arrays again") from exc
