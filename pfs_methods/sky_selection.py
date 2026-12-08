"""The original 95th-percentile sky-flux selection from source S4.

Apply only to valid pixels in the specified fitting window. Ties at the
percentile threshold can exclude more than five percent. No dilation is used.
"""
from __future__ import annotations
import numpy as np


def sky_mask(sky: np.ndarray):
    threshold = float(np.nanpercentile(sky, 95.0))
    return (sky >= threshold, threshold)
