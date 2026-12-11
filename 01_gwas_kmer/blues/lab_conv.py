#!/usr/bin/env python3
"""sRGB (0-255) -> CIE L*a*b* (D65 white) conversion used for 2021 Epson flatbed scans.

Matches VIBE QM3i native Average_L/a/b at r >= 0.9994 across 2,072 NE2025 scans.
"""

from __future__ import annotations

import numpy as np


def rgb2lab(rgb255) -> np.ndarray:
    """Convert (N, 3) sRGB in [0, 255] to CIE L*a*b* (D65 illuminant)."""
    c = np.asarray(rgb255, dtype=float) / 255.0
    c = np.where(c > 0.04045, ((c + 0.055) / 1.055) ** 2.4, c / 12.92)
    M = np.array([
        [0.412453, 0.357580, 0.180423],
        [0.212671, 0.715160, 0.072169],
        [0.019334, 0.119193, 0.950227],
    ])
    xyz = c @ M.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16.0 / 116.0)
    L = 116.0 * f[:, 1] - 16.0
    a = 500.0 * (f[:, 0] - f[:, 1])
    b = 200.0 * (f[:, 1] - f[:, 2])
    return np.c_[L, a, b]
