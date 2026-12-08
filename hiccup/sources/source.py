"""
The Source object every reader returns.
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Source:
    """A source analysis on a regular global lat-lon grid (either latitude
    order, any longitude origin).

    is_ml, a_full, b_full, a_half, b_half: vertical coordinate, top to bottom,
        p_full = a_full + b_full*ps (pressure levels: a_full = p, b_full = 0)
    f3d: 3D fields as float32 [nlat, nlon, nlev] (levels contiguous per column)
        with standard names t, q (specific humidity), u, v (earth-relative),
        clwc, ciwc, o3 (mass mixing ratio), optional cswc (snow)
    lnps, zs: [nlat, nlon, 1] ln(surface pressure [Pa]), surface geopotential [m2/s2]
    files: the files it was read from
    """
    lat: np.ndarray
    lon: np.ndarray
    is_ml: bool
    a_full: np.ndarray
    b_full: np.ndarray
    a_half: np.ndarray
    b_half: np.ndarray
    lnps: np.ndarray
    zs: np.ndarray
    f3d: dict = field(default_factory=dict)
    files: list = field(default_factory=list)
