"""Run the unchanged run_eclipse.py with an evenly spaced range grid.

The original grid holds the radar site plus the beam gate positions, which are
not evenly spaced, while PHaRLAP is given one spacing (dist[1] - dist[0]).
Here the same beam track, column count and end point are kept, but the columns
are placed at even ground-range steps, so the spacing passed to PHaRLAP is the
true one. Density is still loaded by the original GITM code at those points.
Nothing in rt/ or the MATLAB scripts is edited.

usage (from the raytrace folder): python <this file> -f <config.json>
"""

import runpy
import sys
from pathlib import Path

import numpy as np
from scipy.io import savemat

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT), str(ROOT / "rt"), str(ROOT / "rt" / "density")]

from rt import rt2d

_original = rt2d.Trace._estimate_bearing_


def _even_grid_bearing(self, source_loc, target_loc):
    _original(self, source_loc, target_loc)
    b = self.bearing_object
    dist = np.asarray(b["dist"], dtype=float)
    even = np.linspace(0.0, dist[-1], len(dist))
    # interpolate positions as unit vectors: the track passes close to the pole
    lat, lon = np.radians(b["lat"]), np.radians(b["lon"])
    xyz = [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
    x, y, z = (np.interp(even, dist, c) for c in xyz)
    b["dist"] = even
    b["lat"] = np.degrees(np.arctan2(z, np.hypot(x, y)))
    b["lon"] = np.degrees(np.arctan2(y, x))
    b["range_inc"] = float(even[1] - even[0])
    savemat(self.folder + "/bearing.mat", b)


rt2d.Trace._estimate_bearing_ = _even_grid_bearing

driver = str(ROOT / "Projects" / "Eclipse2021" / "run_eclipse.py")
sys.argv[0] = driver
runpy.run_path(driver, run_name="__main__")
