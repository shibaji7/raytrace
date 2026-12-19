"""Paths and auroral-oval geometry shared by the figure scripts (corrected runs)."""

import glob

import numpy as np
import xarray as xr
from matplotlib.path import Path
from scipy.io import loadmat

OUTPUTS = "/home/chakras4/trace/outputs"
REPO = "/home/chakras4/Research/Individual_Studies/eclipse_analysis"
F17 = "REV77832"  # DMSP orbit used by the fan plots


def run_name(iono, freq):
    return f"Dec2021_gitm_{iono}_Modeled_{freq}MHz_fixed"


def folder(iono, freq):
    return f"{OUTPUTS}/{run_name(iono, freq)}/2021-12-04/fir/07/gitm"


def polar_xy(lat, lon):
    r, t = 90 + np.asarray(lat), np.radians(lon)
    return np.c_[r * np.cos(t), r * np.sin(t)]


def oval_edges(rev=F17):
    """[(lat, lon) equatorward, (lat, lon) poleward] southern SSUSI model boundaries."""
    ds = xr.open_dataset(glob.glob(f"{REPO}/database/DMSP2021/*{rev}*.nc")[0])
    edges = []
    for name in ["MODEL_SOUTH", "MODEL_SOUTH_POLAR"]:
        a = ds[f"{name}_GEOGRAPHIC_LATITUDE"].values.ravel()
        o = ds[f"{name}_GEOGRAPHIC_LONGITUDE"].values.ravel()
        ok = np.isfinite(a) & np.isfinite(o) & (a < 0)
        edges.append((a[ok], o[ok]))
    ds.close()
    return edges


def oval_interval():
    """Ground-range interval (km) of the beam 7 track inside the F17 oval."""
    b = loadmat(f"{folder('base', 12.2)}/bearing.mat")
    dist = b["dist"].ravel()
    xyz = polar_xy(b["lat"].ravel(), b["lon"].ravel())
    g = np.arange(0, dist[-1], 5.0)
    p = np.c_[np.interp(g, dist, xyz[:, 0]), np.interp(g, dist, xyz[:, 1])]
    eq, pole = [Path(polar_xy(*e)) for e in oval_edges()]
    inside = g[eq.contains_points(p) & ~pole.contains_points(p)]
    return inside[0], inside[-1]
