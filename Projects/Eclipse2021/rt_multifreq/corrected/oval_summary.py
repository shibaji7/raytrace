"""Count 1.5-hop rays whose backscatter point lies over the southern auroral oval.

A ray counts when its first hop reaches ground (label 1), its second hop ends in
field-aligned backscatter (label -1) above 100 km, and that end point's ground
range falls where the beam 7 track is between the equatorward and poleward
DMSP SSUSI model boundaries. The F17 orbit (07:00-08:42 UT) is the file the
fan plots use; the two F18 orbits are given as a sensitivity check.
"""

import glob
import os

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path
from scipy.io import loadmat

BASE = "/home/chakras4/trace/outputs"
SUB = "2021-12-04/fir/07/gitm"
HERE = os.path.dirname(os.path.abspath(__file__))
DMSP = "/home/chakras4/Research/Individual_Studies/eclipse_analysis/database/DMSP2021"
ORBITS = dict(F17="REV77832", F18a="REV62554", F18b="REV62555")
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
TIMES = ["0700", "0730", "0800", "0815"]


def polar_xy(lat, lon):
    r, t = 90 + np.asarray(lat), np.radians(lon)
    return np.c_[r * np.cos(t), r * np.sin(t)]


def oval_interval(rev, dist, lat, lon):
    """Ground-range interval (km) of the beam track inside the oval."""
    ds = xr.open_dataset(glob.glob(f"{DMSP}/*{rev}*.nc")[0])
    edges = []
    for name in ["MODEL_SOUTH", "MODEL_SOUTH_POLAR"]:
        a = ds[f"{name}_GEOGRAPHIC_LATITUDE"].values
        o = ds[f"{name}_GEOGRAPHIC_LONGITUDE"].values
        ok = np.isfinite(a) & np.isfinite(o) & (a < 0)
        edges.append(Path(polar_xy(a[ok], o[ok])))
    ds.close()
    g = np.arange(0, dist[-1], 5.0)
    xyz = polar_xy(lat, lon)
    p = np.c_[np.interp(g, dist, xyz[:, 0]), np.interp(g, dist, xyz[:, 1])]
    inside = g[edges[0].contains_points(p) & ~edges[1].contains_points(p)]
    assert np.all(np.diff(inside) == 5.0), "track crosses the oval more than once"
    return inside[0], inside[-1]


def backscatter_ends(path):
    """End ground range of each 1.5-hop backscatter ray."""
    m = loadmat(path)
    ends = []
    for i in range(m["ray_data"].shape[1]):
        labels = m["ray_data"][0, i]["ray_label"].ravel().astype(int)
        p = m["ray_path_data"][0, i]
        if labels[0] == 1 and labels[-1] == -1 and p["height"].ravel()[-1] > 100:
            ends.append(p["ground_range"].ravel()[-1])
    return np.array(ends)


b = loadmat(f"{BASE}/Dec2021_gitm_base_Modeled_12.2MHz_fixed/{SUB}/bearing.mat")
dist, lat, lon = b["dist"].ravel(), b["lat"].ravel(), b["lon"].ravel()
ovals = {k: oval_interval(v, dist, lat, lon) for k, v in ORBITS.items()}
for k, (lo, hi) in ovals.items():
    print(f"{k}: beam 7 is inside the oval from {lo:.0f} to {hi:.0f} km")

records = []
for freq in FREQS:
    for iono in ["base", "eclipse"]:
        for t in TIMES:
            folder = f"{BASE}/Dec2021_gitm_{iono}_Modeled_{freq}MHz_fixed/{SUB}"
            e = backscatter_ends(f"{folder}/{t}_rt.mat")
            rec = dict(
                frequency_MHz=freq,
                ionosphere=iono,
                time_UT=f"{t[:2]}:{t[2:]}",
                n_1p5hop_backscatter=len(e),
            )
            for k, (lo, hi) in ovals.items():
                over = e[(e >= lo) & (e <= hi)]
                rec[f"n_over_oval_{k}"] = len(over)
            lo, hi = ovals["F17"]
            over = e[(e >= lo) & (e <= hi)]
            rec["n_short_of_oval_F17"] = int((e < lo).sum())
            rec["n_beyond_oval_F17"] = int((e > hi).sum())
            rec["max_range_over_oval_km_F17"] = (
                round(over.max()) if len(over) else np.nan
            )
            records.append(rec)

df = pd.DataFrame(records)
df.to_csv(f"{HERE}/oval_summary.csv", index=False)
print(df.to_csv(index=False))
