"""Compare 12.2 MHz results on the original grid and the evenly spaced grid."""

import os

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.io import loadmat

BASE = "/home/chakras4/trace/outputs"
SUB = "2021-12-04/fir/07/gitm"
HERE = os.path.dirname(os.path.abspath(__file__))
TIMES = ["0700", "0730", "0800", "0815"]


def analyze(folder, t):
    b = loadmat(f"{folder}/bearing.mat")
    dist, ht = b["dist"].ravel(), b["ht"].ravel()
    ne = loadmat(f"{folder}/{t[:2]}.{t[2:]}.mat")["ne"]
    # does the density seen along the rays sit at the true ground ranges?
    true_grid = RegularGridInterpolator((ht, dist), ne, bounds_error=False)
    m = loadmat(f"{folder}/{t}_rt.mat")
    rows, err = [], []
    for i in range(m["ray_data"].shape[1]):
        ray, p = m["ray_data"][0, i], m["ray_path_data"][0, i]
        g, h = p["ground_range"].ravel(), p["height"].ravel()
        e = p["electron_density"].ravel()
        s = (h > 150) & (h < 550) & (g < dist[-1]) & (e > 1e3)
        if s.any():
            err.extend(np.abs(true_grid((h[s], g[s])) / e[s] - 1))
        labels = ray["ray_label"].ravel().astype(int)
        elv = float(ray["initial_elev"].ravel()[0])
        if labels[0] == 1:
            kind = "1.5hop" if h[-1] > 100 else "ground"
        else:
            kind = str(labels[0])
        first_hop = float(ray["ground_range"].ravel()[0])
        rows.append((elv, kind, float(g.max()), first_hop, int(labels[-1])))
    df = pd.DataFrame(rows, columns=["elv", "kind", "max_gr", "hop1", "last"])
    hop, ground = df[df.kind == "1.5hop"], df[df.kind == "ground"]
    return dict(
        range_inc_km=round(float(b["range_inc"].item()), 2),
        density_err=round(float(np.nanmedian(err)), 4),
        n_ground=len(ground),
        n_backscatter=int((df.kind == "-1").sum()),
        n_penetrated=int((df.kind == "-2").sum()),
        n_1p5hop=len(hop),
        # label -3 = ran past the range limit; its end point is not physical
        n_1p5hop_left_grid=int((hop["last"] == -3).sum()),
        max_gr_1p5hop_km=(
            round(hop[hop["last"] != -3].max_gr.max(), 0)
            if (hop["last"] != -3).any()
            else np.nan
        ),
        elv_1p5hop=f"{hop.elv.min():.1f}-{hop.elv.max():.1f}" if len(hop) else "-",
        n_1p5hop_end_backscatter=int((hop["last"] == -1).sum()),
        elv_max_ground=round(ground.elv.max(), 1),
        first_hop_min_km=round(ground.hop1.min(), 0),
    )


records = []
for iono in ["base", "eclipse"]:
    for t in TIMES:
        for grid, tail in [("original", ""), ("even", "_gridfix")]:
            folder = f"{BASE}/Dec2021_gitm_{iono}_Modeled_12.2MHz{tail}/{SUB}"
            rec = dict(ionosphere=iono, time_UT=f"{t[:2]}:{t[2:]}", grid=grid)
            rec.update(analyze(folder, t))
            records.append(rec)

df = pd.DataFrame(records)
df.to_csv(f"{HERE}/grid_comparison.csv", index=False)
print(df.to_string(index=False))
