"""Verify the corrected runs and tabulate 1.5-hop rays.

1.5-hop (same rule as the Fig. 6 plotting code): first-hop label 1 and the path
ends above 100 km. They are split here by how the second hop ended:
  backscatter (-1), penetrated (-2), left_grid (-3, ran past the range limit).
The maximum ground range leaves out left_grid rays.
"""

import os

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.io import loadmat

BASE = "/home/chakras4/trace/outputs"
SUB = "2021-12-04/fir/07/gitm"
HERE = os.path.dirname(os.path.abspath(__file__))
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
TIMES = ["0700", "0730", "0800", "0815"]


def max_range(df):
    df = df[df["last"] != -3]
    return round(df.max_gr.max(), 0) if len(df) else np.nan


def analyze(folder, t):
    b = loadmat(f"{folder}/bearing.mat")
    dist, ht = b["dist"].ravel(), b["ht"].ravel()
    ne = loadmat(f"{folder}/{t[:2]}.{t[2:]}.mat")["ne"]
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
        rows.append((elv, kind, float(g.max()), int(labels[-1])))
    df = pd.DataFrame(rows, columns=["elv", "kind", "max_gr", "last"])
    hop, ground = df[df.kind == "1.5hop"], df[df.kind == "ground"]
    window = hop[(hop.elv > 14.999) & (hop.elv < 40.001)]
    check = dict(
        range_inc_km=round(float(b["range_inc"].item()), 2),
        azimuth_deg=round(float(b["rb"].item()) % 360, 1),
        density_err=round(float(np.nanmedian(err)), 4),
    )
    rec = dict(
        n_rays=len(df),
        n_ground=len(ground),
        n_backscatter=int((df.kind == "-1").sum()),
        n_penetrated=int((df.kind == "-2").sum()),
        n_other=int((~df.kind.isin(["ground", "1.5hop", "-1", "-2"])).sum()),
        n_1p5hop=len(hop),
        n_1p5hop_end_backscatter=int((hop["last"] == -1).sum()),
        n_1p5hop_end_penetrated=int((hop["last"] == -2).sum()),
        n_1p5hop_left_grid=int((hop["last"] == -3).sum()),
        max_ground_range_1p5hop_km=max_range(hop),
        n_1p5hop_elv15_40=len(window),
        max_ground_range_1p5hop_km_elv15_40=max_range(window),
        elv_min_1p5hop_deg=round(hop.elv.min(), 1) if len(hop) else np.nan,
        elv_max_1p5hop_deg=round(hop.elv.max(), 1) if len(hop) else np.nan,
        elv_max_ground_deg=round(ground.elv.max(), 1) if len(ground) else np.nan,
    )
    return rec, check


records, checks = [], []
for freq in FREQS:
    for iono in ["base", "eclipse"]:
        folder = f"{BASE}/Dec2021_gitm_{iono}_Modeled_{freq}MHz_fixed/{SUB}"
        stored = float(loadmat(f"{folder}/bearing.mat")["freq"].item())
        assert stored == freq, f"{folder}: bearing.mat has {stored} MHz"
        for t in TIMES:
            key = dict(frequency_MHz=freq, ionosphere=iono, time_UT=f"{t[:2]}:{t[2:]}")
            rec, check = analyze(folder, t)
            records.append({**key, **rec})
            checks.append({**key, **check})

df, ck = pd.DataFrame(records), pd.DataFrame(checks)
df.to_csv(f"{HERE}/ray_summary_fixed.csv", index=False)

print("range_inc_km:", sorted(ck.range_inc_km.unique()))
print("azimuth_deg :", sorted(ck.azimuth_deg.unique()))
print("density_err : max", ck.density_err.max())
cols = [
    "frequency_MHz", "ionosphere", "time_UT", "n_ground", "n_1p5hop",
    "n_1p5hop_end_backscatter", "n_1p5hop_end_penetrated", "n_1p5hop_left_grid",
    "max_ground_range_1p5hop_km", "n_1p5hop_elv15_40",
    "elv_min_1p5hop_deg", "elv_max_1p5hop_deg",
]
print(df[cols].to_csv(index=False))
