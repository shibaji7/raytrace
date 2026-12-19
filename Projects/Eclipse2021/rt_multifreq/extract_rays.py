"""Count ray classes and 1.5-hop ground range for every frequency run.

Classes follow the Fig. 6 plotting code: first-hop PHaRLAP label plus the
final height of the whole path.
  ground : first hop label 1, path ends at or below 100 km
  1.5hop : first hop label 1, path ends above 100 km
  -1     : field-aligned backscatter on the first hop
  -2     : first hop penetrated the ionosphere
Ground ranges are those reported by PHaRLAP for these runs.
"""

import glob
import os

import numpy as np
import pandas as pd
from scipy.io import loadmat

BASE = "/home/chakras4/trace/outputs"
SUB = "2021-12-04/fir/07/gitm"
HERE = os.path.dirname(os.path.abspath(__file__))
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
TIMES = ["0700", "0730", "0800", "0815"]


def summarize(path):
    m = loadmat(path)
    rows = []
    for i in range(m["ray_data"].shape[1]):
        ray = m["ray_data"][0, i]
        p = m["ray_path_data"][0, i]
        label = int(ray["ray_label"].ravel()[0])
        elv = float(ray["initial_elev"].ravel()[0])
        end_h = float(p["height"].ravel()[-1])
        if label == 1:
            kind = "1.5hop" if end_h > 100 else "ground"
        else:
            kind = str(label)
        rows.append((elv, kind, float(p["ground_range"].max())))
    return pd.DataFrame(rows, columns=["elv", "kind", "max_gr"])


records = []
for freq in FREQS:
    for iono in ["base", "eclipse"]:
        folder = f"{BASE}/Dec2021_gitm_{iono}_Modeled_{freq}MHz/{SUB}"
        stored = float(loadmat(f"{folder}/bearing.mat")["freq"].item())
        assert stored == freq, f"{folder}: bearing.mat has {stored} MHz"
        for f in sorted(glob.glob(f"{folder}/*_rt.mat")):
            t = os.path.basename(f)[:4]
            rays = summarize(f)
            rec = dict(
                frequency_MHz=freq,
                ionosphere=iono,
                time_UT=f"{t[:2]}:{t[2:]}",
                n_rays=len(rays),
                n_ground=int((rays.kind == "ground").sum()),
                n_backscatter=int((rays.kind == "-1").sum()),
                n_penetrated=int((rays.kind == "-2").sum()),
                n_other=int((~rays.kind.isin(["ground", "1.5hop", "-1", "-2"])).sum()),
            )
            hop = rays[rays.kind == "1.5hop"]
            for tag, sel in [
                ("", hop),
                ("_elv15_40", hop[(hop.elv > 14.999) & (hop.elv < 40.001)]),
            ]:
                rec[f"n_1p5hop{tag}"] = len(sel)
                rec[f"max_ground_range_1p5hop_km{tag}"] = (
                    round(sel.max_gr.max(), 1) if len(sel) else np.nan
                )
            rec["elv_min_1p5hop_deg"] = round(hop.elv.min(), 1) if len(hop) else np.nan
            rec["elv_max_1p5hop_deg"] = round(hop.elv.max(), 1) if len(hop) else np.nan
            ground = rays[rays.kind == "ground"]
            rec["elv_max_ground_deg"] = (
                round(ground.elv.max(), 1) if len(ground) else np.nan
            )
            records.append(rec)

df = pd.DataFrame(records)
df.to_csv(f"{HERE}/ray_summary_all_times.csv", index=False)
four = df[df.time_UT.str.replace(":", "").isin(TIMES)]
four.to_csv(f"{HERE}/ray_summary.csv", index=False)
print(four.to_string(index=False))
