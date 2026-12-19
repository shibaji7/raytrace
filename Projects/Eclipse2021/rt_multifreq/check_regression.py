"""Compare the 12.2 MHz rerun with the original outputs, all time steps."""

import glob
import os
import sys

import numpy as np
from scipy.io import loadmat

BASE = "/home/chakras4/trace/outputs"
SUB = "2021-12-04/fir/07/gitm"
TIMES = ["0700", "0730", "0800", "0815"]
PATH_KEYS = ["ground_range", "height", "group_range", "electron_density"]


def same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and np.array_equal(a, b, equal_nan=True)


def max_diff(a, b):
    a, b = np.ravel(a), np.ravel(b)
    if a.shape != b.shape:
        return np.inf
    return float(np.nanmax(np.abs(a - b))) if a.size else 0.0


failed = False
for iono in ["base", "eclipse"]:
    old = f"{BASE}/Dec2021_gitm_{iono}_Modeled/{SUB}"
    new = f"{BASE}/Dec2021_gitm_{iono}_Modeled_12.2MHz/{SUB}"
    b0, b1 = loadmat(f"{old}/bearing.mat"), loadmat(f"{new}/bearing.mat")
    keys = [k for k in b0 if not k.startswith("__")]
    diff_keys = [k for k in keys if k not in b1 or not same(b0[k], b1[k])]
    files = sorted(glob.glob(f"{old}/*_rt.mat"))
    n_labels = n_ne = 0
    worst = {k: 0.0 for k in PATH_KEYS}
    missing = []
    for f in files:
        t = os.path.basename(f)[:4]
        g = f"{new}/{t}_rt.mat"
        if not os.path.exists(g):
            missing.append(t)
            continue
        ne = f"{t[:2]}.{t[2:]}.mat"
        n_ne += not same(loadmat(f"{old}/{ne}")["ne"], loadmat(f"{new}/{ne}")["ne"])
        m0, m1 = loadmat(f), loadmat(g)
        for i in range(m0["ray_data"].shape[1]):
            r0, r1 = m0["ray_data"][0, i], m1["ray_data"][0, i]
            n_labels += not same(r0["ray_label"], r1["ray_label"])
            for k in PATH_KEYS:
                d = max_diff(m0["ray_path_data"][0, i][k], m1["ray_path_data"][0, i][k])
                worst[k] = max(worst[k], d)
    print(f"[{iono}] time steps compared: {len(files) - len(missing)}/{len(files)}")
    print(f"  bearing.mat keys that differ: {diff_keys or 'none'}")
    print(f"  density files that differ: {n_ne}")
    print(f"  rays with different hop labels: {n_labels}")
    print(f"  largest path differences: {worst}")
    if missing:
        print(f"  missing time steps: {missing}")
    failed |= bool(diff_keys or n_ne or n_labels or missing)
    failed |= any(v > 1e-6 for v in worst.values())

print("REGRESSION:", "FAIL" if failed else "PASS")
sys.exit(1 if failed else 0)
