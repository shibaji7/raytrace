"""1.5-hop echoes over the F17 oval at every traced time: count_times.py [suffix hour]."""
import glob, sys
import numpy as np, pandas as pd
from scipy.io import loadmat
import common

suffix, hour = (sys.argv[1:] + ["", "07"])[:2] if len(sys.argv) > 1 else ("", "07")
lo, hi = common.oval_interval()
rows = []
for f in [10.5, 12.0, 12.2, 13.5, 15.5]:
    for iono in ["base", "eclipse"]:
        name = common.run_name(iono, f)
        name = name.replace("_fixed", suffix) if suffix else name
        d = f"{common.OUTPUTS}/{name}/2021-12-04/fir/{hour}/gitm"
        for p in sorted(glob.glob(f"{d}/*_rt.mat")):
            t = p[-11:-7]
            m = loadmat(p)
            n = 0
            for i in range(m["ray_data"].shape[1]):
                L = m["ray_data"][0, i]["ray_label"].ravel().astype(int)
                P = m["ray_path_data"][0, i]
                if L[0] == 1 and L[-1] == -1 and P["height"].ravel()[-1] > 100:
                    n += lo <= P["ground_range"].ravel()[-1] <= hi
            rows.append(dict(time=f"{t[:2]}:{t[2:]}", f=f, iono=iono, n=int(n)))
df = pd.DataFrame(rows)
T = df.pivot_table(index="time", columns=["f", "iono"], values="n")
out = pd.DataFrame({f: [f"{int(a)}>{int(b)}" if np.isfinite(a + b) else "-" for a, b in zip(T[(f, 'base')], T[(f, 'eclipse')])] for f in T.columns.levels[0]}, index=T.index)
print(out.to_string())
df.to_csv(f"echo_counts{suffix or '_15min'}.csv", index=False)
