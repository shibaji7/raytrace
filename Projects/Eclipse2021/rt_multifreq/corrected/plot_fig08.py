"""Fig. 8: eclipse-minus-base change in N, the 1.5-hop echoes over the auroral oval (oval_summary.csv).

Same page width, resolution, font and colours as Fig. 7 (plot_3d_grid.py).
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
TIMES = ["07:00", "07:30", "08:00", "08:15"]
PAGE_W, DPI = 6.7, 507
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.8})

df = pd.read_csv(f"{HERE}/oval_summary.csv")
n = df.pivot_table(index=["time_UT", "frequency_MHz"], columns="ionosphere",
                   values="n_over_oval_F17")

fig, axes = plt.subplots(2, 2, figsize=(PAGE_W, 5.6), dpi=DPI, sharex=True, sharey=True,
                         layout="constrained")
x = np.arange(len(FREQS))
for ax, t, letter in zip(axes.ravel(), TIMES, "abcd"):
    base, ecl = n.loc[t].loc[FREQS, "base"].values, n.loc[t].loc[FREQS, "eclipse"].values
    pct = np.where(base > 0, 100 * (ecl - base) / np.where(base > 0, base, 1), np.nan)
    ax.bar(x, np.nan_to_num(pct), 0.6, color=np.where(pct >= 0, "#006400", "#b22222"))
    ax.axhline(0, color="k", lw=0.8)
    for i, p in enumerate(pct):
        counts = f"{base[i]:.0f}→{ecl[i]:.0f}"
        value = "n/a" if np.isnan(p) else f"{p:+.0f}%".replace("-", "\u2212")
        up = np.isnan(p) or p >= 0
        ax.annotate(f"{value}\n{counts}", (i, 0 if np.isnan(p) else p), xytext=(0, 2 if up else -2),
                    textcoords="offset points", ha="center", va="bottom" if up else "top",
                    fontsize=8, linespacing=1.1)
    ax.set_title(f"({letter}) {t} UT", loc="left", fontsize=10, fontweight="bold", pad=4)
    ax.set_xticks(x, [f"{f}" for f in FREQS])
    ax.tick_params(labelsize=9, direction="in", length=3)
axes[0, 0].set_ylim(-210, 560)
for ax in axes[:, 0]:
    ax.set_ylabel("Change in N (%)", fontsize=10, fontweight="bold")
for ax in axes[1]:
    ax.set_xlabel("Frequency (MHz)", fontsize=10, fontweight="bold")
fig.savefig(f"{HERE}/../figures_out/Figure08.png", dpi=DPI)
print(n.to_string())
