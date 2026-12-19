"""Draft Fig. 7: 1.5-hop rays ending over the auroral oval vs radar frequency.

Reads oval_summary.csv (F17 oval boundary, corrected grid and azimuth). Fonts
and style follow the Fig. 6 plotting code.
"""

import os

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401  (registers the styles)

plt.style.use(["science", "ieee"])
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Tahoma", "DejaVu Sans", "Lucida Grande", "Verdana"]
plt.rcParams["text.usetex"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures_out")
TIMES = ["07:00", "07:30", "08:00", "08:15"]
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
STYLE = dict(base=("Base", "0.6"), eclipse=("Eclipse", "darkgreen"))

df = pd.read_csv(f"{HERE}/oval_summary.csv")
x, width = np.arange(len(FREQS)), 0.38
ymax = df.n_over_oval_F17.max() * 1.3  # common scale for all panels

fig, axes = plt.subplots(2, 2, figsize=(16, 6), dpi=200, sharex=True, sharey=True)
for ax, t, tag in zip(axes.ravel(), TIMES, "ABCD"):
    for offset, (iono, (label, color)) in zip([-width / 2, width / 2], STYLE.items()):
        sel = df[(df.time_UT == t) & (df.ionosphere == iono)]
        n = sel.set_index("frequency_MHz").loc[FREQS, "n_over_oval_F17"]
        bars = ax.bar(x + offset, n, width, color=color, label=label, zorder=3)
        ax.bar_label(bars, fontsize=10, padding=1)
    ax.text(
        0.02, 0.92, f"({tag}) {t} UT",
        transform=ax.transAxes, ha="left", va="center", fontsize=12,
    )
    ax.set_ylim(0, ymax)
    ax.set_xticks(x, [f"{f:g}" if f != 12.0 else "12.0" for f in FREQS])
    ax.tick_params(axis="both", labelsize=11)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)

fdict = dict(size=12, weight="bold")
for ax in axes[1]:
    ax.set_xlabel("Frequency, MHz", fontdict=fdict)
for ax in axes[:, 0]:
    ax.set_ylabel("1.5-hop rays over oval", fontdict=fdict)
fig.suptitle("Model: GITM / fir-07, 1.5-hop backscatter over the auroral oval", **fdict)
axes[0, 1].legend(loc="upper right", bbox_to_anchor=(1, 1.22), ncol=2, fontsize=11)
fig.subplots_adjust(hspace=0.12, wspace=0.05)

os.makedirs(OUT, exist_ok=True)
path = os.path.abspath(f"{OUT}/Figure08_counts_draft.png")
fig.savefig(path, bbox_inches="tight", facecolor=(1, 1, 1, 1), dpi=200)
print(path)
