"""Fig. 6-style ray diagrams for the other frequencies, using the repo's own PlotRays.

Figure07: five frequencies x (base, eclipse) at 08:00 UT.
FigureS_rays_<f>MHz: the Fig. 6 layout (four times x base/eclipse) for each frequency.
All traced elevations (5-40 deg) are shown; Fig. 6 shows 15-40 deg only.
"""

import datetime as dt
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

import common

sys.dont_write_bytecode = True
sys.path[:0] = [f"{common.REPO}/Projects/2021_Eclipse_Special", f"{common.REPO}/py"]
import matplotlib

matplotlib.use("Agg")
import rays  # also applies the Fig. 6 plot style
from loguru import logger

logger.remove()

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/../figures_out"
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
TIMES = [(7, 0), (7, 30), (8, 0), (8, 15)]
XMAX = 4000


class Grid(rays.PlotRays):
    """PlotRays with more than nine panels and a longer range axis."""

    def create_figure_pane(self, xlabel, ylabel):
        self.axnum += 1
        ax = self.fig.add_subplot(self.nrows, self.ncols, self.axnum)
        ax.set_ylabel(ylabel, fontdict={"size": 12, "fontweight": "bold"})
        ax.set_xlabel(xlabel, fontdict={"size": 12, "fontweight": "bold"})
        ax.set_xlim(0, XMAX)
        ax.set_ylim(-100, 600)
        ax.set_facecolor("0.98")
        ax.axhline(0, ls="-", color="k", lw=1, alpha=0.4)
        ax.fill_between([0, XMAX], [-100, -100], [0, 0], color="gray", alpha=0.5)
        ax.tick_params(axis="both", labelsize=11)
        ax.set_yticks([0, 200, 400, 600])
        return ax


def figure(rows, path):
    """rows: list of (frequency, (hour, minute)); columns are base and eclipse."""
    counts = pd.read_csv(f"{HERE}/oval_summary.csv").set_index(
        ["frequency_MHz", "ionosphere", "time_UT"]
    )["n_over_oval_F17"]
    lo, hi = common.oval_interval()
    n = len(rows)
    grid = None
    for r, (freq, (hh, mm)) in enumerate(rows):
        for c, iono in enumerate(["base", "eclipse"]):
            rto = rays.RayTraceObject(
                dt.datetime(2021, 12, 4, hh, mm), "fir", 7,
                run_name=common.run_name(iono, freq),
            )
            grid = grid or Grid(rto, nrows=n, ncols=2, arc=False, lw=0.8)
            grid.axnum = 2 * r + c
            letter = chr(ord("A") + r + c * n)
            count = counts[(freq, iono, f"{hh:02d}:{mm:02d}")]
            ax = grid.lay_rays(
                rto=rto,
                text=f"({letter}) {freq} MHz, {hh:02d}:{mm:02d} UT",
                add_cbar=(r == 0 and c == 1),
                add_tag=False,
                add_time=False,
                xlim_max=XMAX,
                xlabel="Ground Range, km" if r == n - 1 else "",
                ylabel="Height, km" if c == 0 else "",
            )
            ax.fill_between([lo, hi], -100, 0, color="#00a651", alpha=0.6, lw=0, zorder=4)
            ax.text((lo + hi) / 2, -52, f"auroral oval: {count} rays", ha="center",
                    va="center", fontsize=9, fontweight="bold", zorder=5)
            if r == 0:
                name = "Base" if iono == "base" else "Eclipse"
                ax.set_title(f"Model: GITM [{name}] / fir-07", fontsize=13,
                             fontweight="bold", loc="left")
    grid.save(path)
    grid.close()
    return path


if __name__ == "__main__":
    jobs = [([(f, (8, 0)) for f in FREQS], f"{OUT}/Figure07_rays_draft.png")]
    jobs += [([(f, t) for t in TIMES], f"{OUT}/FigureS_rays_{f}MHz_draft.png") for f in FREQS]
    with ProcessPoolExecutor(6) as pool:
        for p in pool.map(figure, *zip(*jobs)):
            print(p)
