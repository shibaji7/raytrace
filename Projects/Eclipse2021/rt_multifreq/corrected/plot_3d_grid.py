"""5 x 2 version (main-manuscript Fig. 7) of plot_3d_supp.py: rows are frequencies, columns are the GITM base and eclipse
runs at 08:15 UT (or at HH:MM given as the first argument), with the percentage change in 1.5-hop echoes (ray counts) over the auroral oval.

Each panel is rendered on its own, cropped with one common box, and pasted pixel for pixel.
"""

import datetime as dt
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import cartopy.io.shapereader as shpreader
import ephem
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pydarn
import shapely
from matplotlib import cm, colors
from mpl_toolkits.mplot3d import proj3d
from scipy.interpolate import RegularGridInterpolator
from scipy.io import loadmat
from shapely.ops import unary_union

import common

HERE = os.path.dirname(os.path.abspath(__file__))
FREQS = [10.5, 12.0, 12.2, 13.5, 15.5]
DEFAULT_TIME = "08:15"
TIME_UT = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_TIME
TIME = dt.datetime(2021, 12, 4, *map(int, TIME_UT.split(":")))
RE, VEX = 6371.0, 2.5
RMAX, ZMAX = 4500.0, 600.0
S0, S1, W = -350.0, 4800.0, 1700.0
FOV, OVAL = "#4d4d4d", "#e66100"
HOP15, HOP1, OTHER, ECHO = "#006400", "#bf00bf", "#000000", "#32cd32"
CMAP_N = plt.get_cmap("Reds")  # plasma frequency (Fig. 6 colormap, wider range)
NORM_N = colors.Normalize(3.0, 6.0)
CMAP_O = plt.get_cmap("Blues", 10)
NORM_O = colors.BoundaryNorm(np.arange(0, 1.01, 0.1), CMAP_O.N)
PANEL_DPI = 106
ECHO_STEP = 3  # every third echo ray is drawn, with its diamond
PAGE_W = 6.7  # inches (17 cm journal page); outer font sizes are print sizes
plt.rcParams.update({"font.family": "serif"})


def unit(lat, lon):
    lat, lon = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)


def latlon(u):
    return np.degrees(np.arcsin(np.clip(u[..., 2], -1, 1))), np.degrees(np.arctan2(u[..., 1], u[..., 0]))


# ---------------------------------------------------------------- beam-aligned geometry
bearing = loadmat(f"{common.folder('base', 12.2)}/bearing.mat")
dist, heights = bearing["dist"].ravel(), bearing["heights"].ravel()
U = unit(bearing["lat"].ravel(), bearing["lon"].ravel())
u0 = U[0]
t0 = U[10] - (U[10] @ u0) * u0
t0 /= np.linalg.norm(t0)
nrm = np.cross(u0, t0)


def point(s, w=0.0):
    s, w = np.broadcast_arrays(np.asarray(s, float) / RE, np.asarray(w, float) / RE)
    along = np.cos(s)[..., None] * u0 + np.sin(s)[..., None] * t0
    return np.cos(w)[..., None] * along + np.sin(w)[..., None] * nrm


ez = point(2200.0)
ex = -np.sin(2200.0 / RE) * u0 + np.cos(2200.0 / RE) * t0


def xyz(u, alt=0.0):
    u = np.asarray(u)
    r = np.broadcast_to(RE + VEX * np.asarray(alt, float), u.shape[:-1])
    return r * (u @ ex), r * (u @ nrm), r * (u @ ez) - RE


# ---------------------------------------------------------------- ground, computed once
def obscuration(u):
    """Fraction of the solar disc covered at TIME, seen from 300 km altitude."""
    obs = ephem.Observer()
    lat, lon = latlon(u)
    obs.lat, obs.lon = str(float(lat)), str(float(lon))
    obs.elevation, obs.pressure, obs.date = 300e3, 0, TIME
    sun, moon = ephem.Sun(obs), ephem.Moon(obs)
    if np.degrees(sun.alt) < -17.5:
        return 0.0
    rs, rm = np.radians(sun.size / 7200), np.radians(moon.size / 7200)
    d = float(ephem.separation((sun.az, sun.alt), (moon.az, moon.alt)))
    if d >= rs + rm:
        return 0.0
    if d <= abs(rm - rs):
        return min(1.0, (rm / rs) ** 2)
    a1 = np.arccos((d**2 + rs**2 - rm**2) / (2 * d * rs))
    a2 = np.arccos((d**2 + rm**2 - rs**2) / (2 * d * rm))
    tri = 0.5 * np.sqrt((-d + rs + rm) * (d + rs - rm) * (d - rs + rm) * (d + rs + rm))
    return (rs**2 * a1 + rm**2 * a2 - tri) / (np.pi * rs**2)


def natural_earth(cat, name):
    return list(shpreader.Reader(shpreader.natural_earth("50m", cat, name)).geometries())


sc, wc = np.arange(S0, S1 + 80, 80.0), np.arange(-W, W + 80, 80.0)
obsc = np.array([[obscuration(u) for u in row] for row in point(*np.meshgrid(sc, wc, indexing="ij"))])
Sg, Wg = np.meshgrid(np.arange(S0, S1 + 1, 16.0), np.arange(-W, W + 1, 16.0), indexing="ij")
Ug = point(Sg, Wg)
glat, glon = latlon(Ug)
land = unary_union(natural_earth("physical", "land"))
shapely.prepare(land)
base_rgb = np.where(shapely.contains_xy(land, glon, glat)[..., None],
                    colors.to_rgb("#c4c4c4"), colors.to_rgb("#f7f7f7"))
og = RegularGridInterpolator((sc, wc), obsc)((Sg, Wg))
alpha = np.where(og > 0.02, 0.75, 0.0)[..., None]
GROUND = {"base": base_rgb,
          "eclipse": np.clip((1 - alpha) * base_rgb + alpha * CMAP_O(NORM_O(og))[..., :3], 0, 1)}
COAST = [np.array(ln.coords) for g in natural_earth("physical", "coastline")
         for ln in getattr(g, "geoms", [g])]
OVALS = common.oval_edges()
LO_S, HI_S = common.oval_interval()
HW = [v.hardware_info for v in pydarn.SuperDARNRadars.radars.values()
      if v.hardware_info.abbrev == "fir"][0]


def destination(az, d):
    la, lo = np.radians(HW.geographic.lat), np.radians(HW.geographic.lon)
    th, dl = np.radians(az), np.asarray(d, float) / RE
    la2 = np.arcsin(np.sin(la) * np.cos(dl) + np.cos(la) * np.sin(dl) * np.cos(th))
    lo2 = lo + np.arctan2(np.sin(th) * np.sin(dl) * np.cos(la), np.cos(dl) - np.sin(la) * np.sin(la2))
    return np.broadcast_arrays(np.degrees(la2), (np.degrees(lo2) + 180) % 360 - 180)


# ---------------------------------------------------------------- one panel
def panel(job):
    """Return (RGB pixels, number of 1.5-hop echoes over the oval, lowest row of the FOV)."""
    freq, iono = job
    run = common.folder(iono, freq)
    fig = plt.figure(figsize=(20, 14), dpi=PANEL_DPI)
    side = 15.75
    ax = fig.add_axes([(10 - side / 2) / 20, (7.5 - side / 2) / 14, side / 20, side / 14],
                      projection="3d", computed_zorder=False)
    ax.patch.set_alpha(0)
    gx, gy, gz = xyz(Ug)
    ax.plot_surface(gx, gy, gz, facecolors=GROUND[iono], rstride=1, cstride=1, linewidth=0,
                    antialiased=False, shade=False, zorder=0)

    def ground_line(lat, lon, alt=3.0, **kw):
        u = unit(lat, lon)
        s = RE * np.arctan2(u @ t0, u @ u0)
        w = RE * np.arcsin(np.clip(u @ nrm, -1, 1))
        inside = (s >= S0) & (s <= S1) & (np.abs(w) <= W)
        ax.plot(*[np.where(inside, v, np.nan) for v in xyz(u, alt)], **kw)

    for c in COAST:
        ground_line(c[:, 1], c[:, 0], color="#555555", lw=1.4, zorder=1)
    for latg in range(-80, -40, 10):
        lo = np.linspace(-180, 180, 721)
        ground_line(np.full_like(lo, latg), lo, color="#8c8c8c", lw=1.4, ls=":", zorder=1)
    for lat, lon in OVALS:
        ground_line(np.r_[lat, lat[0]], np.r_[lon, lon[0]], 6.0, color=OVAL, lw=5.0, zorder=2)

    sep, bore, nb = HW.beam_separation, HW.boresight.physical, HW.beams
    az_lo, az_hi = bore - nb / 2 * sep, bore + nb / 2 * sep
    for az in (az_lo, az_hi):
        ground_line(*destination(az, np.linspace(180, 3555, 80)), color=FOV, lw=3.0, zorder=3)
    for d in (180.0, 3555.0):
        ground_line(*destination(np.linspace(az_lo, az_hi, 80), d), color=FOV, lw=3.0, zorder=3)
    s_line = np.linspace(0, RMAX, 200)
    ax.plot(*xyz(point(s_line), 5.0), color=FOV, lw=5.0, zorder=3)

    ne = loadmat(f"{run}/{TIME:%H.%M}.mat")["ne"]
    s_c, z_c = np.arange(0, RMAX + 1, 20.0), np.arange(heights[0], ZMAX, 4.0)
    Zc, Sc = np.meshgrid(z_c, s_c)
    pf = np.sqrt(80.6164e-6 * RegularGridInterpolator((heights, dist), ne)((Zc, Sc)))  # MHz
    face = CMAP_N(NORM_N(pf))
    face[..., 3] = 0.95
    ax.plot_surface(*xyz(point(Sc), Zc), facecolors=face, rstride=1, cstride=1, linewidth=0,
                    antialiased=False, shade=False, zorder=4)
    for zz in (0.0, ZMAX):
        ax.plot(*xyz(point(s_line), zz), color="k", lw=1.7, zorder=5)
    for ss in (0.0, RMAX):
        ax.plot(*xyz(point(np.full(2, ss)), [0, ZMAX]), color="k", lw=1.7, zorder=5)
    for ss in (LO_S, HI_S):
        ax.plot(*xyz(point(np.full(2, ss)), [0, ZMAX]), color=OVAL, lw=4.2, ls="--", zorder=8)

    m = loadmat(f"{run}/{TIME:%H%M}_rt.mat")
    def is_echo(i):
        labels = m["ray_data"][0, i]["ray_label"].ravel()
        path = m["ray_path_data"][0, i]
        return bool(labels[0] == 1 and labels[-1] == -1 and path["height"].ravel()[-1] > 100
                    and LO_S <= path["ground_range"].ravel()[-1] <= HI_S)

    echoes = [i for i in range(m["ray_data"].shape[1]) if is_echo(i)]
    shown = set(echoes[::ECHO_STEP])  # in order of elevation, lowest first

    ground_hits, oval_hits = [], []
    for i in range(m["ray_data"].shape[1]):
        data, path = m["ray_data"][0, i], m["ray_path_data"][0, i]
        labels = data["ray_label"].ravel().astype(int)
        s, z = path["ground_range"].ravel(), path["height"].ravel()
        hop15 = labels[0] == 1 and z[-1] > 100
        echo = i in echoes
        if i in shown:
            oval_hits.append((s[-1], z[-1]))
        # of the echo rays only the chosen ones; of the rest every 10th (1 deg)
        if (i not in shown) if echo else i % 10:
            continue
        # leave out black rays that stop in mid-air inside the plotted curtain
        if not echo and labels[0] != -1 and z[-1] > 100 and np.all((s <= RMAX) & (z <= ZMAX)):
            continue
        if labels[0] == 1:
            ground_hits.append(data["ground_range"].ravel()[0])
        keep = (s <= RMAX) & (z <= ZMAX)
        assert keep.all() or not echo, "an echo ray would be cut short of its marker"
        if not keep.all():
            k = np.argmin(keep)
            s, z = s[:k], z[:k]
        if echo:
            style = dict(color=HOP15, lw=2.4, alpha=1.0, zorder=7)
        elif labels[0] == -1:
            style = dict(color=HOP1, lw=1.8, alpha=0.75, zorder=6)
        else:
            style = dict(color=OTHER, lw=1.5, alpha=0.45, zorder=6)
        ax.plot(*xyz(point(s), z), **style)

    g = np.array([v for v in ground_hits if v <= RMAX])
    ax.scatter(*xyz(point(g), 8.0), s=120, c="gold", edgecolors="k", linewidths=1.0, zorder=9,
               depthshade=False)
    if oval_hits:
        s, z = np.array(oval_hits).T
        ax.scatter(*xyz(point(s), z), s=130, c=ECHO, marker="D", edgecolors="k", linewidths=0.8,
                   zorder=10, depthshade=False)

    ax.scatter(*xyz(u0), s=600, marker="^", c="k", edgecolors="white", zorder=11, depthshade=False)
    if iono == "base":  # both columns share one geometry, so the axes are labelled once per row
        x, y, z = xyz(u0)
        ax.text(x, y, z - 170, "FIR", fontsize=42, fontweight="bold", ha="center", va="top", zorder=11)
        for h, label in ((200, "200"), (400, "400"), (600, "600 km")):
            ax.text(*xyz(u0, h), f"{label} ", ha="right", va="center", fontsize=36, zorder=11)
        for d in (1000, 2000, 3000, 4000):
            x, y, z = xyz(point(d))
            ax.text(x, y, z - 70, f"{d} km" if d == 4000 else f"{d}", ha="center", va="top", fontsize=36, zorder=11)

    ax.set_axis_off()
    ax.set_xlim(gx.min(), gx.max())
    ax.set_ylim(gy.min(), gy.max())
    zlo, zhi = gz.min(), ZMAX * VEX
    ax.set_zlim(zlo, zhi)
    ax.set_box_aspect((np.ptp(gx), np.ptp(gy), zhi - zlo), zoom=1.0)
    ax.view_init(24, -72)
    fig.canvas.draw()
    pixels = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    # lowest pixel row of the field-of-view outline: the ground below it is cropped away
    lat, lon = destination(np.linspace(az_lo, az_hi, 80), 3555.0)
    px, py, _ = proj3d.proj_transform(*xyz(unit(lat, lon), 3.0), ax.get_proj())
    bottom = int(np.ceil(pixels.shape[0] - ax.transData.transform(np.c_[px, py])[:, 1].min()))
    plt.close(fig)
    assert len(oval_hits) == len(shown)
    return pixels, len(echoes), bottom


# ---------------------------------------------------------------- assembly
def main():
    jobs = [(f, i) for f in FREQS for i in ("base", "eclipse")]
    with ProcessPoolExecutor(4) as pool:
        out = dict(zip(jobs, pool.map(panel, jobs)))

    table = pd.read_csv(f"{HERE}/oval_summary.csv")
    for (f, iono), (_, n, _) in out.items():
        row = table[(table.frequency_MHz == f) & (table.ionosphere == iono) & (table.time_UT == TIME_UT)]
        assert int(row.n_over_oval_F17.iloc[0]) == n, (f, iono, n)

    ink = np.any([(p < 250).any(axis=2) for p, _, _ in out.values()], axis=0)
    rows, cols = np.where(ink)
    assert rows.min() > 0 and cols.min() > 0 and cols.max() < ink.shape[1] - 1, \
        "a panel is clipped at the canvas edge"
    y0, x0, x1 = rows.min(), cols.min(), cols.max() + 1
    y1 = max(v[2] for v in out.values()) + 12
    cw, ch = x1 - x0, y1 - y0

    left, gap, right = 130, 16, 8
    width = left + 2 * cw + gap + right
    DPI = round(width / PAGE_W)
    top, pad, bottom = int(0.25 * DPI), int(0.17 * DPI), int(0.98 * DPI)
    height = top + len(FREQS) * (ch + pad) + bottom
    fig = plt.figure(figsize=(width / DPI, height / DPI), dpi=DPI)

    def text(px, py, s, **kw):  # pixel position measured from the top-left corner
        fig.text(px / width, 1 - py / height, s, zorder=5, **kw)

    for c, name in enumerate(["No eclipse", "Eclipse"]):
        text(left + c * (cw + gap) + cw / 2, top / 2, name, fontsize=11, fontweight="bold",
             ha="center", va="center")

    letters = iter("abcdefghij")
    for r, f in enumerate(FREQS):
        ytop = top + r * (ch + pad)
        text(left / 2, ytop + pad + ch / 2, f"{f} MHz", fontsize=10, fontweight="bold",
             rotation=90, ha="center", va="center")
        nb, ne = out[(f, "base")][1], out[(f, "eclipse")][1]
        for c, iono in enumerate(["base", "eclipse"]):
            xl = left + c * (cw + gap)
            fig.figimage(out[(f, iono)][0][y0:y1, x0:x1], xo=xl, yo=height - ytop - pad - ch,
                         origin="upper", zorder=1)
            letter = next(letters)
            label, color = f"({letter}) N = {nb}", "k"
            if iono == "eclipse":
                pct = 100 * (ne - nb) / nb
                change = f"{pct:+.0f}%" if pct else "0%"
                label = f"({letter}) N = {ne} ({change})"
                color = "#006400" if pct > 0 else "#b22222" if pct < 0 else "k"
            text(xl + cw - 10, ytop + int(0.06 * DPI), label.replace("-", "\u2212"), fontsize=9.5, fontweight="bold", color=color,
                 ha="right", va="top")

    foot = top + len(FREQS) * (ch + pad)

    def bar(px, w, cmap, norm, label, **kw):
        h = int(0.1 * DPI)
        py = foot + int(0.07 * DPI)
        cax = fig.add_axes([px / width, 1 - (py + h) / height, w / width, h / height])
        cb = fig.colorbar(cm.ScalarMappable(norm, cmap), cax=cax, orientation="horizontal", **kw)
        cb.set_label(label, fontsize=9, labelpad=1)
        cb.ax.tick_params(labelsize=8, length=2, pad=1)

    bar(left + int(0.1 * cw), int(0.8 * cw), CMAP_N, NORM_N, r"Plasma frequency, $f_0$ (MHz)", extend="both", ticks=[3, 3.5, 4, 4.5, 5, 5.5, 6])
    bar(left + cw + gap + int(0.1 * cw), int(0.8 * cw), CMAP_O, NORM_O, "Obscuration", alpha=0.75)
    line = plt.Line2D
    leg = [line([], [], color=HOP15, lw=2, label="1.5-hop echo ray"),
           line([], [], color=HOP1, lw=1.8, label="1/2-hop"),
           line([], [], color=OTHER, lw=1.5, alpha=0.5, label="Other rays"),
           line([], [], color=FOV, lw=2.5, label="FOV / beam"),
           line([], [], ls="", marker="D", ms=6, mfc=ECHO, mec="k", label="Echo"),
           line([], [], ls="", marker="o", ms=6, mfc="gold", mec="k", label="Ground reflection"),
           line([], [], color=OVAL, lw=3, label="Auroral oval")]
    fig.legend(handles=leg, loc="lower center", ncol=4, fontsize=9, frameon=True,
               bbox_to_anchor=(0.5, 8 / height), columnspacing=1.4, borderaxespad=0)

    suffix = "" if TIME_UT == DEFAULT_TIME else f"_{TIME:%H%M}"
    path = f"{HERE}/../figures_out/Figure07{suffix}.png"
    fig.savefig(path, dpi=DPI)
    print(path, f"{width}x{height} px, {width / DPI:.2f}x{height / DPI:.2f} in at {DPI} dpi",
          {k: v[1] for k, v in out.items()})


if __name__ == "__main__":
    main()
