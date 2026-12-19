"""3-D view of one 2-D PHaRLAP run: GITM curtain and rays along FIR beam 7, on a map with
eclipse obscuration (300 km) and the DMSP F17 auroral boundaries.

    python plot_3d_supp.py [--time 08:00] [--freq 12.2] [--iono eclipse]
"""

import argparse
import datetime as dt
import os

import cartopy.io.shapereader as shpreader
import ephem
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pydarn
import shapely
from matplotlib import cm, colors
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: F401
from scipy.interpolate import RegularGridInterpolator
from scipy.io import loadmat
from shapely.ops import unary_union

import common

HERE = os.path.dirname(os.path.abspath(__file__))
RE = 6371.0
VEX = 2.5  # vertical exaggeration
RMAX, ZMAX = 4500.0, 600.0
MAG, OVAL = "#d4009b", "#007a3d"

p = argparse.ArgumentParser()
p.add_argument("--time", default="08:00")
p.add_argument("--freq", type=float, default=12.2)
p.add_argument("--iono", default="eclipse", choices=["base", "eclipse"])
a = p.parse_args()
time = dt.datetime.fromisoformat(f"2021-12-04T{a.time}")
run = common.folder(a.iono, a.freq)


def unit(lat, lon):
    lat, lon = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)


def latlon(u):
    return np.degrees(np.arcsin(np.clip(u[..., 2], -1, 1))), np.degrees(np.arctan2(u[..., 1], u[..., 0]))


# ---------------------------------------------------------------- beam-aligned geometry
bearing = loadmat(f"{run}/bearing.mat")
dist, heights = bearing["dist"].ravel(), bearing["heights"].ravel()
U = unit(bearing["lat"].ravel(), bearing["lon"].ravel())
u0 = U[0]
t0 = U[10] - (U[10] @ u0) * u0
t0 /= np.linalg.norm(t0)
nrm = np.cross(u0, t0)  # left of the direction of travel


def point(s, w=0.0):
    """Unit vectors at s km along the beam track and w km to its left."""
    s, w = np.broadcast_arrays(np.asarray(s, float) / RE, np.asarray(w, float) / RE)
    along = np.cos(s)[..., None] * u0 + np.sin(s)[..., None] * t0
    return np.cos(w)[..., None] * along + np.sin(w)[..., None] * nrm


def beam_coords(u):
    return RE * np.arctan2(u @ t0, u @ u0), RE * np.arcsin(np.clip(u @ nrm, -1, 1))


assert np.abs(latlon(point(dist[50]))[0] - bearing["lat"].ravel()[50]) < 0.2

SMID = 2200.0
ez = point(SMID)
ex = -np.sin(SMID / RE) * u0 + np.cos(SMID / RE) * t0


def xyz(u, alt=0.0):
    u = np.asarray(u)
    r = RE + VEX * np.asarray(alt, float)
    r = np.broadcast_to(r, u.shape[:-1])
    return r * (u @ ex), r * (u @ nrm), r * (u @ ez) - RE


# ---------------------------------------------------------------- ground: land + obscuration
S0, S1, W = -350.0, 4800.0, 1700.0


def obscuration(u, when):
    """Fraction of the solar disc covered, seen from 300 km altitude."""
    obs = ephem.Observer()
    lat, lon = latlon(u)
    obs.lat, obs.lon = str(float(lat)), str(float(lon))
    obs.elevation, obs.pressure, obs.date = 300e3, 0, when
    sun, moon = ephem.Sun(obs), ephem.Moon(obs)
    if np.degrees(sun.alt) < -17.5:  # Sun hidden by the Earth even at 300 km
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


sc, wc = np.arange(S0, S1 + 80, 80.0), np.arange(-W, W + 80, 80.0)
Uc = point(*np.meshgrid(sc, wc, indexing="ij"))
obsc = np.array([[obscuration(u, time) for u in row] for row in Uc])

sg, wg = np.arange(S0, S1 + 1, 16.0), np.arange(-W, W + 1, 16.0)
Sg, Wg = np.meshgrid(sg, wg, indexing="ij")
Ug = point(Sg, Wg)
glat, glon = latlon(Ug)


def natural_earth(cat, name):
    return list(shpreader.Reader(shpreader.natural_earth("50m", cat, name)).geometries())


land = unary_union(natural_earth("physical", "land"))
shapely.prepare(land)
is_land = shapely.contains_xy(land, glon, glat)
base_rgb = np.where(is_land[..., None], colors.to_rgb("#c4c4c4"), colors.to_rgb("#eef4f8"))
levels = np.arange(0, 1.01, 0.1)
cmap_o = plt.get_cmap("YlOrBr", 10)
norm_o = colors.BoundaryNorm(levels, cmap_o.N)
og = RegularGridInterpolator((sc, wc), obsc)((Sg, Wg))
shade = cmap_o(norm_o(og))[..., :3]
alpha = np.where(og > 0.02, 0.6, 0.0)[..., None]
ground = np.clip((1 - alpha) * base_rgb + alpha * shade, 0, 1)

plt.rcParams.update({"font.family": "serif", "font.size": 15})
fig = plt.figure(figsize=(16, 10.5))
ax = fig.add_axes([-0.17, -0.27, 1.2, 1.5], projection="3d", computed_zorder=False)
gx, gy, gz = xyz(Ug)
ax.plot_surface(gx, gy, gz, facecolors=ground, rstride=1, cstride=1, linewidth=0,
                antialiased=False, shade=False, zorder=0).set_rasterized(True)


def ground_line(lat, lon, alt=3.0, **kw):
    """Draw a lat/lon polyline on the ground, clipped to the map."""
    u = unit(lat, lon)
    s, w = beam_coords(u)
    inside = (s >= S0) & (s <= S1) & (np.abs(w) <= W)
    x, y, z = [np.where(inside, v, np.nan) for v in xyz(u, alt)]
    ax.plot(x, y, z, **kw)


for g in natural_earth("physical", "coastline"):
    for ln in getattr(g, "geoms", [g]):
        c = np.array(ln.coords)
        ground_line(c[:, 1], c[:, 0], color="#666666", lw=0.7, zorder=1)
for latg in range(-80, -40, 10):
    lo = np.linspace(-180, 180, 721)
    ground_line(np.full_like(lo, latg), lo, color="#7f9ab3", lw=0.7, ls=":", zorder=1)

for lat, lon in common.oval_edges():
    ground_line(np.r_[lat, lat[0]], np.r_[lon, lon[0]], 6.0, color=OVAL, lw=2.8, zorder=2)

# ---------------------------------------------------------------- field of view
hw = [v.hardware_info for v in pydarn.SuperDARNRadars.radars.values()
      if v.hardware_info.abbrev == "fir"][0]
rlat, rlon = hw.geographic.lat, hw.geographic.lon


def destination(az, d):
    la, lo, th = np.radians(rlat), np.radians(rlon), np.radians(az)
    dl = np.asarray(d, float) / RE
    la2 = np.arcsin(np.sin(la) * np.cos(dl) + np.cos(la) * np.sin(dl) * np.cos(th))
    lo2 = lo + np.arctan2(np.sin(th) * np.sin(dl) * np.cos(la), np.cos(dl) - np.sin(la) * np.sin(la2))
    la2, lo2 = np.broadcast_arrays(np.degrees(la2), (np.degrees(lo2) + 180) % 360 - 180)
    return la2, lo2


sep, bore, nb = hw.beam_separation, hw.boresight.physical, hw.beams
az_lo, az_hi = bore - nb / 2 * sep, bore + nb / 2 * sep
for az in (az_lo, az_hi):
    ground_line(*destination(az, np.linspace(180, 3555, 80)), color=MAG, lw=1.4, zorder=3)
for d in (180.0, 3555.0):
    ground_line(*destination(np.linspace(az_lo, az_hi, 80), d), color=MAG, lw=1.4, zorder=3)
s_line = np.linspace(0, RMAX, 200)
ax.plot(*xyz(point(s_line), 5.0), color=MAG, lw=3.0, zorder=3)

# ---------------------------------------------------------------- curtain
ne = loadmat(f"{run}/{time:%H.%M}.mat")["ne"]  # cm^-3, (height, range)
assert ne.shape == (heights.size, dist.size)
print(f"log10 Ne along beam: {np.log10(ne.min()):.2f} to {np.log10(ne.max()):.2f}")
s_c, z_c = np.arange(0, RMAX + 1, 20.0), np.arange(heights[0], ZMAX, 4.0)
Zc, Sc = np.meshgrid(z_c, s_c)
lne = np.log10(np.clip(RegularGridInterpolator((heights, dist), ne)((Zc, Sc)), 1e3, None))
cmap_n = colors.LinearSegmentedColormap.from_list(
    "ne", ["#0b0b8c", "#0a4fd0", "#0a8c9e", "#1f9e4a", "#7cc242", "#e8e01a", "#fffbd2"])
norm_n = colors.Normalize(3.0, 6.0)
face = cmap_n(norm_n(lne))
face[..., 3] = 0.85
cx, cy, cz = xyz(point(Sc), Zc)
ax.plot_surface(cx, cy, cz, facecolors=face, rstride=1, cstride=1, linewidth=0,
                antialiased=False, shade=False, zorder=4).set_rasterized(True)
for zz in (0.0, ZMAX):
    ax.plot(*xyz(point(s_line), zz), color="k", lw=0.8, zorder=5)
for ss in (0.0, RMAX):
    ax.plot(*xyz(point(np.full(2, ss)), [0, ZMAX]), color="k", lw=0.8, zorder=5)
lo_s, hi_s = common.oval_interval()
for ss in (lo_s, hi_s):
    ax.plot(*xyz(point(np.full(2, ss)), [0, ZMAX]), color=OVAL, lw=2.2, ls="--", zorder=8)

# ---------------------------------------------------------------- rays
m = loadmat(f"{run}/{time:%H%M}_rt.mat")
ground_hits, oval_hits = [], []
for i in range(m["ray_data"].shape[1]):
    data, path = m["ray_data"][0, i], m["ray_path_data"][0, i]
    labels = data["ray_label"].ravel().astype(int)
    s, z = path["ground_range"].ravel(), path["height"].ravel()
    hop15 = labels[0] == 1 and z[-1] > 100
    if hop15 and labels[-1] == -1 and lo_s <= s[-1] <= hi_s:
        oval_hits.append((s[-1], z[-1]))
    if i % 10:  # draw every 10th ray (1 deg); all oval hits get a marker
        continue
    if labels[0] == 1:
        ground_hits.append(data["ground_range"].ravel()[0])
    keep = (s <= RMAX) & (z <= ZMAX)
    if not keep.all():
        k = np.argmin(keep)
        s, z = s[:k], z[:k]
    if hop15:
        style = dict(color="white", lw=1.0, alpha=0.95, zorder=7)
    elif labels[0] == -1:
        style = dict(color="#ff7f0e", lw=0.9, alpha=0.9, zorder=6)
    else:
        style = dict(color="#2b2b2b", lw=0.8, alpha=0.75, zorder=6)
    ax.plot(*xyz(point(s), z), **style)

g = np.array([v for v in ground_hits if v <= RMAX])
ax.scatter(*xyz(point(g), 8.0), s=30, c="gold", edgecolors="k", linewidths=0.6, zorder=9,
           depthshade=False)
if oval_hits:
    s, z = np.array(oval_hits).T
    ax.scatter(*xyz(point(s), z), s=26, c="red", marker="D", edgecolors="k", linewidths=0.4,
               zorder=10, depthshade=False)
print(f"1.5-hop backscatter points over the oval: {len(oval_hits)}")

# ---------------------------------------------------------------- labels
ax.scatter(*xyz(u0), s=170, marker="^", c="k", edgecolors="white", zorder=11, depthshade=False)
x, y, z = xyz(u0)
ax.text(x, y, z - 150, "FIR", fontsize=15, fontweight="bold", ha="center", va="top", zorder=11)
for h in (100, 200, 300, 400, 500):
    ax.text(*xyz(u0, h), f"{h} km ", ha="right", va="center", fontsize=10, zorder=11)
for d in range(1000, int(RMAX) + 1, 1000):
    x, y, z = xyz(point(d))
    ax.text(x, y, z - 90, f"{d}", ha="center", va="top", fontsize=10, zorder=11)

ax.set_axis_off()
ax.set_xlim(gx.min(), gx.max())
ax.set_ylim(gy.min(), gy.max())
zlo, zhi = gz.min(), ZMAX * VEX
ax.set_zlim(zlo, zhi)
ax.set_box_aspect((np.ptp(gx), np.ptp(gy), zhi - zlo), zoom=1.0)
ax.view_init(24, -72)

cax1 = fig.add_axes([0.875, 0.55, 0.016, 0.33])
fig.colorbar(cm.ScalarMappable(norm_n, cmap_n), cax=cax1).set_label(r"log$_{10}$ N$_e$ (cm$^{-3}$)")
cax2 = fig.add_axes([0.875, 0.12, 0.016, 0.33])
fig.colorbar(cm.ScalarMappable(norm_o, cmap_o), cax=cax2).set_label("Solar obscuration at 300 km")

name = "eclipse" if a.iono == "eclipse" else "base"
fig.text(0.03, 0.95, f"Falkland Islands (FIR) beam 7  ·  {a.freq} MHz  ·  {time:%Y-%m-%d %H:%M} UT",
         fontsize=18, fontweight="bold")
fig.text(0.03, 0.915, f"GITM {name} ionosphere; PHaRLAP 2-D ray trace, elevations 5–40°. "
         f"Vertical scale ×{VEX:g}.", fontsize=12)
leg = [plt.Line2D([], [], color="#2b2b2b", lw=1.2, label="ground-scatter rays"),
       plt.Line2D([], [], color="white", lw=1.8, label="1.5-hop rays"),
       plt.Line2D([], [], color="#ff7f0e", lw=1.4, label="one-hop backscatter rays"),
       plt.Line2D([], [], ls="", marker="o", mfc="gold", mec="k", label="model ground scatter"),
       plt.Line2D([], [], ls="", marker="D", mfc="red", mec="k", label="1.5-hop backscatter in oval"),
       plt.Line2D([], [], color=OVAL, lw=2.8, label="auroral boundaries (DMSP F17)"),
       plt.Line2D([], [], color=MAG, lw=2.4, label="FOV / beam 7")]
lg = fig.legend(handles=leg, loc="lower left", bbox_to_anchor=(0.02, 0.02), fontsize=11,
                frameon=True, framealpha=0.95)
lg.get_frame().set_facecolor("#6a6a6a")
for t in lg.get_texts():
    t.set_color("white")

out = f"{HERE}/../figures_out/FigureS_3d_{a.freq}MHz_{a.iono}_{time:%H%M}_draft.png"
fig.savefig(out, dpi=200)
print(out)
