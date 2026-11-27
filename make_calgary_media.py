"""Visuals and checks for the Calgary 2013 TELEMAC run (after run_calgary.py).

Usage:
    python make_calgary_media.py
Writes media/calgary_*.png|mp4|gif|csv
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.colors import LightSource, PowerNorm
from matplotlib.tri import LinearTriInterpolator
from shapely.geometry import Point

from chi_demo.anim import save_animation
from chi_demo.calgary import STATIONS, build_model, to_utm
from chi_demo.telemac_io import load_results

START = pd.Timestamp("2013-06-19 00:00")
PLACES = {"Downtown": (-114.066, 51.049), "Stampede Park": (-114.056, 51.037),
          "Bowness": (-114.215, 51.088), "Inglewood": (-114.025, 51.035)}
VMAX, DRY = 6.0, 0.10
SERIES = {"05BH008": "#257de0", "05BJ001": "#f47230", "05BH004": "#00b894"}


def hillshade(ax, model, extent_pad=0):
    x0, x1, y0, y1 = model.x.min(), model.x.max(), model.y.min(), model.y.max()
    nx = 900
    ny = int(nx * (y1 - y0) / (x1 - x0))
    gx, gy = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(y0, y1, ny))
    from matplotlib.tri import Triangulation
    tri = Triangulation(model.x, model.y, model.triangles)
    z = LinearTriInterpolator(tri, model.bottom)(gx, gy)
    shade = LightSource(315, 45).hillshade(z.filled(np.nan), vert_exag=4,
                                           dx=(x1 - x0) / nx, dy=(y1 - y0) / ny)
    ax.imshow(np.ma.masked_where(z.mask, shade), extent=(x0, x1, y0, y1), origin="lower",
              cmap="gray", vmin=0, vmax=1, zorder=0)


def decorate(ax, model):
    for name, (lon, lat) in PLACES.items():
        x, y = to_utm(lon, lat)
        ax.annotate(name, (x, y), fontsize=9, weight="bold", color="#191919", zorder=6,
                    bbox=dict(fc="white", ec="none", alpha=0.7, pad=1.5))
    for st, col in SERIES.items():
        x, y = to_utm(*STATIONS[st][:2])
        ax.plot(x, y, "o", ms=8, color=col, mec="white", mew=2, zorder=7)
    x1, y0 = model.x.max(), model.y.min()
    ax.plot([x1 - 3500, x1 - 1500], [y0 + 600, y0 + 600], color="#191919", lw=4, zorder=7)
    ax.text(x1 - 2500, y0 + 800, "2 km", ha="center", fontsize=9, zorder=7)
    ax.set_aspect("equal")
    ax.set_xticks([]), ax.set_yticks([])


def section_flux(res, model, station, half=700, n=200):
    """Discharge through a cross-section at a station: integral of h (u . n) ds."""
    sx, sy = to_utm(*STATIONS[station][:2])
    s = model.bow.project(Point(sx, sy))
    p0 = np.array(model.bow.interpolate(s - 50).coords[0])
    p1 = np.array(model.bow.interpolate(s + 50).coords[0])
    t = (p1 - p0) / np.linalg.norm(p1 - p0)            # flow direction
    nrm = np.array([-t[1], t[0]])
    c = np.array(model.bow.interpolate(s).coords[0])
    pts = c + np.linspace(-half, half, n)[:, None] * nrm
    ds = 2 * half / (n - 1)
    tri = res.triangulation()
    q, wse = [], []
    for k in range(len(res.times_s)):
        h = LinearTriInterpolator(tri, res.depth[k])(pts[:, 0], pts[:, 1]).filled(0)
        u = LinearTriInterpolator(tri, res.u[k])(pts[:, 0], pts[:, 1]).filled(0)
        v = LinearTriInterpolator(tri, res.v[k])(pts[:, 0], pts[:, 1]).filled(0)
        q.append(float(np.sum(h * (u * t[0] + v * t[1])) * ds))
        wse.append(float(LinearTriInterpolator(tri, res.depth[k] + res.bottom)(*c)))
    return np.array(q), np.array(wse)


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    c = cfg["calgary"]
    media = Path(cfg["paths"]["media_dir"])
    case = Path(c["case_dir"])
    model = build_model(c["raw_dir"])
    res = load_results(case / "r2d_calgary.slf")
    times = START + pd.to_timedelta(res.times_s, unit="s")
    flows = pd.read_csv(c["flows_csv"])
    flows["time"] = pd.to_datetime(flows.date) + pd.Timedelta(hours=12)

    # ---- flood statistics -------------------------------------------------
    xt, yt = res.x[res.triangles], res.y[res.triangles]
    area = 0.5 * np.abs((xt[:, 1] - xt[:, 0]) * (yt[:, 2] - yt[:, 0])
                        - (xt[:, 2] - xt[:, 0]) * (yt[:, 1] - yt[:, 0]))
    hmax = res.depth.max(axis=0)
    land = model.depth0 < 0.05                                  # not river at base flow
    flooded = (hmax[res.triangles].mean(1) > 0.15) & land[res.triangles].all(1)
    k_peak = int(np.argmax(res.depth.sum(axis=1)))

    # ---- validation at Bow at Calgary (05BH004) ----------------------------
    q_mod, wse_mod = section_flux(res, model, "05BH004")
    obs = flows[flows.station == "05BH004"].set_index("time")
    after = times >= START + pd.Timedelta(hours=18)          # skip spin-up
    base = wse_mod[np.argmin(np.abs(times - pd.Timestamp("2013-06-19 18:00")))]
    obs_base = obs.loc["2013-06-19 12:00", "level_m"]
    daily = pd.Series(q_mod, index=times)[after].resample("D").mean()
    daily.index = daily.index + pd.Timedelta(hours=12)
    stats = {
        "flooded_land_km2": round(float(area[flooded].sum() / 1e6), 2),
        "max_depth_m": round(float(hmax.max()), 2),
        "peak_time": str(times[k_peak]),
        "model_peak_q_05BH004_m3s": round(float(q_mod[after].max())),
        "obs_daily_peak_q_05BH004_m3s": float(obs.discharge_m3s.max()),
        "obs_instant_peak_q_05BH004_m3s": 1840.0,
        "model_stage_rise_m": round(float(wse_mod[after].max() - base), 2),
        "obs_daily_stage_rise_m": round(float(obs.level_m.max() - obs_base), 2),
        **json.loads((case / "calgary_summary.json").read_text()),
    }
    (media / "calgary_stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats, indent=2))

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150)
    a1.plot(times, q_mod, color="#00b894", lw=2, label="TELEMAC (section flux)")
    a1.plot(obs.index, obs.discharge_m3s, "s", color="#191919", ms=6, label="WSC daily mean")
    a1.plot(pd.Timestamp("2013-06-21 02:45"), 1840, "*", color="#ec4647", ms=14, label="WSC instantaneous peak")
    a1.set_ylabel("Discharge (m³/s)")
    a1.set_title("Bow River at Calgary (05BH004): discharge", fontsize=10, loc="left")
    a2.plot(times, wse_mod - base, color="#00b894", lw=2, label="TELEMAC")
    a2.plot(obs.index, obs.level_m - obs_base, "s", color="#191919", ms=6, label="WSC daily mean")
    a2.set_ylabel("Stage rise above 19 June (m)")
    a2.set_title("Bow River at Calgary (05BH004): water level rise", fontsize=10, loc="left")
    for a in (a1, a2):
        a.set_xlim(START + pd.Timedelta(hours=12), times[-1])
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", color="#e5e5e5")
        a.legend(frameon=False, fontsize=8)
        a.tick_params(axis="x", labelsize=8, rotation=30)
    fig.tight_layout()
    fig.savefig(media / "calgary_validation.png")
    plt.close(fig)

    # ---- maximum depth map ------------------------------------------------
    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad(alpha=0)
    norm = PowerNorm(0.6, vmin=0, vmax=VMAX)
    fig, ax = plt.subplots(figsize=(11, 8.5), dpi=150)
    hillshade(ax, model)
    pc = ax.tripcolor(res.triangulation(), np.zeros(len(res.triangles)),
                      cmap=cmap, norm=norm, alpha=0.9, zorder=1)
    pc.set_array(np.ma.masked_less(hmax[res.triangles].mean(1), DRY))   # mask must be set after creation
    decorate(ax, model)
    fig.colorbar(pc, ax=ax, shrink=0.7).set_label("Maximum water depth (m)")
    ax.set_title(f"Calgary, June 2013: maximum flood depth, openTELEMAC-2D\n"
                 f"{stats['flooded_land_km2']} km² of land flooded deeper than 15 cm · "
                 f"Copernicus GLO-30 DEM, WSC inflows", fontsize=11, loc="left")
    fig.savefig(media / "calgary_maxdepth.png", bbox_inches="tight")
    plt.close(fig)
    print("  wrote calgary_maxdepth.png, calgary_validation.png")

    # ---- animation: map + inflow hydrographs ------------------------------
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    ax = fig.add_axes([0.01, 0.02, 0.62, 0.9])
    hillshade(ax, model)
    layer = ax.tripcolor(res.triangulation(), np.zeros(len(res.triangles)), cmap=cmap,
                         norm=norm, alpha=0.9, zorder=1)
    decorate(ax, model)
    cax = fig.add_axes([0.05, 0.08, 0.2, 0.02])
    fig.colorbar(layer, cax=cax, orientation="horizontal").set_label("Water depth (m)", fontsize=8)
    clock = fig.text(0.01, 0.95, "", fontsize=14, weight="bold")
    axh = fig.add_axes([0.68, 0.3, 0.3, 0.45])
    for st, col in SERIES.items():
        d = flows[flows.station == st]
        axh.plot(d.time, d.discharge_m3s, "-o", color=col, ms=4, lw=2, label=f"{st} {STATIONS[st][2]}")
    axh.set_xlim(times[0], times[-1])
    axh.set_ylabel("Daily mean discharge (m³/s)", fontsize=9)
    axh.tick_params(labelsize=8)
    axh.tick_params(axis="x", rotation=30)
    axh.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.28))
    axh.spines[["top", "right"]].set_visible(False)
    cursor = axh.axvline(times[0], color="#191919", lw=1.2)
    fig.text(0.68, 0.8, "Water Survey of Canada inflows", fontsize=10, weight="bold")

    def update(i):
        layer.set_array(np.ma.masked_less(res.depth[i][res.triangles].mean(1), DRY))
        cursor.set_xdata([times[i]])
        clock.set_text(f"Calgary flood, {times[i]:%a %d %b %Y %H:%M} (MDT)")

    save_animation(fig, update, len(times), [media / "calgary_flood.mp4"],   # GIF would be ~26 MB
                   fps=12, dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
