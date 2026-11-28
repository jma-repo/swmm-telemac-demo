"""TELEMAC-2D visuals with matplotlib: animated flood map, dashboard, validation."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource, PowerNorm
from matplotlib.tri import LinearTriInterpolator

from chi_demo.anim import save_animation

# Official Malpasset data (from $HOMETEL/examples/telemac2d/malpasset/vnv_malpasset.py):
# gauges P6-P14 of the 1:400 EDF physical model (1964) and their measured
# maximum free-surface elevations (m), plus the dam axis.
GAUGES = {"P6": (4947, 4289), "P7": (5717, 4407), "P8": (6775, 3869), "P9": (7128, 3162),
          "P10": (8585, 3443), "P11": (9674, 3085), "P12": (10939, 3044),
          "P13": (11724, 2810), "P14": (12723, 2485)}
OBSERVED_MAX_WSE = {"P6": 84.2, "P7": 49.1, "P8": 54.0, "P9": 40.2, "P10": 34.9,
                    "P11": 27.4, "P12": 21.5, "P13": 16.1, "P14": 12.9}
DAM = np.array([[4701.18, 4143.10], [4655.5, 4392.10]])
DEPTH_CMAP = "YlGnBu"                       # sequential, perceptually ordered
SERIES_COLOURS = ["#257de0", "#f47230", "#00b894"]
VIEW = dict(xlim=(500, 17800), ylim=(-2400, 6900))    # reservoir, valley and bay


def frame_indices(n_times, max_frames):
    """Evenly sub-sample time steps so the animation has at most max_frames."""
    return np.unique(np.linspace(0, n_times - 1, min(n_times, max_frames)).round().astype(int))


def hillshade_image(res, nx=900):
    """Interpolate the bed onto a regular grid and shade it (for a terrain backdrop)."""
    x0, x1 = res.x.min(), res.x.max()
    y0, y1 = res.y.min(), res.y.max()
    ny = int(nx * (y1 - y0) / (x1 - x0))
    gx, gy = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(y0, y1, ny))
    z = LinearTriInterpolator(res.triangulation(), res.bottom)(gx, gy)
    shade = LightSource(azdeg=315, altdeg=45).hillshade(z.filled(np.nan), vert_exag=3,
                                                       dx=(x1 - x0) / nx, dy=(y1 - y0) / ny)
    shade = np.ma.masked_invalid(np.where(z.mask, np.nan, shade))
    return shade, (x0, x1, y0, y1)


class FloodMap:
    """A map axis with hillshade, a depth layer and velocity arrows that update per frame."""

    def __init__(self, ax, res, cfg, quiver=True):
        self.res, self.cfg, self.ax = res, cfg, ax
        r = cfg["render"]
        if r.get("backdrop") == "satellite":
            from chi_demo.georef import cached_satellite
            ext = (*VIEW["xlim"], *VIEW["ylim"])
            rgb, _ = cached_satellite(res, cfg, ext)
            ax.imshow(rgb, extent=ext, origin="upper", zorder=0)
            ax.text(0.995, 0.005, "Imagery: contains modified Copernicus Sentinel data 2023",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="white", zorder=5)
        else:
            shade, extent = hillshade_image(res)
            ax.imshow(shade, extent=extent, origin="lower", cmap="gray", vmin=0, vmax=1, zorder=0)
        cmap = plt.get_cmap(DEPTH_CMAP).copy()
        cmap.set_bad(alpha=0)                                    # dry cells transparent
        self.depth = ax.tripcolor(res.triangulation(), np.zeros(len(res.triangles)),
                                  cmap=cmap, alpha=0.9, zorder=1,
                                  # square-root scale: 1 m floodplain water and 50 m
                                  # gorge water are both visible
                                  norm=PowerNorm(0.5, vmin=r["depth_vmin"], vmax=r["depth_vmax"]))
        ax.plot(DAM[:, 0], DAM[:, 1], color="#ec4647", lw=3, zorder=3)
        ax.annotate("Malpasset dam", DAM[1], xytext=(-10, 12), textcoords="offset points",
                    ha="right", fontsize=9, color="#ec4647", weight="bold",
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5))
        ax.set_aspect("equal")
        ax.set(**VIEW)
        ax.set_xticks([]), ax.set_yticks([])
        self._scale_bar()
        self.quiver = None
        if quiver:
            step = 250.0 * r["quiver_every"] / 12                # grid spacing (m)
            gx, gy = np.meshgrid(np.arange(VIEW["xlim"][0], VIEW["xlim"][1], step),
                                 np.arange(VIEW["ylim"][0], VIEW["ylim"][1], step))
            self.gx, self.gy = gx.ravel(), gy.ravel()
            self.quiver = ax.quiver(self.gx, self.gy, np.zeros_like(self.gx), np.zeros_like(self.gy),
                                    color="white", scale=300, width=0.0022, zorder=2, alpha=0.85)
        self.clock = ax.text(0.015, 0.97, "", transform=ax.transAxes, va="top", fontsize=12,
                             weight="bold", color="#191919",
                             bbox=dict(fc="white", ec="none", alpha=0.8, pad=4))

    def _scale_bar(self, length=2000):
        x0 = VIEW["xlim"][1] - length - 600
        y0 = VIEW["ylim"][0] + 500
        self.ax.plot([x0, x0 + length], [y0, y0], color="white", lw=4, solid_capstyle="butt", zorder=4)
        self.ax.text(x0 + length / 2, y0 + 200, "2 km", ha="center", va="bottom", fontsize=9, zorder=4,
                     color="white", weight="bold")

    def update(self, k):
        res, thr = self.res, self.cfg["render"]["dry_threshold"]
        h_tri = res.depth[k][res.triangles].mean(axis=1)         # one value per triangle
        self.depth.set_array(np.ma.masked_less(h_tri, thr))
        if self.quiver is not None:
            tri = res.triangulation()
            u = LinearTriInterpolator(tri, res.u[k])(self.gx, self.gy).filled(0)
            v = LinearTriInterpolator(tri, res.v[k])(self.gx, self.gy).filled(0)
            h = LinearTriInterpolator(tri, res.depth[k])(self.gx, self.gy).filled(0)
            dry = h < 0.5                                         # masked arrows are not drawn
            self.quiver.set_UVC(np.ma.masked_where(dry, u), np.ma.masked_where(dry, v))
        t = res.times_s[k]
        self.clock.set_text(f"t = {int(t // 60):02d} min {int(t % 60):02d} s")


def flood_map_animation(res, cfg, paths):
    r = cfg["render"]
    fig = plt.figure(figsize=(r["width_px"] / r["dpi"], r["height_px"] / r["dpi"]), dpi=r["dpi"])
    ax = fig.add_axes([0.01, 0.02, 0.86, 0.88])
    fmap = FloodMap(ax, res, cfg)
    cax = fig.add_axes([0.89, 0.15, 0.018, 0.6])
    fig.colorbar(fmap.depth, cax=cax).set_label("Water depth (m)")
    fig.text(0.01, 0.95, "Malpasset dam-break (1959) — openTELEMAC-2D v9.1.2, NERD scheme, 26,000 triangles",
             fontsize=13, weight="bold")
    fig.text(0.01, 0.915, "Water depth on the unstructured mesh, hillshaded terrain, white arrows = depth-averaged velocity",
             fontsize=10, color="#555")
    frames = frame_indices(len(res.times_s), r["max_frames"])
    save_animation(fig, lambda i: fmap.update(frames[i]), len(frames), paths, fps=r["fps"], dpi=r["dpi"])
    plt.close(fig)


def dashboard_animation(res, cfg, paths):
    """Map on the left, water level at observation points on the right, synced cursor."""
    r = cfg["render"]
    pts = cfg["telemac"]["observation_points"]
    fig = plt.figure(figsize=(r["width_px"] / r["dpi"], r["height_px"] / r["dpi"]), dpi=r["dpi"])
    ax = fig.add_axes([0.01, 0.08, 0.56, 0.80])
    fmap = FloodMap(ax, res, cfg, quiver=False)
    cax = fig.add_axes([0.08, 0.13, 0.15, 0.02])
    fig.colorbar(fmap.depth, cax=cax, orientation="horizontal").set_label("Water depth (m)", fontsize=8)
    fig.text(0.01, 0.94, "Malpasset dam-break dashboard — openTELEMAC-2D", fontsize=13, weight="bold")

    axes = [fig.add_axes([0.64, 0.68 - 0.27 * i, 0.34, 0.21]) for i in range(len(pts))]
    t_min = res.times_s / 60
    cursors, dots = [], []
    for i, (p, a) in enumerate(zip(pts, axes)):
        col = SERIES_COLOURS[i]
        wse = res.series_at(res.depth + res.bottom, p["x"], p["y"])
        bed = wse[0] - res.series_at(res.depth, p["x"], p["y"])[0]
        a.plot(t_min, wse, color=col, lw=2)
        a.axhline(bed, color="#999", lw=1, ls=":")
        a.set_ylabel("WSE (m)", fontsize=8)
        a.set_title(p["name"], fontsize=9, loc="left", color="#191919")
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=8)
        cursors.append(a.axvline(0, color="#191919", lw=1.2))
        dots.append(a.plot([], [], "o", color=col, ms=7, mec="white", mew=1.5)[0])
        ax.plot(p["x"], p["y"], "o", color=col, ms=9, mec="white", mew=2, zorder=5)
        ax.annotate(p["name"].split()[0], (p["x"], p["y"]), xytext=(6, -14), textcoords="offset points",
                    fontsize=9, weight="bold", color="#191919", zorder=5)
        dots[-1].series = wse
    axes[-1].set_xlabel("Time since dam failure (min)", fontsize=9)

    def update(k):
        fmap.update(k)
        for c, d in zip(cursors, dots):
            c.set_xdata([t_min[k]])
            d.set_data([t_min[k]], [d.series[k]])

    frames = frame_indices(len(res.times_s), r["max_frames"])
    save_animation(fig, lambda i: update(frames[i]), len(frames), paths, fps=r["fps"], dpi=r["dpi"])
    plt.close(fig)


def validation_table(res):
    """Computed max water level at P6-P14 vs the physical model (from 20 s snapshots)."""
    rows = []
    for name, (x, y) in GAUGES.items():
        wse = res.series_at(res.depth + res.bottom, x, y)
        rows.append({"gauge": name, "observed_m": OBSERVED_MAX_WSE[name],
                     "computed_m": round(float(np.nanmax(wse)), 2)})
    import pandas as pd
    df = pd.DataFrame(rows)
    df["error_m"] = (df.computed_m - df.observed_m).round(2)
    return df


def validation_chart(df, path):
    fig, ax = plt.subplots(figsize=(7.5, 4), dpi=150)
    x = np.arange(len(df))
    ax.bar(x - 0.2, df.observed_m, 0.38, color="#9c9c9c", label="Physical model (EDF, 1:400)")
    ax.bar(x + 0.2, df.computed_m, 0.38, color="#257de0", label="openTELEMAC-2D (this run)")
    ax.set_xticks(x, df.gauge)
    ax.set_ylabel("Maximum water level (m)")
    ax.set_title("Malpasset validation: peak free-surface elevation at gauges P6–P14", fontsize=11)
    rmse = float(np.sqrt((df.error_m ** 2).mean()))
    ax.text(0.99, 0.95, f"RMSE = {rmse:.1f} m", transform=ax.transAxes, ha="right", va="top", fontsize=10)
    ax.legend(frameon=False, fontsize=9, loc="upper center")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5")
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")


def sensitivity_table(results_by_k, wet=0.1):
    """Peak water level and wave arrival time at each gauge, for each Strickler K."""
    import pandas as pd
    rows = []
    for k, res in results_by_k.items():
        for name, (x, y) in GAUGES.items():
            h = res.series_at(res.depth, x, y)
            wse = res.series_at(res.depth + res.bottom, x, y)
            first_wet = np.argmax(h > h[0] + wet)            # first snapshot the wave has arrived
            rows.append({"K": k, "gauge": name, "max_wse_m": round(float(np.nanmax(wse)), 2),
                         "arrival_s": float(res.times_s[first_wet])})
    return pd.DataFrame(rows)


def sensitivity_chart(df, path):
    """Two panels sharing the gauge axis: peak level and arrival time, one line per K."""
    ks = sorted(df.K.unique())
    labels = {ks[0]: f"K = {ks[0]:g} (rougher, −20%)", ks[1]: f"K = {ks[1]:g} (official)",
              ks[-1]: f"K = {ks[-1]:g} (smoother, +20%)"}
    colours = dict(zip(ks, SERIES_COLOURS))
    gauges = list(GAUGES)
    x = np.arange(len(gauges))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4), dpi=150)
    for k in ks:
        d = df[df.K == k].set_index("gauge").loc[gauges]
        a1.plot(x, d.max_wse_m, "-o", color=colours[k], lw=2, ms=7, mec="white", mew=1.5, label=labels[k])
        a2.plot(x, d.arrival_s / 60, "-o", color=colours[k], lw=2, ms=7, mec="white", mew=1.5, label=labels[k])
    a1.plot(x, [OBSERVED_MAX_WSE[g] for g in gauges], "s", color="#666", ms=6, label="physical model")
    a1.set_ylabel("Peak water level (m)")
    a2.set_ylabel("Wave arrival time (min)")
    for a in (a1, a2):
        a.set_xticks(x, gauges)
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", color="#e5e5e5")
        a.set_axisbelow(True)
    a1.legend(frameon=False, fontsize=8)
    fig.suptitle("Malpasset: sensitivity to bed friction (Strickler K ±20%)", fontsize=12)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")
