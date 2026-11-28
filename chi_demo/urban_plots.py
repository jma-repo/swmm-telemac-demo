"""Visuals for the 2D runs on the EPA SWMM Example 1 surface."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource
from matplotlib.tri import LinearTriInterpolator

from chi_demo.anim import save_animation

CMAP = "YlGnBu"
DRY = 0.02          # m: thinner water is drawn as dry
VMAX = 0.6          # m: colour scale top
TITLES = {"coupled": "1D→2D: SWMM manhole overflow on the surface",
          "rain": "Rain-on-mesh, no pipes (worst case)"}


def triangle_areas(res):
    xt, yt = res.x[res.triangles], res.y[res.triangles]
    return 0.5 * np.abs((xt[:, 1] - xt[:, 0]) * (yt[:, 2] - yt[:, 0])
                        - (xt[:, 2] - xt[:, 0]) * (yt[:, 1] - yt[:, 0]))


def flood_stats(res, name):
    """Headline numbers a client asks for: how much area floods, how deep."""
    area = triangle_areas(res)
    hmax = res.depth.max(axis=0)[res.triangles].mean(axis=1)    # per triangle
    vol = (res.depth[:, res.triangles].mean(axis=2) * area).sum(axis=1)
    return {"scenario": name,
            "area_over_10cm_ha": round(float(area[hmax > 0.10].sum() / 1e4), 2),
            "area_over_30cm_ha": round(float(area[hmax > 0.30].sum() / 1e4), 2),
            "max_depth_m": round(float(hmax.max()), 2),
            "max_speed_ms": round(float(res.speed.max()), 2),
            "peak_surface_volume_m3": round(float(vol.max())),
            "time_of_peak_volume_min": round(float(res.times_s[np.argmax(vol)] / 60))}


def _hillshade(ax, res, nx=700):
    x0, x1, y0, y1 = res.x.min(), res.x.max(), res.y.min(), res.y.max()
    ny = int(nx * (y1 - y0) / (x1 - x0))
    gx, gy = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(y0, y1, ny))
    z = LinearTriInterpolator(res.triangulation(), res.bottom)(gx, gy)
    shade = LightSource(315, 45).hillshade(z.filled(np.nan), vert_exag=8,
                                           dx=(x1 - x0) / nx, dy=(y1 - y0) / ny)
    ax.imshow(np.ma.masked_where(z.mask, shade), extent=(x0, x1, y0, y1),
              origin="lower", cmap="gray", vmin=0, vmax=1, zorder=0)


def _network(ax, surf, inp_conduits):
    for a, b in inp_conduits:
        (xa, ya), (xb, yb) = surf.manholes[a], surf.manholes[b]
        ax.plot([xa, xb], [ya, yb], color="#B4530F", lw=1.2, alpha=0.7, zorder=2)
    for n, (x, y) in surf.manholes.items():
        ax.plot(x, y, "o", ms=4.5, color="white", mec="#B4530F", mew=1.2, zorder=3)


def _base(ax, res, surf, conduits):
    _hillshade(ax, res)
    cmap = plt.get_cmap(CMAP).copy()
    cmap.set_bad(alpha=0)
    pc = ax.tripcolor(res.triangulation(), np.zeros(len(res.triangles)), cmap=cmap,
                      vmin=0, vmax=VMAX, alpha=0.92, zorder=1)
    _network(ax, surf, conduits)
    ax.set_aspect("equal")
    ax.set_xticks([]), ax.set_yticks([])
    x1, y0 = res.x.max(), res.y.min()
    ax.plot([x1 - 130, x1 - 30], [y0 + 25, y0 + 25], color="#191919", lw=3, zorder=4)
    ax.text(x1 - 80, y0 + 35, "100 m", ha="center", fontsize=8, zorder=4)
    return pc


def _tri_depth(res, h):
    return np.ma.masked_less(h[res.triangles].mean(axis=1), DRY)


def max_depth_figure(runs, surf, conduits, stats, path, titles=TITLES, suptitle=None):
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.6), dpi=150)
    for ax, (name, res) in zip(axes, runs.items()):
        pc = _base(ax, res, surf, conduits)
        pc.set_array(_tri_depth(res, res.depth.max(axis=0)))
        s = stats[name]
        ax.set_title(f"{titles[name]}\n{s['area_over_10cm_ha']} ha deeper than 10 cm · "
                     f"max {s['max_depth_m']} m", fontsize=10, loc="left")
    cb = fig.colorbar(pc, ax=axes, shrink=0.75, pad=0.02)
    cb.set_label("Maximum water depth (m)")
    fig.suptitle(suptitle or "EPA SWMM Example 1 surface, 100-yr +30% Chicago storm, openTELEMAC-2D "
                 "(synthetic DEM from manhole rim levels)", fontsize=11, x=0.02, ha="left")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {path}")


def comparison_animation(runs, surf, conduits, paths, fps=12, step_s=60, titles=TITLES,
                         headline="Same storm, two ways of modelling the surface"):
    """Both scenarios side by side on one clock."""
    t_end = min(r.times_s[-1] for r in runs.values())
    clock = np.arange(0, t_end + 1, step_s)
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 7.2), dpi=100)
    fig.subplots_adjust(left=0.01, right=0.9, top=0.86, bottom=0.03, wspace=0.03)
    layers = {}
    for ax, (name, res) in zip(axes, runs.items()):
        layers[name] = _base(ax, res, surf, conduits)
        ax.set_title(titles[name], fontsize=11, loc="left")
    cax = fig.add_axes([0.915, 0.2, 0.015, 0.55])
    fig.colorbar(layers[name], cax=cax).set_label("Water depth (m)")
    title = fig.suptitle("", fontsize=13, x=0.01, ha="left", weight="bold")

    def update(i):
        t = clock[i]
        for name, res in runs.items():
            k = max(np.searchsorted(res.times_s, t, side="right") - 1, 0)
            layers[name].set_array(_tri_depth(res, res.depth[k]))
        title.set_text(f"{headline}    t = {t / 60:.0f} min")

    save_animation(fig, update, len(clock), paths, fps=fps, dpi=100)
    plt.close(fig)
