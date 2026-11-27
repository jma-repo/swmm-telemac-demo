"""SWMM visuals: scenario summary chart and animated network map."""
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from swmm_api import SwmmInput, SwmmOutput

from chi_demo.anim import save_animation

warnings.filterwarnings("ignore", module="swmm_api")

# Categorical slots 1-3 of the validated reference palette (blue, orange, aqua)
UPLIFT_COLOURS = {"0%": "#257de0", "15%": "#f47230", "30%": "#00b894"}
RP_ORDER = ["2yr", "10yr", "100yr"]
FT = 0.3048                      # feet -> metres
CFS = 0.0283168                  # cfs -> m3/s


def summary_chart(table, path):
    """Total flood volume vs return period: one colour per uplift, dashed = LID."""
    fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    x = np.arange(len(RP_ORDER))
    for uplift, colour in UPLIFT_COLOURS.items():
        for lid, style in (("no LID", "-"), ("LID", "--")):
            sub = table[(table.uplift == uplift) & (table.lid == lid)].set_index("return_period")
            y = sub.loc[RP_ORDER, "flood_volume_m3"].values
            ax.plot(x, y, style, color=colour, lw=2, marker="o", ms=7,
                    markeredgecolor="white", markeredgewidth=1.5,
                    label=f"+{uplift} rain, {lid}")
            if lid == "no LID":                     # direct label at line end
                ax.annotate(f"+{uplift}", (x[-1], y[-1]), xytext=(8, 0),
                            textcoords="offset points", va="center", fontsize=9, color="#444")
    ax.set_xticks(x, ["2-year", "10-year", "100-year"])
    ax.set_ylabel("Total node flooding volume (m³)")
    ax.set_title("EPA SWMM Example 1: flooding vs design storm\n"
                 "climate uplift (colour) and permeable pavement LID (dashed)", fontsize=11)
    ax.grid(axis="y", color="#e5e5e5")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=False, ncol=2, loc="upper left")
    ax.set_xlim(-0.2, len(RP_ORDER) - 0.6)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")


def network_animation(inp_path, out_path, paths, fps=12, minutes=240, every=2):
    """Animate pipe fullness and node depth/flooding during one storm."""
    inp = SwmmInput.read_file(inp_path)
    out = SwmmOutput(out_path)
    df = out.to_frame().iloc[: minutes : every]  # 1-min reporting -> one frame every `every` min

    coords = {n: (c.x, c.y) for n, c in inp["COORDINATES"].items()}
    nodes = list(coords)
    xy = np.array([coords[n] for n in nodes])
    max_depth = {n: j.depth_max for n, j in inp["JUNCTIONS"].items()}

    links = list(inp["CONDUITS"])
    segs = []
    for name in links:                              # straight segments (+ vertices if any)
        c = inp["CONDUITS"][name]
        pts = [coords[c.from_node]]
        if "VERTICES" in inp and name in inp["VERTICES"]:
            pts += list(inp["VERTICES"][name].vertices)
        pts.append(coords[c.to_node])
        segs.append(pts)
    diam_ft = np.array([inp["XSECTIONS"][n].height for n in links])

    capacity = df[[("link", n, "capacity") for n in links]].values      # d/D (0..1)
    depth_ratio = np.column_stack([
        df[("node", n, "depth")].values / max_depth[n] if n in max_depth
        else np.zeros(len(df)) for n in nodes])
    flooding = np.column_stack([df[("node", n, "flooding")].values for n in nodes]) * CFS
    rain = df[("subcatchment", "1", "rainfall")].values * 25.4            # in/h -> mm/h
    t_min = (df.index - df.index[0]).total_seconds() / 60 + every

    fig = plt.figure(figsize=(9, 7.2), dpi=110)
    ax = fig.add_axes([0.03, 0.25, 0.80, 0.68])
    cax = fig.add_axes([0.86, 0.35, 0.025, 0.5])
    axr = fig.add_axes([0.10, 0.06, 0.73, 0.14])

    for poly in inp["POLYGONS"].values():           # subcatchments as light context
        p = np.array(poly.polygon)
        ax.fill(p[:, 0], p[:, 1], color="#eef1f4", ec="#c9d0d8", lw=0.8, zorder=0)
    lc = LineCollection(segs, cmap="viridis_r", norm=plt.Normalize(0, 1),
                        linewidths=1.5 + 2.5 * diam_ft, capstyle="round", zorder=1)
    ax.add_collection(lc)
    nod = ax.scatter(xy[:, 0], xy[:, 1], s=70, c=np.zeros(len(nodes)), cmap="viridis_r",
                     vmin=0, vmax=1, edgecolors="white", linewidths=1.5, zorder=3)
    fld = ax.scatter(xy[:, 0], xy[:, 1], s=np.zeros(len(nodes)), facecolors="none",
                     edgecolors="#ec4647", linewidths=2.5, zorder=4)
    for n, (x, y) in zip(nodes, xy):
        ax.annotate(n, (x, y), xytext=(6, 6), textcoords="offset points", fontsize=8, color="#555")
    ax.set_aspect("equal")
    ax.axis("off")
    title = ax.set_title("", fontsize=12, loc="left")
    cb = fig.colorbar(lc, cax=cax)
    cb.set_label("Pipe d/D and node depth / rim depth")
    ax.scatter([], [], s=120, facecolors="none", edgecolors="#ec4647", lw=2.5,
               label="node flooding (ring size ∝ m³/s)")
    ax.legend(loc="lower left", frameon=False, fontsize=9)

    axr.bar(t_min, rain, width=every * 0.9, color="#257de0")
    cursor = axr.axvline(0, color="#191919", lw=1.5)
    axr.set_ylabel("Rain\n(mm/h)", fontsize=9)
    axr.set_xlabel("Time since storm start (min)", fontsize=9)
    axr.spines[["top", "right"]].set_visible(False)

    def update(k):
        lc.set_array(capacity[k])
        nod.set_array(depth_ratio[k])
        fld.set_sizes(flooding[k] * 1500)
        cursor.set_xdata([t_min[k]])
        title.set_text(f"SWMM 1D network, 100-yr +30% Chicago storm   t = {t_min[k]:.0f} min\n"
                       f"flooding now: {flooding[k].sum():.2f} m³/s at {(flooding[k] > 0).sum()} nodes")
        return lc, nod, fld, cursor, title

    save_animation(fig, update, len(df), paths, fps=fps)
    plt.close(fig)
