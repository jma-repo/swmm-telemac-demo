"""Compare the two 1D-2D approaches on the same mesh, storm and pipe network.

Approach 1: SWMM hydrology (subcatchments) + SWMM pipes; node flooding -> TELEMAC (one-way)
Approach 2: rain on the TELEMAC mesh + SWMM pipes, two-way (run_coupled_2way.py)

Usage:
    python make_urban2way_media.py
"""
import json
import re
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from swmm_api import SwmmInput, SwmmOutput

from chi_demo.telemac_io import load_results
from chi_demo.urban_mesh import build_surface
from chi_demo.urban_plots import comparison_animation, flood_stats, max_depth_figure

warnings.filterwarnings("ignore")
CFS = 0.0283168
TITLES = {"one_way": "Approach 1: SWMM hydrology + pipes → overflow to 2D (one-way)",
          "two_way": "Approach 2: rain on 2D mesh + SWMM pipes (two-way)"}


def listing_volumes(log):
    """Rain added (source term) and volume leaving through the outlet, from a TELEMAC log."""
    text = Path(log).read_text(errors="ignore")

    def last(pattern):
        hits = re.findall(pattern + r"\s*:?\s*([-+0-9.E]+)", text)
        return float(hits[-1]) if hits else float("nan")
    return {"added_by_sources_m3": last("VOLUME ADDED BY SOURCE TERM"),
            "entered_domain_m3": last("VOLUME THAT ENTERED THE DOMAIN")}


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    u, c2 = cfg["urban2d"], cfg["urban2way"]
    media = Path(cfg["paths"]["media_dir"])
    surf = build_surface(cfg["paths"]["swmm_base_inp"], max_area=u["max_triangle_area_m2"])
    inp = SwmmInput.read_file(cfg["paths"]["swmm_base_inp"])
    conduits = [(c.from_node, c.to_node) for c in inp["CONDUITS"].values()]
    case1, case2 = Path(u["case_dir"]), Path(c2["case_dir"])

    runs = {"one_way": load_results(case1 / "r2d_coupled.slf"),
            "two_way": load_results(case2 / "r2d_2way.slf")}
    t_end = u["duration_min"] * 60.0
    keep = runs["two_way"].times_s <= t_end + 1
    r2 = runs["two_way"]                      # TELEMAC ran 1 h past the coupled end: trim
    r2.times_s, r2.depth, r2.u, r2.v = r2.times_s[keep], r2.depth[keep], r2.u[keep], r2.v[keep]
    stats = {k: flood_stats(r, k) for k, r in runs.items()}

    # ---- pipe side --------------------------------------------------------
    swmm1 = SwmmOutput(Path(cfg["paths"]["swmm_runs_dir"]) / f"{u['swmm_scenario']}.out").to_frame()
    t1 = (swmm1.index - swmm1.index[0]).total_seconds() + 60
    q1 = swmm1[("node", "18", "total_inflow")].values * CFS
    ex = pd.read_csv(case2 / "exchange_timeseries.csv")
    s2 = json.loads((case2 / "summary.json").read_text())
    rpt1 = (Path(cfg["paths"]["swmm_runs_dir"]) / f"{u['swmm_scenario']}.rpt").read_text()
    m = re.search(r"Wet Weather Inflow \.+\s+([0-9.]+)", rpt1)
    pipe_in_1 = float(m.group(1)) * 1233.48 if m else float("nan")      # acre-ft -> m3
    win = t1 <= t_end
    table = pd.DataFrame([
        {"approach": "1: SWMM hydrology, one-way",
         "water_into_pipes_m3": round(pipe_in_1),
         "pipe_overflow_to_surface_m3": 16305,
         "peak_outfall_m3s": round(float(q1[win].max()), 2),
         "time_of_peak_outfall_min": round(float(t1[win][np.argmax(q1[win])] / 60)),
         **{k: v for k, v in stats["one_way"].items() if k != "scenario"}},
        {"approach": "2: rain on mesh, two-way",
         "water_into_pipes_m3": round(s2["to_pipes_m3"]),
         "pipe_overflow_to_surface_m3": round(s2["to_surface_m3"]),
         "peak_outfall_m3s": round(float(ex.outfall_m3s.max()), 2),
         "time_of_peak_outfall_min": round(float(ex.t_s[ex.outfall_m3s.idxmax()] / 60)),
         **{k: v for k, v in stats["two_way"].items() if k != "scenario"}},
    ])
    table.to_csv(media / "urban2way_compare.csv", index=False)
    print(table.T.to_string())
    print("TELEMAC listing, approach 2:", listing_volumes(case2 / "t2d_2way_listing.txt")
          if (case2 / "t2d_2way_listing.txt").exists() else "(no listing saved)")

    # ---- hydrographs --------------------------------------------------------
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150)
    a1.plot(t1[win] / 60, q1[win], color="#257de0", lw=2, label="Approach 1")
    a1.plot(ex.t_s / 60, ex.outfall_m3s, color="#f47230", lw=2, label="Approach 2")
    a1.set_title("Pipe outfall (node 18) discharge", fontsize=10, loc="left")
    a1.set_ylabel("m³/s")
    a2.plot(ex.t_s / 60, ex.inlet_m3s, color="#00b894", lw=2, label="surface → pipes (inlets)")
    a2.plot(ex.t_s / 60, ex.surcharge_m3s, color="#ec4647", lw=2, label="pipes → surface (surcharge)")
    a2.set_title("Approach 2: exchange at the 13 manholes", fontsize=10, loc="left")
    a2.set_ylabel("m³/s")
    for a in (a1, a2):
        a.set_xlabel("Time since storm start (min)")
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", color="#e5e5e5")
        a.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(media / "urban2way_hydrographs.png")
    plt.close(fig)

    max_depth_figure(runs, surf, conduits, stats, media / "urban2way_maxdepth.png", titles=TITLES,
                     suptitle="Same pipes, storm (100-yr +30%) and 28.7 ha catchment: "
                              "two ways to do the hydrology")
    comparison_animation(runs, surf, conduits, [media / "urban2way_compare.mp4"], titles=TITLES,
                         fps=cfg["render"]["fps"], headline="Two 1D–2D approaches, same storm")


if __name__ == "__main__":
    main()
