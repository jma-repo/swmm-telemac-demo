"""Visuals for the two 2D runs on the SWMM catchment (after run_urban_2d.py).

Usage:
    python make_urban_media.py
"""
import json
import warnings
from pathlib import Path

import pandas as pd
import yaml
from swmm_api import SwmmInput

from chi_demo.telemac_io import load_results
from chi_demo.urban_mesh import build_surface
from chi_demo.urban_plots import comparison_animation, flood_stats, max_depth_figure

warnings.filterwarnings("ignore", module="swmm_api")


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    u = cfg["urban2d"]
    media = Path(cfg["paths"]["media_dir"])
    case = Path(u["case_dir"])
    surf = build_surface(cfg["paths"]["swmm_base_inp"], max_area=u["max_triangle_area_m2"])
    inp = SwmmInput.read_file(cfg["paths"]["swmm_base_inp"])
    conduits = [(c.from_node, c.to_node) for c in inp["CONDUITS"].values()]

    runs = {name: load_results(case / f"r2d_{name}.slf") for name in ("coupled", "rain")}
    stats = {name: flood_stats(res, name) for name, res in runs.items()}
    summary = json.loads((case / "urban_summary.json").read_text())
    for name in stats:
        stats[name]["runtime_s"] = summary[name]["runtime_s"]
        stats[name]["volume_error"] = summary[name]["relative_error_cumulated"]
    table = pd.DataFrame(stats.values())
    table.to_csv(media / "urban2d_stats.csv", index=False)
    print(table.to_string(index=False))

    max_depth_figure(runs, surf, conduits, stats, media / "urban2d_maxdepth.png")
    comparison_animation(runs, surf, conduits,
                         [media / "urban2d_compare.mp4", media / "urban2d_compare.gif"],
                         fps=cfg["render"]["fps"])


if __name__ == "__main__":
    main()
