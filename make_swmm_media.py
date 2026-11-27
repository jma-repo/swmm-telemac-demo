"""Render the SWMM visuals from the results of run_swmm_scenarios.py.

Usage:
    python make_swmm_media.py
"""
from pathlib import Path

import pandas as pd
import yaml

from chi_demo.swmm_plots import network_animation, summary_chart


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    media = Path(cfg["paths"]["media_dir"])
    runs = Path(cfg["paths"]["swmm_runs_dir"])
    table = pd.read_csv(media / "swmm_results.csv", dtype={"uplift": str})
    summary_chart(table, media / "swmm_flooding_summary.png")
    name = cfg["swmm"]["animate_scenario"]
    network_animation(runs / f"{name}.inp", runs / f"{name}.out",
                      [media / "swmm_network_100yr.gif", media / "swmm_network_100yr.mp4"],
                      fps=cfg["render"]["fps"])


if __name__ == "__main__":
    main()
