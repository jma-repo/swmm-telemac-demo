"""Batch-run the SWMM design-storm scenarios and write a tidy results table.

Usage:
    python run_swmm_scenarios.py
Outputs:
    data/swmm/runs/*.inp|.rpt|.out   one set per scenario
    media/swmm_results.csv           tidy table (one row per scenario)
"""
import time
import warnings
from pathlib import Path

import yaml

from chi_demo.swmm_scenarios import run_all, results_table

warnings.filterwarnings("ignore", module="swmm_api")   # noisy parser warnings


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    t0 = time.perf_counter()
    runs = run_all(cfg)
    table = results_table(runs)
    out = Path(cfg["paths"]["media_dir"]) / "swmm_results.csv"
    out.parent.mkdir(exist_ok=True)
    table.to_csv(out, index=False)
    print(table.to_string(index=False))
    print(f"\n{len(runs)} scenarios in {time.perf_counter() - t0:.1f} s -> {out}")


if __name__ == "__main__":
    main()
