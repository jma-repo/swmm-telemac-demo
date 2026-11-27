"""Tests for the SWMM-catchment 2D model (mesh, rain file, 1D->2D volume hand-over)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from chi_demo.storms import design_storms
from chi_demo.urban_mesh import build_surface
from run_urban_2d import write_hyetograph

ROOT = Path(__file__).parents[1]
CFG = yaml.safe_load(open(ROOT / "config.yaml"))


@pytest.fixture(scope="module")
def surf():
    return build_surface(ROOT / CFG["paths"]["swmm_base_inp"], max_area=CFG["urban2d"]["max_triangle_area_m2"])


def test_boundary_is_closed_and_counter_clockwise(surf):
    b = surf.boundary
    area2 = np.sum(surf.x[b] * np.roll(surf.y[b], -1) - np.roll(surf.x[b], -1) * surf.y[b])
    assert area2 > 0                                  # TELEMAC wants counter-clockwise
    assert len(np.unique(b)) == len(b)


def test_outlet_exists_and_is_lowest_area(surf):
    assert 3 <= surf.outlet.sum() < len(surf.boundary) / 10
    z_out = surf.bottom[surf.boundary[surf.outlet]].mean()
    assert z_out < np.percentile(surf.bottom, 5)       # outlet sits in the low corner


def test_dem_matches_rim_levels(surf):
    """Ground at each manhole is close to its rim (invert + max depth)."""
    from swmm_api import SwmmInput
    inp = SwmmInput.read_file(ROOT / CFG["paths"]["swmm_base_inp"])
    for name, j in inp["JUNCTIONS"].items():
        rim = (j.elevation + j.depth_max) * 0.3048
        x, y = surf.manholes[name]
        k = np.argmin(np.hypot(surf.x - x, surf.y - y))
        assert abs(surf.bottom[k] - rim) < 0.5     # street dip + spline smoothing


def test_hyetograph_file_volume(tmp_path):
    storm = design_storms(CFG["storms"])[CFG["urban2d"]["storm"]]
    total = write_hyetograph(storm, tmp_path / "h.txt")
    rows = np.loadtxt(tmp_path / "h.txt", comments="#")
    assert rows[:, 1].sum() == pytest.approx(total, rel=1e-4)
    assert total == pytest.approx(storm.depth_mm.sum())


def test_swmm_flood_volume_handed_to_2d():
    """Volume injected into TELEMAC equals SWMM's reported node flooding."""
    summary = ROOT / CFG["urban2d"]["case_dir"] / "urban_summary.json"
    csv = ROOT / CFG["paths"]["media_dir"] / "swmm_results.csv"
    if not (summary.exists() and csv.exists()):
        pytest.skip("run run_swmm_scenarios.py and run_urban_2d.py first")
    s = json.loads(summary.read_text())["coupled"]
    swmm = pd.read_csv(csv).set_index("scenario").loc[CFG["urban2d"]["swmm_scenario"], "flood_volume_m3"]
    assert s["swmm_flood_volume_m3"] == pytest.approx(swmm, rel=0.005)
    assert abs(s["relative_error_cumulated"]) < 1e-3
