"""Two-way coupling: inlet law, nodal areas and the volume hand-over."""
import json
import re
from pathlib import Path

import numpy as np
import pytest
import yaml

from chi_demo.coupling import InletParams, inlet_flow, nodal_areas

ROOT = Path(__file__).parents[1]
P = InletParams()


def test_inlet_flow_regimes():
    assert inlet_flow(0.0, -1.0, P) == 0.0                      # dry surface
    weir = P.weir_coef * P.weir_length * 0.05 ** 1.5
    assert inlet_flow(0.05, -1.0, P) == pytest.approx(weir)     # shallow: weir controls
    orifice = P.orifice_coef * P.orifice_area * np.sqrt(2 * 9.81 * 0.5)
    assert inlet_flow(0.5, -1.0, P) == pytest.approx(orifice)   # deep: orifice controls
    assert inlet_flow(0.3, 0.1, P) < inlet_flow(0.3, -1.0, P)   # submerged inlet takes less
    assert inlet_flow(0.3, 0.5, P) == 0.0                       # pipe above the surface: no inflow


def test_nodal_areas_sum_to_mesh_area():
    x = np.array([0, 1, 1, 0.0]); y = np.array([0, 0, 1, 1.0])
    tri = np.array([[0, 1, 2], [0, 2, 3]])
    assert nodal_areas(x, y, tri).sum() == pytest.approx(1.0)


def test_exchange_volumes_match_swmm_report():
    """Volume the coupler sent into the pipes = SWMM 'External Inflow';
    volume it put back on the surface = SWMM 'Flooding Loss'."""
    case = ROOT / yaml.safe_load(open(ROOT / "config.yaml"))["urban2way"]["case_dir"]
    if not (case / "summary.json").exists():
        pytest.skip("run run_coupled_2way.py first")
    s = json.loads((case / "summary.json").read_text())
    rpt = (case / "pipes_only.rpt").read_text()
    ext = float(re.search(r"External Inflow \.+\s+([0-9.]+)", rpt).group(1)) * 1233.48
    flood = float(re.search(r"Flooding Loss \.+\s+([0-9.]+)", rpt).group(1)) * 1233.48
    assert s["to_pipes_m3"] == pytest.approx(ext, rel=0.002)
    assert s["to_surface_m3"] == pytest.approx(flood, rel=0.002)
