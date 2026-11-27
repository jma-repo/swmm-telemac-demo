import warnings
from pathlib import Path

import pytest
import yaml
from swmm_api import SwmmInput

from chi_demo.storms import design_storms
from chi_demo.swmm_scenarios import MM_PER_IN, build_scenario

warnings.filterwarnings("ignore", module="swmm_api")
ROOT = Path(__file__).parents[1]
CFG = yaml.safe_load(open(ROOT / "config.yaml"))


@pytest.fixture(scope="module")
def base():
    return SwmmInput.read_file(ROOT / CFG["paths"]["swmm_base_inp"])


def test_storm_written_in_inches(base):
    storm = design_storms(CFG["storms"])["100yr_+0%"]
    inp = build_scenario(base, storm, 5, CFG["swmm"], with_lid=False)
    values = [v for _, v in inp["TIMESERIES"]["TS1"].data]
    assert max(values) == pytest.approx(storm.intensity_mm_h.max() / MM_PER_IN, abs=1e-3)
    assert values[-1] == 0.0                                # rain stops at the end


def test_lid_toggle(base):
    storm = design_storms(CFG["storms"])["2yr_+0%"]
    no = build_scenario(base, storm, 5, CFG["swmm"], with_lid=False)
    yes = build_scenario(base, storm, 5, CFG["swmm"], with_lid=True)
    assert len(no["LID_USAGE"]) == 0
    assert len(yes["LID_USAGE"]) == len(CFG["swmm"]["lid"]["subcatchments"])


def test_routing_is_dynamic_wave(base):
    storm = design_storms(CFG["storms"])["2yr_+0%"]
    inp = build_scenario(base, storm, 5, CFG["swmm"], with_lid=False)
    assert inp["OPTIONS"]["FLOW_ROUTING"] == "DYNWAVE"


def test_results_continuity_ok():
    """All scenario runs should have continuity errors well below 1%."""
    import pandas as pd
    csv = ROOT / CFG["paths"]["media_dir"] / "swmm_results.csv"
    if not csv.exists():
        pytest.skip("run run_swmm_scenarios.py first")
    df = pd.read_csv(csv)
    assert df.routing_continuity_err_pct.abs().max() < 1.0
    assert df.runoff_continuity_err_pct.abs().max() < 1.0
