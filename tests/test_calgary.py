"""Calgary 2013 model checks (skip when the DEM tiles have not been downloaded)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).parents[1]
CFG = yaml.safe_load(open(ROOT / "config.yaml"))["calgary"]
RAW = ROOT / CFG["raw_dir"]
pytestmark = pytest.mark.skipif(not list(RAW.glob("*.tif")), reason="run run_calgary.py --download")


@pytest.fixture(scope="module")
def model():
    from chi_demo.calgary import build_model
    return build_model(RAW)


def test_three_liquid_boundaries(model):
    from chi_demo.calgary import liquid_order
    assert sorted(liquid_order(model)) == [1, 2, 3]
    for k in (1, 2, 3):                                   # each one is a single contiguous run
        idx = np.flatnonzero(model.liquid == k)
        assert np.all(np.diff(idx) == 1)


def test_rivers_are_wet_at_their_boundaries(model):
    """TELEMAC needs water on an inflow boundary: the burnt channel provides it."""
    for k in (1, 2, 3):
        assert model.depth0[model.boundary[model.liquid == k]].max() > 0.5


def test_bow_flows_downhill(model):
    s = np.linspace(0, model.bow.length, 50)
    pts = np.array([model.bow.interpolate(v).coords[0] for v in s])
    k = [np.argmin(np.hypot(model.x - x, model.y - y)) for x, y in pts]
    z = model.bottom[k]
    assert z[0] - z[-1] > 30                              # ~50 m drop Bearspaw -> outlet
    assert np.polyfit(s, z, 1)[0] < 0


def test_rating_curve_monotonic(model):
    from chi_demo.calgary import rating_curve
    levels, q, slope = rating_curve(model)
    assert np.all(np.diff(q) >= 0) and 0.0005 < slope < 0.005
    assert np.interp(2500, q, levels) - levels[0] < 8     # 2,500 m3/s needs < 8 m of depth


def test_flows_file_has_the_2013_peak():
    df = pd.read_csv(ROOT / CFG["flows_csv"])
    bow = df[df.station == "05BH004"]
    assert bow.discharge_m3s.max() == pytest.approx(1750, rel=0.01)   # WSC daily mean, 21 June
