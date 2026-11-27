"""Selafin reading tests. Use the official Malpasset mesh shipped with TELEMAC."""
from pathlib import Path

import numpy as np
import pytest
import yaml

from chi_demo.telemac_io import load_results

CFG = yaml.safe_load(open(Path(__file__).parents[1] / "config.yaml"))
RESULTS = Path(CFG["paths"]["telemac_results"])
pytestmark = pytest.mark.skipif(not RESULTS.exists(), reason="run run_telemac.py first")


@pytest.fixture(scope="module")
def res():
    return load_results(RESULTS)


def test_mesh_shape(res):
    assert res.triangles.shape == (26000, 3)
    assert len(res.x) == len(res.y) == len(res.bottom) == 13541


def test_connectivity_is_zero_based(res):
    assert res.triangles.min() == 0
    assert res.triangles.max() == len(res.x) - 1


def test_times_and_arrays_consistent(res):
    assert res.times_s[0] == 0 and res.times_s[-1] == pytest.approx(4000)
    assert res.depth.shape == (len(res.times_s), len(res.x))


def test_depths_physical(res):
    assert np.nanmin(res.depth) >= -1e-6            # no negative depths (TELEMAC option 2)
    assert np.isfinite(res.depth).all()


def test_volume_conserved(res):
    """Integrate depth over the mesh: total water volume should not change."""
    xt, yt = res.x[res.triangles], res.y[res.triangles]
    area = 0.5 * np.abs((xt[:, 1] - xt[:, 0]) * (yt[:, 2] - yt[:, 0])
                        - (xt[:, 2] - xt[:, 0]) * (yt[:, 1] - yt[:, 0]))
    vol = (res.depth[:, res.triangles].mean(axis=2) * area).sum(axis=1)
    assert vol[-1] == pytest.approx(vol[0], rel=1e-4)


def test_matches_telemac_own_reader(res):
    """Cross-check against TELEMAC's own Python reader when it is on PYTHONPATH."""
    tf_mod = pytest.importorskip("data_manip.extraction.telemac_file")
    tf = tf_mod.TelemacFile(str(RESULTS))
    h_last = tf.get_data_value("WATER DEPTH", len(tf.times) - 1)
    np.testing.assert_allclose(h_last, res.depth[-1], atol=1e-5)
    tf.close()
