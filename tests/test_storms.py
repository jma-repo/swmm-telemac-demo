import numpy as np
import pytest

from chi_demo.storms import chicago_hyetograph, idf_depth, idf_intensity

P = dict(a=2720.0, b=15.0, c=0.80)          # the illustrative 100-yr curve


def test_idf_intensity_formula():
    # i = a / (t + b)^c, checked by hand: 2720 / 75^0.8
    assert idf_intensity(60, **P) == pytest.approx(2720 / 75 ** 0.8)


def test_idf_intensity_decreases_with_duration():
    i = idf_intensity(np.array([5, 15, 60, 180]), **P)
    assert np.all(np.diff(i) < 0)


def test_storm_volume_equals_idf_depth():
    storm = chicago_hyetograph(**P, duration_min=180, timestep_min=5, peak_ratio=0.4)
    assert storm.depth_mm.sum() == pytest.approx(idf_depth(180, **P), rel=1e-9)


def test_uplift_scales_volume():
    base = chicago_hyetograph(**P).depth_mm.sum()
    up = chicago_hyetograph(**P, uplift=0.30).depth_mm.sum()
    assert up == pytest.approx(1.30 * base)


def test_peak_block_position_and_intensity():
    storm = chicago_hyetograph(**P, duration_min=180, timestep_min=5, peak_ratio=0.4)
    k = storm.intensity_mm_h.idxmax()
    # the peak 5-min block straddles t = r*T = 72 min
    assert storm.t_start_min[k] <= 72 < storm.t_start_min[k] + 5
    # a 5-min window centred on the peak is the 5-min IDF depth
    assert storm.intensity_mm_h.max() == pytest.approx(idf_intensity(5, **P), rel=0.01)


def test_no_negative_rain():
    storm = chicago_hyetograph(**P)
    assert (storm.depth_mm >= 0).all()
