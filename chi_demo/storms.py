"""IDF curves and Chicago design storms.

The Chicago storm (Keifer & Chu, 1957) is built so that, for ANY duration t,
the most intense t-minute window of the hyetograph has exactly the depth the
IDF curve gives for duration t. We build it from the cumulative depth curve,
which makes the total volume exact by construction.
"""
import numpy as np
import pandas as pd


def idf_intensity(t_min, a, b, c):
    """IDF intensity in mm/h for a duration t_min (minutes): i = a / (t + b)^c."""
    t_min = np.asarray(t_min, dtype=float)
    return a / (t_min + b) ** c


def idf_depth(t_min, a, b, c):
    """Rainfall depth (mm) that falls in t_min minutes at the IDF intensity."""
    return idf_intensity(t_min, a, b, c) * np.asarray(t_min, dtype=float) / 60.0


def chicago_hyetograph(a, b, c, duration_min=180, timestep_min=5, peak_ratio=0.4, uplift=0.0):
    """Return a DataFrame with block intensities (mm/h) for a Chicago storm.

    Cumulative depth P(tau) at time tau (minutes from storm start), with the
    peak at tp = r * T:
      before the peak: P = r*D(T) - r*D((tp - tau)/r)
      after the peak:  P = r*D(T) + (1 - r)*D((tau - tp)/(1 - r))
    where D(t) is the IDF depth for duration t. P(T) = D(T), so the total
    storm depth equals the IDF depth for the full duration.
    """
    r = peak_ratio
    T = duration_min
    tp = r * T

    def D(t):
        return idf_depth(t, a, b, c)

    edges = np.arange(0, T + timestep_min, timestep_min, dtype=float)  # block edges
    # np.clip(..., 0, None) keeps the unused branch of np.where non-negative
    before = r * D(T) - r * D(np.clip((tp - edges) / r, 0, None))
    after = r * D(T) + (1 - r) * D(np.clip((edges - tp) / (1 - r), 0, None))
    cum = np.where(edges < tp, before, after)
    depth_per_block = np.diff(cum) * (1.0 + uplift)          # mm in each block
    intensity = depth_per_block / (timestep_min / 60.0)       # mm/h
    return pd.DataFrame({
        "t_start_min": edges[:-1],
        "depth_mm": depth_per_block,
        "intensity_mm_h": intensity,
    })


def design_storms(storm_cfg):
    """Build every (return period x uplift) storm described in config.yaml."""
    storms = {}
    for rp, p in storm_cfg["idf"].items():
        for up in storm_cfg["uplifts"]:
            name = f"{rp}_+{int(round(up * 100))}%"
            storms[name] = chicago_hyetograph(
                p["a"], p["b"], p["c"],
                duration_min=storm_cfg["duration_min"],
                timestep_min=storm_cfg["timestep_min"],
                peak_ratio=storm_cfg["peak_ratio"],
                uplift=up,
            )
    return storms
