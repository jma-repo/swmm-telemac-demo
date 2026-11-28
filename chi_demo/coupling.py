"""Two-way 1D-2D coupling: SWMM pipes (pyswmm) <-> TELEMAC-2D surface (TelApy).

Approach 2 ("rain-on-mesh with pipes"):
  - Rain falls on the TELEMAC mesh (SCS CN losses): TELEMAC does the
    hydrology AND the overland flow.
  - SWMM has NO subcatchments: it only routes the pipes.
  - Every EXCHANGE_DT seconds, at each manhole:
      surface -> pipe (inlet capture), computed from surface depth h_s and
      pipe head:
          pipe head below ground:   Q = min(weir, orifice)
                                    weir    = Cw * L * h_s^1.5
                                    orifice = Cd * A * sqrt(2 g h_s)
          pipe surcharged (d_p > 0) but below the surface water:
                                    Q = Cd * A * sqrt(2 g (h_s - d_p))
          Q is capped at 80% of the water standing around the manhole.
      pipe -> surface (surcharge): the volume SWMM reports as node flooding
          in the interval is added back onto the surface around the manhole.
  - The exchange is applied by editing TELEMAC's water depth on the mesh
    nodes within EXCHANGE_RADIUS of each manhole (volume = depth x nodal area),
    and by setting SWMM's node inflow (pyswmm generated_inflow).

Units: SWMM model is in US units (CFS, ft); everything here is converted to SI.
"""
from dataclasses import dataclass, field

import numpy as np

FT = 0.3048
CFS = 0.0283168
FT3 = 0.0283168
G = 9.81


@dataclass
class InletParams:
    weir_coef: float = 1.65        # Cw, SI broad-crested weir
    weir_length: float = 3.0       # m: grate + curb opening around each manhole (assumption)
    orifice_coef: float = 0.6      # Cd
    orifice_area: float = 0.5      # m2 open area of the inlet (assumption)
    max_fraction: float = 0.8      # never take more than 80% of the local water in one step
    min_depth: float = 0.005       # m: below this the surface is treated as dry


def inlet_flow(h_s, d_p, p: InletParams):
    """Surface -> pipe discharge (m3/s) at one manhole.

    h_s: surface water depth above the local ground (m)
    d_p: pipe head above the manhole rim (m); > 0 means surcharged
    """
    if h_s <= p.min_depth:
        return 0.0
    if d_p <= 0.0:                                     # free inflow: weir, limited by orifice
        weir = p.weir_coef * p.weir_length * h_s ** 1.5
        orifice = p.orifice_coef * p.orifice_area * np.sqrt(2 * G * h_s)
        return float(min(weir, orifice))
    if d_p < h_s:                                      # submerged inlet
        return float(p.orifice_coef * p.orifice_area * np.sqrt(2 * G * (h_s - d_p)))
    return 0.0                                         # pipe level above the surface: no inflow


def nodal_areas(x, y, triangles):
    """Area each mesh node represents (1/3 of every triangle around it)."""
    xt, yt = x[triangles], y[triangles]
    a = 0.5 * np.abs((xt[:, 1] - xt[:, 0]) * (yt[:, 2] - yt[:, 0])
                     - (xt[:, 2] - xt[:, 0]) * (yt[:, 1] - yt[:, 0]))
    out = np.zeros(len(x))
    np.add.at(out, triangles.ravel(), np.repeat(a / 3, 3))
    return out


def exchange_nodes(x, y, points, radius):
    """Mesh nodes within `radius` of each point (at least the nearest one)."""
    sets = {}
    for name, (px, py) in points.items():
        d = np.hypot(x - px, y - py)
        idx = np.flatnonzero(d <= radius)
        sets[name] = idx if len(idx) else np.array([int(np.argmin(d))])
    return sets


@dataclass
class Ledger:
    """Volumes exchanged (m3) and time series, for the mass balance and plots."""
    to_pipes: float = 0.0
    to_surface: float = 0.0
    rows: list = field(default_factory=list)
