"""Read TELEMAC Selafin (.slf) results into plain numpy arrays.

We use the maintained `xarray-selafin` package (engine="selafin"), which
reads the binary Selafin format without needing a TELEMAC install.
"""
from dataclasses import dataclass

import numpy as np
import xarray as xr
from matplotlib.tri import Triangulation, LinearTriInterpolator


@dataclass
class TelemacResult:
    x: np.ndarray          # (n_nodes,) node x coordinates (m)
    y: np.ndarray          # (n_nodes,) node y coordinates (m)
    triangles: np.ndarray  # (n_elements, 3) 0-based node indices
    times_s: np.ndarray    # (n_times,) seconds since start
    depth: np.ndarray      # (n_times, n_nodes) water depth H (m)
    u: np.ndarray          # (n_times, n_nodes) velocity x (m/s)
    v: np.ndarray          # (n_times, n_nodes) velocity y (m/s)
    bottom: np.ndarray     # (n_nodes,) bed elevation B (m)

    @property
    def speed(self):
        return np.hypot(self.u, self.v)

    def triangulation(self):
        return Triangulation(self.x, self.y, self.triangles)

    def series_at(self, var, x, y):
        """Time series of a nodal variable at an arbitrary (x, y) point.

        Linear interpolation inside the triangle that contains the point.
        """
        tri = self.triangulation()
        out = []
        for k in range(len(self.times_s)):
            interp = LinearTriInterpolator(tri, var[k])
            out.append(float(interp(x, y)))
        return np.array(out)


def load_results(path):
    """Open a 2D Selafin results file and return a TelemacResult."""
    ds = xr.open_dataset(path, engine="selafin")
    ikle = np.asarray(ds.attrs["ikle2"])
    if ikle.min() == 1:            # Selafin connectivity is 1-based on disk
        ikle = ikle - 1
    times = ds["time"].values
    times_s = (times - times[0]) / np.timedelta64(1, "s")
    return TelemacResult(
        x=ds["x"].values.astype(float),
        y=ds["y"].values.astype(float),
        triangles=ikle.astype(int),
        times_s=times_s.astype(float),
        depth=ds["H"].values,
        u=ds["U"].values,
        v=ds["V"].values,
        bottom=ds["B"].values[0],
    )
