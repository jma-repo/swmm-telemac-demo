"""Put the Malpasset mesh on a real map (for a satellite backdrop).

The official Malpasset mesh uses a local x/y system (from a 1931 IGN map),
with no projection stated. We recover it by matching terrain:

    UTM = s * R(theta) * (x, y) + (tx, ty)

and choose s, theta, tx, ty so the mesh bed elevations best match the
Copernicus GLO-30 DEM (least squares on land nodes). Start: the mesh dam
mid-point placed on the real dam (43.5117 N, 6.7567 E).

Imagery: Sentinel-2 L2A true-colour (TCI, 10 m), 22 Aug 2023, 0.3% cloud,
read straight from the public AWS COG bucket (only the window we need).
Contains modified Copernicus Sentinel data 2023.
"""
import os

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject, transform
from rasterio.transform import from_origin
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize

UTM = "EPSG:32632"
DAM_LONLAT = (6.7567, 43.5117)
DAM_MESH = (4678.4, 4267.8)           # mid-point of the dam line in mesh coordinates
TCI_URL = ("/vsicurl/https://sentinel-cogs.s3.us-west-2.amazonaws.com/sentinel-s2-l2a-cogs/"
           "32/T/LP/2023/8/S2B_32TLP_20230822_0_L2A/TCI.tif")


def _dem_utm(dem_path, centre, half=16000, res=30.0):
    """Copernicus tile reprojected to a UTM 32N grid around `centre`."""
    left, top = centre[0] - half, centre[1] + half
    n = int(2 * half / res)
    dst_tr = from_origin(left, top, res, res)
    z = np.full((n, n), np.nan, np.float32)
    with rasterio.open(dem_path) as src:
        reproject(rasterio.band(src, 1), z, dst_transform=dst_tr, dst_crs=UTM,
                  resampling=Resampling.bilinear, dst_nodata=np.nan)
    ys = top - (np.arange(n) + 0.5) * res
    xs = left + (np.arange(n) + 0.5) * res
    return RegularGridInterpolator((ys[::-1], xs), z[::-1], bounds_error=False, fill_value=np.nan)


def to_utm(params, x, y):
    s, theta, tx, ty = params
    c, sn = np.cos(theta), np.sin(theta)
    dx, dy = x - DAM_MESH[0], y - DAM_MESH[1]
    return tx + s * (c * dx - sn * dy), ty + s * (sn * dx + c * dy)


def fit_mesh_to_dem(res, dem_path):
    """Least-squares fit of the mesh to the DEM. Returns params and RMS (m)."""
    ex, ey = transform("EPSG:4326", UTM, [DAM_LONLAT[0]], [DAM_LONLAT[1]])
    dem = _dem_utm(dem_path, (ex[0], ey[0]), half=22000)
    land = res.bottom > 5                         # skip sea and the flat coastal strip
    rng = np.random.default_rng(0)
    idx = rng.choice(np.flatnonzero(land), size=min(4000, land.sum()), replace=False)
    x, y, zb = res.x[idx], res.y[idx], res.bottom[idx]

    def rms(p):
        X, Y = to_utm(p, x, y)
        d = dem(np.column_stack([Y, X])) - zb
        if np.isnan(d).mean() > 0.2:              # mostly off the DEM: reject
            return 1e6
        return float(np.sqrt(np.nanmean(d ** 2)))

    # coarse search: any rotation (the mesh x-axis is not east), dam within 2 km;
    # then refine scale, rotation and translation together
    best = None
    for th in np.radians(np.arange(-180, 180, 5)):
        for dx in np.arange(-2000, 2001, 250):
            for dy in np.arange(-2000, 2001, 250):
                p = (1.0, th, ex[0] + dx, ey[0] + dy)
                r = rms(p)
                if best is None or r < best[0]:
                    best = (r, p)
    fit = minimize(rms, best[1], method="Nelder-Mead",
                   options=dict(xatol=0.5, fatol=0.01, maxiter=4000,
                                initial_simplex=None))
    return tuple(fit.x), fit.fun


def satellite_in_mesh_frame(params, extent, nx=1600, url=TCI_URL):
    """Resample the Sentinel-2 image onto a regular grid in MESH coordinates,
    so it can sit under matplotlib plots of the mesh (imshow with `extent`)."""
    os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    if os.path.exists("/root/.ccr/ca-bundle.crt"):
        os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
    x0, x1, y0, y1 = extent
    ny = int(nx * (y1 - y0) / (x1 - x0))
    gx, gy = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(y1, y0, ny))   # row 0 = top
    X, Y = to_utm(params, gx, gy)
    with rasterio.open(url) as src:
        win = rasterio.windows.from_bounds(X.min() - 100, Y.min() - 100, X.max() + 100,
                                           Y.max() + 100, src.transform)
        img = src.read(window=win)                                    # (3, rows, cols)
        wtr = src.window_transform(win)
    cols = (X - wtr.c) / wtr.a
    rows = (Y - wtr.f) / wtr.e
    rgb = np.stack([map_coordinates(img[b].astype(float), [rows, cols], order=1, cval=255)
                    for b in range(3)], axis=-1) / 255.0
    return np.clip(rgb, 0, 1)


def cached_satellite(res, cfg, extent):
    """Fit (once) and cache the georeference and the resampled image."""
    import json
    from pathlib import Path
    g = cfg["georef"]
    folder = Path(g["folder"])
    folder.mkdir(parents=True, exist_ok=True)
    pfile, ifile = folder / "georef.json", folder / "sentinel2_mesh_frame.png"
    if pfile.exists():
        info = json.loads(pfile.read_text())
    else:
        params, rms = fit_mesh_to_dem(res, folder / g["dem_tile"])
        info = {"scale": params[0], "theta_deg": float(np.degrees(params[1])),
                "tx": params[2], "ty": params[3], "rms_m": rms, "crs": UTM}
        pfile.write_text(json.dumps(info, indent=2))
    params = (info["scale"], np.radians(info["theta_deg"]), info["tx"], info["ty"])
    if not ifile.exists():
        import matplotlib.pyplot as plt
        plt.imsave(ifile, satellite_in_mesh_frame(params, extent))
    import matplotlib.image as mpimg
    return mpimg.imread(ifile)[..., :3], info
