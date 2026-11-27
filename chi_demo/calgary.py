"""Calgary 2013 (Bow + Elbow) flood: data, DEM, mesh and boundary conditions.

Data (public, low resolution on purpose: the point is the workflow):
- Terrain: Copernicus DEM GLO-30 (30 m DSM, includes buildings and trees).
- Flows: Water Survey of Canada daily means (ECCC hydrometric API):
    05BH008 Bow River below Bearspaw Dam   -> upstream inflow
    05BJ001 Elbow River below Glenmore Dam -> second inflow
    05BH004 Bow River at Calgary           -> check point (above the confluence)

Steps:
1. Mosaic the DEM tiles, reproject to UTM 11N at 30 m.
2. River centre lines = least-cost paths on "height above the local minimum",
   so they follow the valley bottom (the thalweg).
3. The DEM shows the river's WATER SURFACE, not its bed, so we "burn" a
   channel: lower the DEM along the centre line (Bow 2.5 m, Elbow 1.5 m).
4. Domain = corridors around both rivers, with flat ends where water enters
   (Bearspaw, Glenmore) and leaves (downstream Bow).
5. Mesh with Triangle, ~35 m near the rivers (the DEM is 30 m), coarser on high ground.
6. Downstream boundary: water level from a Manning rating curve of the
   outlet cross-section (normal depth), driven by the total inflow.
"""
import glob
import json
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import shapely
import triangle
from rasterio.merge import merge
from rasterio.transform import from_origin, rowcol
from rasterio.warp import Resampling, reproject, transform, transform_bounds
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import minimum_filter
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
from skimage.graph import route_through_array

CRS = "EPSG:32611"                       # UTM zone 11N, metres
BBOX = (-114.26, 50.93, -113.93, 51.13)  # lon/lat window around Calgary
TILES = ["N51_00_W115_00", "N51_00_W114_00", "N50_00_W115_00", "N50_00_W114_00"]
STATIONS = {                              # WSC station: (lon, lat, label)
    "05BH008": (-114.2253, 51.0994, "Bow below Bearspaw Dam"),
    "05BJ001": (-114.0932, 51.0128, "Elbow below Glenmore Dam"),
    "05BH004": (-114.0515, 51.0503, "Bow at Calgary"),
}
OUTLET_LONLAT = (-114.012, 50.975)       # Bow, ~8 km downstream of downtown
CONFLUENCE_LONLAT = (-114.043, 51.045)   # Elbow meets Bow at Fort Calgary
API = "https://api.weather.gc.ca/collections/hydrometric-daily-mean/items"


# ----------------------------------------------------------------- data ----
def download_dem(raw_dir):
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    for t in TILES:
        name = f"Copernicus_DSM_COG_10_{t}_DEM"
        out = raw_dir / f"{name}.tif"
        if not out.exists():
            url = f"https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif"
            urllib.request.urlretrieve(url, out)


def fetch_flows(start, end, csv_path):
    """Daily mean discharge (m3/s) for the three stations -> tidy CSV."""
    rows = []
    for st in STATIONS:
        url = (f"{API}?f=json&STATION_NUMBER={st}&datetime={start}/{end}"
               f"&limit=500&sortby=DATE")
        with urllib.request.urlopen(url, timeout=60) as r:
            for f in json.load(r)["features"]:
                p = f["properties"]
                rows.append({"station": st, "date": p["DATE"],
                             "discharge_m3s": p["DISCHARGE"], "level_m": p["LEVEL"]})
    df = pd.DataFrame(rows)
    df.to_csv(csv_path, index=False)
    return df


def load_dem(raw_dir, res=30.0):
    """Mosaic + reproject to UTM 11N. Returns (z, transform) with z[row, col]."""
    srcs = [rasterio.open(f) for f in sorted(glob.glob(str(Path(raw_dir) / "*.tif")))]
    mosaic, src_tr = merge(srcs, bounds=BBOX)
    left, bottom, right, top = transform_bounds("EPSG:4326", CRS, *BBOX)
    width, height = int((right - left) / res), int((top - bottom) / res)
    dst_tr = from_origin(left, top, res, res)
    z = np.full((height, width), np.nan, np.float32)
    reproject(mosaic[0], z, src_transform=src_tr, src_crs="EPSG:4326",
              dst_transform=dst_tr, dst_crs=CRS, resampling=Resampling.bilinear,
              dst_nodata=np.nan)
    z[z <= 0] = np.nan
    return z, dst_tr


def to_utm(lon, lat):
    x, y = transform("EPSG:4326", CRS, [lon], [lat])
    return x[0], y[0]


# --------------------------------------------------------------- rivers ----
def river_path(z, tr, start_xy, end_xy):
    """Least-cost path on height above the local (450 m) minimum: the thalweg."""
    zf = np.where(np.isnan(z), np.nanmax(z), z)
    relief = zf - minimum_filter(zf, size=15)
    cost = 1.0 + relief ** 2
    r0, c0 = rowcol(tr, *start_xy)
    r1, c1 = rowcol(tr, *end_xy)
    path, _ = route_through_array(cost, (r0, c0), (r1, c1), fully_connected=True, geometric=True)
    rows, cols = np.array(path).T
    xs, ys = rasterio.transform.xy(tr, rows, cols)
    return LineString(np.column_stack([xs, ys])).simplify(30)


def snap_to_river(z, tr, xy, radius_cells=25):
    """Move a point to the lowest DEM cell within ~750 m (the river)."""
    r, c = rowcol(tr, *xy)
    r0, c0 = max(r - radius_cells, 0), max(c - radius_cells, 0)
    win = z[r0:r + radius_cells + 1, c0:c + radius_cells + 1]
    rr, cc = np.unravel_index(np.nanargmin(win), win.shape)
    return rasterio.transform.xy(tr, r0 + rr, c0 + cc)


def burn_channel(z, tr, line, depth, half_width):
    """Lower the DEM along a river line (parabolic cross-section)."""
    rows, cols = np.indices(z.shape)
    xs, ys = rasterio.transform.xy(tr, rows.ravel(), cols.ravel())
    d = shapely.distance(line, shapely.points(np.column_stack([xs, ys]))).reshape(z.shape)
    cut = depth * np.clip(1 - (d / half_width) ** 2, 0, None)
    return z - cut


# ----------------------------------------------------------------- mesh ----
@dataclass
class CalgaryModel:
    x: np.ndarray
    y: np.ndarray
    triangles: np.ndarray
    bottom: np.ndarray         # burnt bed (m)
    depth0: np.ndarray         # initial depth: burnt channel filled to the DEM water surface
    boundary: np.ndarray       # boundary nodes, counter-clockwise, starting on a wall
    liquid: np.ndarray         # 0 = wall, 1 = Bow inflow, 2 = Elbow inflow, 3 = outlet
    bow: LineString
    elbow: LineString
    outlet_section: LineString
    domain: Polygon


def build_model(raw_dir):
    z, tr = load_dem(raw_dir)
    bearspaw = to_utm(*STATIONS["05BH008"][:2])
    glenmore = to_utm(*STATIONS["05BJ001"][:2])
    outlet = to_utm(*OUTLET_LONLAT)
    far = snap_to_river(z, tr, to_utm(-114.02, 50.945))         # well downstream, inside the DEM
    confluence = to_utm(*CONFLUENCE_LONLAT)
    # route the Bow far downstream, then cut it where it first passes the outlet
    # latitude, so the last segment points the way the river really flows
    full = np.array(river_path(z, tr, bearspaw, far).coords)
    cut = np.flatnonzero(full[:, 1] < outlet[1])[0]
    bow = LineString(full[:cut + 1])
    elbow = river_path(z, tr, glenmore, confluence)
    zb = burn_channel(z, tr, bow, depth=2.5, half_width=60)
    zb = burn_channel(zb, tr, elbow, depth=1.5, half_width=25)

    # corridors with flat ends where water enters/leaves
    corridor = unary_union([bow.buffer(1500, cap_style="flat"),
                            elbow.buffer(900, cap_style="flat")])
    west, south, east, north = rasterio.transform.array_bounds(z.shape[0], z.shape[1], tr)
    valid = shapely.box(west, south, east, north).buffer(-300)   # stay inside the DEM
    domain = corridor.intersection(valid)
    domain = max(getattr(domain, "geoms", [domain]), key=lambda g: g.area)
    domain = Polygon(domain.exterior).simplify(20)

    # mesh: coarse first, then refine by distance to the rivers
    ring = np.array(domain.exterior.coords)[:-1]
    seg = np.column_stack([np.arange(len(ring)), (np.arange(len(ring)) + 1) % len(ring)])
    m = triangle.triangulate({"vertices": ring, "segments": seg}, "pq30a20000")
    for _ in range(3):
        cx = m["vertices"][m["triangles"]].mean(axis=1)
        d = shapely.distance(unary_union([bow, elbow]), shapely.points(cx))
        target = np.where(d < 200, 600.0, np.where(d < 900, 3000.0, 15000.0))   # ~35 m at the rivers: no finer than the 30 m DEM
        m["triangle_max_area"] = target
        m = triangle.triangulate(m, "rpq30a")
    xy, tri = m["vertices"], m["triangles"].astype(int)

    rr, cc = rowcol(tr, xy[:, 0], xy[:, 1], op=lambda v: v)   # fractional row/col
    rc = np.column_stack([np.array(rr) - 0.5, np.array(cc) - 0.5])

    def sample(grid):
        return RegularGridInterpolator((np.arange(z.shape[0]), np.arange(z.shape[1])),
                                       np.nan_to_num(grid, nan=np.nanmax(grid)),
                                       bounds_error=False, fill_value=None)(rc)
    bottom = sample(zb)
    depth0 = np.clip(sample(z) - bottom, 0, None)   # = burnt depth: river at base-flow level

    # boundary loop, counter-clockwise
    edges = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(edges, axis=0, return_counts=True)
    nbr = {}
    for a, b in uniq[counts == 1]:
        nbr.setdefault(a, []).append(b)
        nbr.setdefault(b, []).append(a)
    loop, prev = [uniq[counts == 1][0][0]], None
    while True:
        step = [n for n in nbr[loop[-1]] if n != prev][0]
        if step == loop[0]:
            break
        prev = loop[-1]
        loop.append(step)
    loop = np.array(loop)
    if np.sum(xy[loop, 0] * np.roll(xy[loop, 1], -1) - np.roll(xy[loop, 0], -1) * xy[loop, 1]) < 0:
        loop = loop[::-1]

    # liquid boundaries: boundary nodes near each river end
    pts = shapely.points(xy[loop])
    liquid = np.zeros(len(loop), int)
    liquid[shapely.distance(Point(bow.coords[0]), pts) < 250] = 1      # Bow in
    liquid[shapely.distance(Point(elbow.coords[0]), pts) < 150] = 2    # Elbow in
    end, before = np.array(bow.coords[-1]), np.array(bow.coords[-2])
    normal = np.array([-(end - before)[1], (end - before)[0]])
    normal /= np.linalg.norm(normal)
    section = LineString([end - 600 * normal, end + 600 * normal])     # for the rating curve
    liquid[shapely.distance(Point(end), pts) < 600] = 3                 # outlet: all boundary within 600 m
    start = np.flatnonzero(liquid == 0)[0]                              # start on a wall
    loop, liquid = np.roll(loop, -start), np.roll(liquid, -start)

    return CalgaryModel(x=xy[:, 0], y=xy[:, 1], triangles=tri, bottom=bottom, depth0=depth0,
                        boundary=loop, liquid=liquid, bow=bow, elbow=elbow,
                        outlet_section=section, domain=domain)


def liquid_order(model):
    """Liquid boundary ids in the order TELEMAC numbers them (along the boundary)."""
    order = []
    for v in model.liquid:
        if v and (not order or order[-1] != v):
            order.append(v)
    return order


def rating_curve(model, n=0.035, slope=None):
    """Normal-depth Manning rating at the outlet section: water level -> Q."""
    xs = np.linspace(0, model.outlet_section.length, 300)
    pts = np.array([model.outlet_section.interpolate(s).coords[0] for s in xs])
    from scipy.interpolate import LinearNDInterpolator
    zsec = LinearNDInterpolator(np.column_stack([model.x, model.y]), model.bottom)(pts)
    ok = ~np.isnan(zsec)
    xs, zsec = xs[ok], zsec[ok]
    if slope is None:                                  # bed slope from the burnt thalweg
        s = np.linspace(0, model.bow.length, 200)
        p = np.array([model.bow.interpolate(v).coords[0] for v in s])
        zb = LinearNDInterpolator(np.column_stack([model.x, model.y]), model.bottom)(p)
        good = ~np.isnan(zb)
        slope = -np.polyfit(s[good], zb[good], 1)[0]
    levels = np.linspace(zsec.min() + 0.05, zsec.min() + 12, 120)
    q = []
    for h in levels:
        depth = np.clip(h - zsec, 0, None)
        area = np.trapezoid(depth, xs)
        wet = depth > 0
        perim = np.sum(np.hypot(np.diff(xs), np.diff(zsec))[wet[1:] | wet[:-1]])
        q.append(area * (area / max(perim, 1)) ** (2 / 3) * np.sqrt(slope) / n)
    # wetted perimeter can jump when new ground gets wet; keep Q(h) monotonic for interpolation
    return levels, np.maximum.accumulate(np.array(q)), slope
