"""Build a TELEMAC-2D surface mesh for the EPA SWMM Example 1 catchment.

EPA Example 1 has no real terrain: its map is schematic (map units, no CRS).
So we build a SYNTHETIC but consistent surface:

1. Scale the map to metres so the drawn subcatchments have the same area
   as SWMM's area attributes (one factor for the whole map), so rain on the
   mesh and rain in SWMM fall on the same 28.7 ha.
2. Ground level at each manhole = invert + max depth (the rim), in metres.
   A smooth thin-plate-spline surface passes through those rim levels.
3. Streets follow the pipe alignments (pipes are usually under streets):
   the ground is lowered 0.25 m in an 8 m wide corridor, so surface water
   travels along streets as it would in a real town.
4. Curve Number (for rain-on-mesh losses) comes from each subcatchment's
   imperviousness: CN = 98 x imp + 74 x (1 - imp)   (74 = open space, HSG C).
5. Mesh: Shewchuk's Triangle (quality, max area), with street centre lines
   and manholes as constraints so sources sit exactly on mesh nodes.
6. Boundary: walls everywhere except a short free-outflow section at the
   outfall (node 18), so water can leave the catchment there.
"""
import warnings
from dataclasses import dataclass

import numpy as np
import shapely
import triangle
from scipy.interpolate import RBFInterpolator
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
from swmm_api import SwmmInput

warnings.filterwarnings("ignore", module="swmm_api")
FT = 0.3048


@dataclass
class UrbanSurface:
    x: np.ndarray            # node x (m)
    y: np.ndarray            # node y (m)
    triangles: np.ndarray    # (n_elem, 3) 0-based
    bottom: np.ndarray       # bed elevation (m)
    cn: np.ndarray           # SCS curve number per node
    in_catchment: np.ndarray # bool per node: inside a SWMM subcatchment polygon
    boundary: np.ndarray     # boundary node indices, counter-clockwise
    outlet: np.ndarray       # bool per boundary node: free outflow
    manholes: dict           # name -> (x, y) in metres
    scale: float             # metres per map unit
    origin: tuple            # map-unit origin that became (0, 0)


def map_scale_by_area(inp):
    """Metres per map unit, so the drawn subcatchment polygons have the same
    total area as SWMM's subcatchment area attributes (acres). This keeps the
    rain volume identical when rain falls on the 2D mesh instead of SWMM."""
    drawn = sum(shapely.make_valid(Polygon(p.polygon)).area for p in inp["POLYGONS"].values())
    modelled = sum(sc.area for sc in inp["SUBCATCHMENTS"].values()) * 4046.86   # acres -> m2
    return float(np.sqrt(modelled / drawn))


def map_scale(inp):
    """Metres per map unit, so drawn pipe lengths match modelled lengths."""
    c = inp["COORDINATES"]
    drawn = sum(np.hypot(c[k.to_node].x - c[k.from_node].x, c[k.to_node].y - c[k.from_node].y)
                for k in inp["CONDUITS"].values())
    modelled = sum(k.length * FT for k in inp["CONDUITS"].values())
    return modelled / drawn


def build_surface(inp_path, max_area=12.0, street_halfwidth=4.0, street_depth=0.25):
    inp = SwmmInput.read_file(inp_path)
    s = map_scale_by_area(inp)     # rain volume on the mesh = rain volume in SWMM
    polys_map = {n: p.polygon for n, p in inp["POLYGONS"].items()}
    x0 = min(px for poly in polys_map.values() for px, _ in poly)
    y0 = min(py for poly in polys_map.values() for _, py in poly)

    def to_m(x, y):
        return (x - x0) * s, (y - y0) * s

    manholes = {n: to_m(c.x, c.y) for n, c in inp["COORDINATES"].items()}

    # make_valid repairs EPA polygon 4, which crosses itself
    subs = {n: shapely.make_valid(Polygon([to_m(*pt) for pt in poly])) for n, poly in polys_map.items()}

    # --- street centre lines along the conduits ------------------------------
    streets = []
    for name, cd in inp["CONDUITS"].items():
        pts = [manholes[cd.from_node]]
        if "VERTICES" in inp and name in inp["VERTICES"]:
            pts += [to_m(*v) for v in inp["VERTICES"][name].vertices]
        pts.append(manholes[cd.to_node])
        streets.append(LineString(pts))
    street_net = unary_union(streets)

    # --- domain = subcatchments + street corridors + manholes, gaps closed ---
    parts = list(subs.values()) + [street_net.buffer(10)] + \
        [Point(p).buffer(15) for p in manholes.values()]
    domain = unary_union(parts).buffer(15).buffer(-13)     # close ~10 m slits between drawn polygons
    domain = max(getattr(domain, "geoms", [domain]), key=lambda g: g.area)
    domain = Polygon(domain.exterior).simplify(1.0)

    # --- Triangle input: boundary loop + street segments + manhole points ---
    # Triangle crashes on duplicate points, so every vertex goes through vid()
    verts, segs, index = [], [], {}

    def vid(pt):
        key = (round(pt[0], 3), round(pt[1], 3))
        if key not in index:
            index[key] = len(verts)
            verts.append(key)
        return index[key]

    ring = [vid(p) for p in list(domain.exterior.coords)[:-1]]
    segs += [(ring[i], ring[(i + 1) % len(ring)]) for i in range(len(ring))]
    for line in streets:
        line = line.intersection(domain.buffer(-1.0))   # keep constraints inside
        for part in getattr(line, "geoms", [line]):
            # densify so the mesh follows the street at ~6 m spacing
            ids = [vid(c) for c in shapely.segmentize(part, 6.0).coords]
            segs += [(a, b) for a, b in zip(ids[:-1], ids[1:]) if a != b]
    segs = list({tuple(sorted(sg)) for sg in segs})
    mesh = triangle.triangulate({"vertices": np.array(verts), "segments": np.array(segs)},
                                f"pq30a{max_area}")
    xy, tri = mesh["vertices"], mesh["triangles"]
    x, y = xy[:, 0], xy[:, 1]

    # --- ground surface through manhole rim levels ---------------------------
    rim = {n: (j.elevation + j.depth_max) * FT for n, j in inp["JUNCTIONS"].items()}
    for n, o in inp["OUTFALLS"].items():
        rim[n] = (o.elevation + 3.0) * FT                 # ground ~3 ft above outfall invert
    names = list(rim)
    pts = np.array([manholes[n] for n in names])
    surf = RBFInterpolator(pts, np.array([rim[n] for n in names]),
                           kernel="thin_plate_spline", smoothing=5.0)
    z = surf(xy)
    d_street = shapely.distance(street_net, shapely.points(xy))     # metres to nearest street
    w = np.clip(1 - (d_street - street_halfwidth) / 3.0, 0, 1)      # 1 on street, 0 beyond kerb zone
    z = z - street_depth * w

    # --- curve number from subcatchment imperviousness ----------------------
    cn = np.full(len(x), 98 * 0.3 + 74 * 0.7)
    in_catchment = np.zeros(len(x), bool)
    for name, poly in subs.items():
        imp = inp["SUBCATCHMENTS"][name].imperviousness / 100
        inside = shapely.contains_xy(poly, x, y)
        cn[inside] = 98 * imp + 74 * (1 - imp)
        in_catchment |= inside

    # --- boundary loop (edges used by one triangle), counter-clockwise ------
    edges = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(edges, axis=0, return_counts=True)
    bedges = uniq[counts == 1]
    nxt = {}
    for a, b in bedges:
        nxt.setdefault(a, []).append(b)
        nxt.setdefault(b, []).append(a)
    loop = [bedges[0][0]]
    prev = None
    while True:
        cur = loop[-1]
        options = [n for n in nxt[cur] if n != prev]
        step = options[0]
        if step == loop[0]:
            break
        prev = cur
        loop.append(step)
    loop = np.array(loop)
    area2 = np.sum(x[loop] * np.roll(y[loop], -1) - np.roll(x[loop], -1) * y[loop])
    if area2 < 0:
        loop = loop[::-1]

    ox, oy = manholes[list(inp["OUTFALLS"])[0]]
    outlet = np.hypot(x[loop] - ox, y[loop] - oy) < 25.0              # 50 m wide outlet

    return UrbanSurface(x=x, y=y, triangles=tri.astype(int), bottom=z, cn=cn,
                        in_catchment=in_catchment,
                        boundary=loop, outlet=outlet, manholes=manholes,
                        scale=s, origin=(x0, y0))


def write_geometry(surf, slf_path, cli_path):
    """Write the Selafin geometry (BOTTOM + CN) and the .cli boundary file
    with TELEMAC's own Python class (needs `source telemac_env.sh`)."""
    from data_manip.extraction.telemac_file import TelemacFile

    out = TelemacFile(str(slf_path), bnd_file=str(cli_path), access="w", overwrite=True)
    out.add_header("EPA SWMM EXAMPLE 1 SURFACE - SYNTHETIC DEM", date=np.array([1998, 1, 1, 0, 0, 0]))
    out.add_mesh(surf.x, surf.y, surf.triangles)
    n = len(surf.boundary)
    # walls (2) everywhere; at the outlet: prescribed water level (5) and
    # free velocity (4). The level is set just below the outlet ground, so
    # the outlet acts as a free fall: water leaves, nothing flows back in.
    lih = np.where(surf.outlet, 5, 2)
    liu = np.where(surf.outlet, 4, 2)
    out.add_bnd(surf.boundary, lihbor=lih, liubor=liu, livbor=liu)
    out.add_variable("BOTTOM", "M")
    out.add_variable("CN", "")
    out.add_data_value("BOTTOM", 0, surf.bottom)
    out.add_data_value("CN", 0, surf.cn)
    out.write()
    out.close()
    return n
