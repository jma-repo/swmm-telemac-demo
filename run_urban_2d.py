"""Part B -> 2D: TELEMAC-2D on the EPA SWMM Example 1 surface.

Two scenarios on the same mesh, same storm (100-yr +30% Chicago):

  coupled : one-way 1D -> 2D. SWMM routes rain through the pipes; the water
            that overflows each manhole (SWMM "node flooding" hydrograph)
            is injected into TELEMAC as a point source at that manhole.
  rain    : rain-on-mesh, no pipes. The same hyetograph falls directly on
            the mesh, with SCS Curve Number losses from imperviousness
            (official TELEMAC 'pluie' example user Fortran, as shipped).

Usage (after `source telemac_env.sh` and `python run_swmm_scenarios.py`):
    python run_urban_2d.py               # build mesh + run both
    python run_urban_2d.py --only coupled
"""
import argparse
import json
import shutil
import warnings
from pathlib import Path

import numpy as np
import yaml
from swmm_api import SwmmOutput

from chi_demo.storms import design_storms
from chi_demo.urban_mesh import build_surface, write_geometry
from run_telemac import parse_mass_balance, run_case

warnings.filterwarnings("ignore", module="swmm_api")
CFS = 0.0283168
PLUIE = "examples/telemac2d/pluie"
CN_FORTRAN = "user_fortran-cn_geo_hyetograph"   # official example, used unchanged

COMMON = {
    "GEOMETRY FILE": "'geo_example1.slf'",
    "BOUNDARY CONDITIONS FILE": "'geo_example1.cli'",
    "EQUATIONS": "'SAINT-VENANT FV'",
    "FINITE VOLUME SCHEME": "5",                    # HLLC: robust wetting/drying
    "VARIABLE TIME-STEP": "YES",
    "DESIRED COURANT NUMBER": "0.9",
    "TIME STEP": "60.",                             # output every 60 s (dt adapts below it)
    "GRAPHIC PRINTOUT PERIOD": "1",
    "LISTING PRINTOUT PERIOD": "10",
    "DIFFUSION OF VELOCITY": "NO",
    "LAW OF BOTTOM FRICTION": "4",                  # Manning
    "FRICTION COEFFICIENT": "0.025",                # urban mix of streets and lots
    "INITIAL CONDITIONS": "'ZERO DEPTH'",
    "MASS-BALANCE": "YES",
    "VARIABLES FOR GRAPHIC PRINTOUTS": "U,V,H,S,B",
}


# Finite-element set-up with a FIXED time step. Needed for the two-way run:
# through the Python API, one "time step" of the finite-volume solver with a
# variable time step runs to the end of the simulation, so it cannot be
# coupled step by step. Settings follow the official 'pluie' rain example and
# the Malpasset case (NERD advection, tidal flats). Used by both approaches.
FE_NUMERICS = {
    "EQUATIONS": "'SAINT-VENANT FE'",
    "VARIABLE TIME-STEP": "NO",
    "TIME STEP": "1.",
    "GRAPHIC PRINTOUT PERIOD": "60",                 # every 60 s
    "LISTING PRINTOUT PERIOD": "600",
    "TREATMENT OF THE LINEAR SYSTEM": "2",           # wave equation
    "TYPE OF ADVECTION": "14;5",                     # NERD: positive depths on wet/dry fronts
    "SUPG OPTION": "0;0",
    "MAXIMUM NUMBER OF ITERATIONS FOR ADVECTION SCHEMES": "50",
    "TIDAL FLATS": "YES",
    "OPTION FOR THE TREATMENT OF TIDAL FLATS": "1",
    "TREATMENT OF NEGATIVE DEPTHS": "2",
    "MASS-LUMPING ON H": "1.",
    "CONTINUITY CORRECTION": "YES",
    "FREE SURFACE GRADIENT COMPATIBILITY": "0.9",
    "SOLVER": "1",
    "SOLVER ACCURACY": "1.E-6",
    "MAXIMUM NUMBER OF ITERATIONS FOR SOLVER": "200",
    "TURBULENCE MODEL": "1",
    "VELOCITY DIFFUSIVITY": "1.E-6",
}


def write_cas(path, title, results, duration_s, outlet_level, extra):
    keys = {"TITLE": f"'{title}'", "RESULTS FILE": f"'{results}'",
            "DURATION": f"{duration_s:.1f}", **COMMON,
            "PRESCRIBED ELEVATIONS": f"{outlet_level:.2f}", **extra}
    if "SAINT-VENANT FE" in keys["EQUATIONS"]:          # drop finite-volume-only keys
        for k in ("FINITE VOLUME SCHEME", "DESIRED COURANT NUMBER", "DIFFUSION OF VELOCITY"):
            keys.pop(k, None)
    lines = ["/ written by run_urban_2d.py"]
    for k, v in keys.items():
        # TELEMAC reads only 72 characters per line: wrap long lists after ';'
        line = f"{k} = "
        for i, part in enumerate(v.split(";")):
            piece = part + (";" if i < v.count(";") else "")
            if len(line) + len(piece) > 70:
                lines.append(line)
                line = "  "
            line += piece
        lines.append(line)
    path.write_text("\n".join(lines) + "\n")


def write_hyetograph(storm_df, path):
    """Block hyetograph for the official CN user Fortran: 'T(s) depth(mm)'.
    Each line's depth falls between the previous time and this one."""
    rows = ["#HYETOGRAPH FILE", "#T (s) RAINFALL (mm)", "0. 0."]
    for t0, mm in zip(storm_df.t_start_min, storm_df.depth_mm):
        rows.append(f"{(t0 + 5) * 60:.0f}. {mm:.4f}")
    rows.append("1000000. 0.")                    # dry after the storm
    path.write_text("\n".join(rows) + "\n")
    return float(storm_df.depth_mm.sum())


def write_sources(out_path, surf, path, minutes):
    """SWMM node flooding (cfs, 1-min) -> TELEMAC sources file (m3/s).
    Returns the source names, x, y and the injected volume (m3)."""
    df = SwmmOutput(out_path).to_frame()
    flood = {n: df[("node", n, "flooding")].values * CFS for n in surf.manholes
             if ("node", n, "flooding") in df.columns}
    flood = {n: q[:minutes] for n, q in flood.items() if q.max() > 0}
    names = list(flood)
    t = np.arange(1, minutes + 1) * 60.0          # SWMM reports at the END of each minute
    rows = ["# SWMM node flooding injected as TELEMAC point sources",
            "T " + " ".join(f"Q({i + 1})" for i in range(len(names))),
            "s " + " ".join("m3/s" for _ in names),
            "-3600. " + " ".join("0." for _ in names),   # TELEMAC also reads t - dt
            "0. " + " ".join("0." for _ in names)]
    for k in range(len(t)):
        rows.append(f"{t[k]:.0f}. " + " ".join(f"{flood[n][k]:.5f}" for n in names))
    path.write_text("\n".join(rows) + "\n")
    volume = sum(float(q.sum()) * 60.0 for q in flood.values())
    xs = [surf.manholes[n][0] for n in names]
    ys = [surf.manholes[n][1] for n in names]
    return names, xs, ys, volume


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    u = cfg["urban2d"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["coupled", "rain"])
    ap.add_argument("--ncores", type=int, default=cfg["telemac"]["ncores"])
    args = ap.parse_args()

    case = Path(u["case_dir"]).resolve()
    case.mkdir(parents=True, exist_ok=True)
    surf = build_surface(cfg["paths"]["swmm_base_inp"], max_area=u["max_triangle_area_m2"])
    write_geometry(surf, case / "geo_example1.slf", case / "geo_example1.cli")
    print(f"Mesh: {len(surf.x)} nodes, {len(surf.triangles)} triangles, "
          f"{surf.outlet.sum()} outlet nodes, map scale {surf.scale:.4f} m/unit")
    duration = u["duration_min"] * 60.0
    outlet_level = surf.bottom[surf.boundary[surf.outlet]].min() - 0.10   # free fall at outlet
    summary = {}

    if args.only in (None, "coupled"):
        swmm_out = Path(cfg["paths"]["swmm_runs_dir"]) / f"{u['swmm_scenario']}.out"
        names, xs, ys, vol = write_sources(swmm_out, surf, case / "sources_swmm.txt", u["duration_min"])
        print(f"Coupled: {len(names)} flooding manholes, {vol:.0f} m3 injected")
        write_cas(case / "t2d_coupled.cas", "EX1 SWMM FLOODING ON 2D SURFACE",
                  "r2d_coupled.slf", duration, outlet_level, {
                      **FE_NUMERICS,                 # same numerics as the two-way run
                      "ABSCISSAE OF SOURCES": ";".join(f"{v:.2f}" for v in xs),
                      "ORDINATES OF SOURCES": ";".join(f"{v:.2f}" for v in ys),
                      "WATER DISCHARGE OF SOURCES": ";".join("0." for _ in xs),
                      "SOURCES FILE": "'sources_swmm.txt'",
                  })
        sec = run_case(case / "t2d_coupled.cas", args.ncores, case / "t2d_coupled.log")
        summary["coupled"] = {"runtime_s": round(sec, 1), "sources": names,
                              "swmm_flood_volume_m3": round(vol, 1),
                              **parse_mass_balance(case / "t2d_coupled.log")}

    if args.only in (None, "rain"):
        storm = design_storms(cfg["storms"])[u["storm"]]
        depth = write_hyetograph(storm, case / "hyetograph.txt")
        src = Path(cfg["paths"]["telemac_root"]) / PLUIE / CN_FORTRAN
        shutil.copytree(src, case / CN_FORTRAN, dirs_exist_ok=True)
        print(f"Rain-on-mesh: {depth:.1f} mm storm, CN {surf.cn.min():.0f}-{surf.cn.max():.0f}")
        write_cas(case / "t2d_rain.cas", "EX1 RAIN ON MESH NO PIPES",
                  "r2d_rain.slf", duration, outlet_level, {
                      "FORTRAN FILE": f"'{CN_FORTRAN}'",
                      "RAINFALL-RUNOFF MODEL": "1",          # SCS curve number
                      "ANTECEDENT MOISTURE CONDITIONS": "2",
                      "OPTION FOR INITIAL ABSTRACTION RATIO": "1",
                      "RAIN OR EVAPORATION": "YES",
                      "RAIN OR EVAPORATION IN MM PER DAY": "0.",   # hyetograph file is used instead
                      "DURATION OF RAIN OR EVAPORATION IN HOURS": f"{u['duration_min'] / 60:.1f}",
                      "NUMBER OF PRIVATE ARRAYS": "4",
                      "NAMES OF PRIVATE VARIABLES": "'CN'",
                      "FORMATTED DATA FILE 1": "'hyetograph.txt'",
                  })
        sec = run_case(case / "t2d_rain.cas", args.ncores, case / "t2d_rain.log")
        summary["rain"] = {"runtime_s": round(sec, 1), "storm_depth_mm": round(depth, 1),
                           **parse_mass_balance(case / "t2d_rain.log")}

    print(json.dumps(summary, indent=2))
    old = case / "urban_summary.json"
    merged = json.loads(old.read_text()) if old.exists() else {}
    merged.update(summary)
    old.write_text(json.dumps(merged, indent=2))


if __name__ == "__main__":
    main()
