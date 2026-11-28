"""Approach 2: rain-on-mesh with pipes, two-way coupled (TelApy + pyswmm).

Usage (after `source telemac_env.sh`):
    python run_coupled_2way.py            # also re-runs Approach 1 on the same mesh

Approach 1 (for comparison, same mesh and storm): SWMM does the hydrology
(subcatchments) and the pipes; its node flooding goes to TELEMAC one-way.

Outputs in data/telemac/urban2way/ and media/urban2way_*.
"""
import json
import shutil
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from swmm_api import SwmmInput

from chi_demo.coupling import CFS, FT, FT3, InletParams, Ledger, exchange_nodes, inlet_flow, nodal_areas
from chi_demo.storms import design_storms
from chi_demo.urban_mesh import build_surface, write_geometry
from run_urban_2d import CN_FORTRAN, FE_NUMERICS, PLUIE, write_cas, write_hyetograph

warnings.filterwarnings("ignore")


def pipes_only_inp(src, dst, hours):
    """SWMM model with the subcatchments removed: SWMM only routes pipes."""
    inp = SwmmInput.read_file(src)
    for sec in ["SUBCATCHMENTS", "SUBAREAS", "INFILTRATION", "POLYGONS", "COVERAGES",
                "LOADINGS", "LID_USAGE", "LID_CONTROLS"]:
        if sec in inp:
            del inp[sec]
    import datetime as dt
    opt = inp["OPTIONS"]
    start = dt.datetime.combine(opt["START_DATE"], opt["START_TIME"])
    end = start + dt.timedelta(hours=hours)
    opt["END_DATE"], opt["END_TIME"] = end.date(), end.time()
    inp.write_file(dst)
    rim = {n: (j.elevation + j.depth_max) * FT for n, j in inp["JUNCTIONS"].items()}
    return rim


def run_two_way(cfg, case, surf, rim, inp_path, params, exchange_dt, radius, ncores=1):
    from mpi4py import MPI
    from pyswmm import Nodes, Simulation
    from telapy.api.t2d import Telemac2d

    area = nodal_areas(surf.x, surf.y, surf.triangles)
    holes = {n: surf.manholes[n] for n in rim}                       # junctions only
    ex = exchange_nodes(surf.x, surf.y, holes, radius)
    ledger = Ledger()
    duration = cfg["urban2d"]["duration_min"] * 60.0

    import os
    cwd = os.getcwd()
    os.chdir(case)
    t2d = Telemac2d("t2d_2way.cas", user_fortran=CN_FORTRAN, comm=MPI.COMM_WORLD,
                    stdout=int(os.environ.get("T2D_STDOUT", 0)), recompile=True)
    t2d.set_case()
    t2d.set("MODEL.NTIMESTEPS", 10 ** 8)     # variable dt: stop on time, not on a step count
    t2d.init_state_default()

    def t2d_advance(t_target):
        while t2d.get("MODEL.AT") < t_target - 1e-6:
            t2d.run_one_time_step()

    with Simulation(str(inp_path)) as sim:
        sim.step_advance(exchange_dt)
        nodes = {n: Nodes(sim)[n] for n in rim}
        outfall = Nodes(sim)["18"]
        flooded_before = {n: 0.0 for n in rim}
        steps = iter(sim)
        next(steps)                                    # SWMM to t = exchange_dt (no inflow yet)
        t = float(exchange_dt)
        t2d_advance(t)
        while t < duration:
            h = t2d.get_array("MODEL.WATERDEPTH")
            q_in = {}
            for n, idx in ex.items():                  # 1. surface -> pipe
                v_avail = float(np.sum(h[idx] * area[idx]))
                h_s = v_avail / float(np.sum(area[idx]))
                d_p = nodes[n].head * FT - rim[n]
                q = inlet_flow(h_s, d_p, params)
                q = min(q, params.max_fraction * v_avail / exchange_dt)
                if q > 0:
                    h[idx] *= 1 - q * exchange_dt / v_avail     # remove proportionally to depth
                q_in[n] = q
                nodes[n].generated_inflow(q / CFS)
                if os.environ.get("COUPLING_DEBUG") and n == "22" and int(t) % 600 == 0:
                    print(f"t={t:.0f} h_s={h_s:.3f} d_p={d_p:.3f} q={q:.3f} "
                          f"AT={t2d.get('MODEL.AT'):.1f} head_ft={nodes[n].head:.2f}", flush=True)
            ledger.to_pipes += sum(q_in.values()) * exchange_dt

            next(steps)                                # 2. pipes advance to t + dt
            t += exchange_dt
            v_flood = {}
            for n, idx in ex.items():                  # 3. pipe -> surface (surcharge)
                cum = nodes[n].statistics["flooding_volume"] * FT3
                v = max(cum - flooded_before[n], 0.0)
                flooded_before[n] = cum
                if v > 0:
                    h[idx] += v / float(np.sum(area[idx]))
                v_flood[n] = v
            ledger.to_surface += sum(v_flood.values())
            t2d.set_array("MODEL.WATERDEPTH", h)
            t2d_advance(t)                             # 4. surface advances to t + dt
            ledger.rows.append({"t_s": t, "inlet_m3s": sum(q_in.values()),
                                "surcharge_m3s": sum(v_flood.values()) / exchange_dt,
                                "outfall_m3s": outfall.total_inflow * CFS})
    t2d.finalize()
    del t2d
    os.chdir(cwd)
    return ledger


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--minutes", type=float, help="shorter test run")
    args = ap.parse_args()
    cfg = yaml.safe_load(open("config.yaml"))
    if args.minutes:
        cfg["urban2d"]["duration_min"] = args.minutes
    u = cfg["urban2d"]
    c2 = cfg["urban2way"]
    case = Path(c2["case_dir"]).resolve()
    case.mkdir(parents=True, exist_ok=True)
    surf = build_surface(cfg["paths"]["swmm_base_inp"], max_area=u["max_triangle_area_m2"])
    # rain only on the SWMM subcatchments: CN = 1 (no runoff) on the margin
    cn = np.where(surf.in_catchment, surf.cn, 1.0)
    surf_rain = type(surf)(**{**surf.__dict__, "cn": cn})
    write_geometry(surf_rain, case / "geo_example1.slf", case / "geo_example1.cli")
    outlet_level = surf.bottom[surf.boundary[surf.outlet]].min() - 0.10
    duration = u["duration_min"] * 60.0
    storm = design_storms(cfg["storms"])[u["storm"]]
    depth = write_hyetograph(storm, case / "hyetograph.txt")
    shutil.copytree(Path(cfg["paths"]["telemac_root"]) / PLUIE / CN_FORTRAN, case / CN_FORTRAN,
                    dirs_exist_ok=True)
    # DURATION is set 1 h longer than the coupled run: the Python loop stops at
    # `duration`, so TELEMAC never reaches its own last-step logic, which fails
    # with a variable time step when driven through the API
    write_cas(case / "t2d_2way.cas", "EX1 RAIN ON MESH WITH PIPES", "r2d_2way.slf", duration + 3600,
              outlet_level, {
                  **FE_NUMERICS,
                  "RAINFALL-RUNOFF MODEL": "1",
                  "ANTECEDENT MOISTURE CONDITIONS": "2",
                  "OPTION FOR INITIAL ABSTRACTION RATIO": "1",
                  "RAIN OR EVAPORATION": "YES",
                  "RAIN OR EVAPORATION IN MM PER DAY": "0.",
                  "DURATION OF RAIN OR EVAPORATION IN HOURS": f"{duration / 3600:.1f}",
                  "NUMBER OF PRIVATE ARRAYS": "4",
                  "NAMES OF PRIVATE VARIABLES": "'CN'",
                  "FORMATTED DATA FILE 1": "'hyetograph.txt'",
              })
    swmm_dir = Path(cfg["paths"]["swmm_runs_dir"]).resolve()
    src = swmm_dir / f"{u['swmm_scenario']}.inp"
    inp_pipes = case / "pipes_only.inp"
    rim = pipes_only_inp(src, inp_pipes, u["duration_min"] / 60 + 0.1)   # SWMM runs a little past the end
    params = InletParams(**c2.get("inlet", {}))
    print(f"Mesh {len(surf.x)} nodes; storm {depth:.1f} mm; exchange every {c2['exchange_dt_s']} s")
    t0 = time.perf_counter()
    ledger = run_two_way(cfg, case, surf, rim, inp_pipes, params, c2["exchange_dt_s"],
                         c2["exchange_radius_m"])
    sec = time.perf_counter() - t0
    pd.DataFrame(ledger.rows).to_csv(case / "exchange_timeseries.csv", index=False)
    summary = {"runtime_s": round(sec, 1), "to_pipes_m3": round(ledger.to_pipes, 1),
               "to_surface_m3": round(ledger.to_surface, 1),
               "storm_depth_mm": round(depth, 1), "inlet": params.__dict__}
    (case / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
