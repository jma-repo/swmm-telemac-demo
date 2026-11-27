"""Calgary June 2013 flood (Bow + Elbow rivers) with openTELEMAC-2D.

Usage (after `source telemac_env.sh`):
    python run_calgary.py --download   # fetch DEM tiles + WSC flows (once)
    python run_calgary.py              # build mesh, write inputs, run TELEMAC

Inputs it writes in data/calgary/case/:
    geo_calgary.slf / .cli   mesh, bed elevation, boundary types
    liquid_boundaries.txt    Bow and Elbow inflow (WSC daily means) + outlet level
    t2d_calgary.cas          steering file
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from chi_demo.calgary import (build_model, download_dem, fetch_flows, liquid_order,
                              rating_curve)
from run_telemac import parse_mass_balance, run_case

INFLOW_STATION = {1: "05BH008", 2: "05BJ001"}     # liquid id -> WSC station


def inflow_series(flows, start, end, step_s=3600):
    """Daily means placed at noon, linearly interpolated to hourly values."""
    t = pd.date_range(start, end, freq=f"{step_s}s")
    out = {"T": (t - t[0]).total_seconds()}
    for lid, st in INFLOW_STATION.items():
        d = flows[flows.station == st].copy()
        d["time"] = pd.to_datetime(d.date) + pd.Timedelta(hours=12)
        s = d.set_index("time").discharge_m3s.astype(float)
        out[lid] = np.interp(t.view("int64"), s.index.view("int64"), s.values)
    return pd.DataFrame(out, index=t)


def write_geometry(model, slf, cli):
    from data_manip.extraction.telemac_file import TelemacFile
    out = TelemacFile(str(slf), bnd_file=str(cli), access="w", overwrite=True)
    out.add_header("CALGARY 2013 BOW AND ELBOW - COPERNICUS GLO-30",
                   date=np.array([2013, 6, 19, 0, 0, 0]))
    out.add_mesh(model.x, model.y, model.triangles)
    # wall = 2 2 2; inflow = 4 5 5 (prescribed discharge); outlet = 5 4 4 (prescribed level)
    lih = np.select([model.liquid == 0, model.liquid == 3], [2, 5], default=4)
    liu = np.select([model.liquid == 0, model.liquid == 3], [2, 4], default=5)
    out.add_bnd(model.boundary, lihbor=lih, liubor=liu, livbor=liu)
    out.add_variable("BOTTOM", "M")
    out.add_data_value("BOTTOM", 0, model.bottom)
    out.write()
    out.close()


def write_initial_state(model, path):
    """Initial state for TELEMAC: rivers filled to the DEM water surface, at rest."""
    from data_manip.extraction.telemac_file import TelemacFile
    out = TelemacFile(str(path), access="w", overwrite=True)
    out.add_header("CALGARY INITIAL STATE", date=np.array([2013, 6, 19, 0, 0, 0]))
    out.add_mesh(model.x, model.y, model.triangles)
    for name, unit, values in [("VELOCITY U", "M/S", 0.0), ("VELOCITY V", "M/S", 0.0),
                               ("WATER DEPTH", "M", model.depth0), ("BOTTOM", "M", model.bottom)]:
        out.add_variable(name, unit)
        out.add_data_value(name, 0, values)
    out.write()
    out.close()


def write_liquid_file(series, order, levels, qs, path):
    """TELEMAC liquid boundaries file: columns in TELEMAC's boundary numbering."""
    q_total = series[1] + series[2]
    stage = np.interp(q_total, qs, levels)          # outlet level from the rating curve
    names, units, cols = ["T"], ["s"], [series["T"].values]
    for k, lid in enumerate(order, start=1):
        if lid == 3:
            names.append(f"SL({k})"), units.append("m"), cols.append(stage)
        else:
            names.append(f"Q({k})"), units.append("m3/s"), cols.append(series[lid].values)
    rows = ["# Calgary 2013: WSC daily means (05BH008 Bow, 05BJ001 Elbow) + rating-curve outlet level",
            " ".join(names), " ".join(units)]
    rows += [" ".join(f"{v:.3f}" for v in r) for r in np.column_stack(cols)]
    path.write_text("\n".join(rows) + "\n")
    return stage


def write_cas(path, order, first, duration_s):
    q = {lid: first[lid] for lid in (1, 2)}
    flows = ";".join(f"{q[lid]:.1f}" if lid != 3 else "0." for lid in order)
    levels = ";".join(f"{first['stage']:.2f}" if lid == 3 else "0." for lid in order)
    keys = [
        ("TITLE", "'CALGARY JUNE 2013 FLOOD'"),
        ("GEOMETRY FILE", "'geo_calgary.slf'"),
        ("BOUNDARY CONDITIONS FILE", "'geo_calgary.cli'"),
        ("LIQUID BOUNDARIES FILE", "'liquid_boundaries.txt'"),
        ("RESULTS FILE", "'r2d_calgary.slf'"),
        ("PRESCRIBED FLOWRATES", flows),
        ("PRESCRIBED ELEVATIONS", levels),
        ("ORIGINAL DATE OF TIME", "2013;6;19"),
        ("EQUATIONS", "'SAINT-VENANT FV'"),
        ("FINITE VOLUME SCHEME", "5"),
        ("VARIABLE TIME-STEP", "YES"),
        ("DESIRED COURANT NUMBER", "0.9"),
        ("TIME STEP", "1800."),                 # results every 30 min
        ("GRAPHIC PRINTOUT PERIOD", "1"),
        ("LISTING PRINTOUT PERIOD", "4"),
        ("DURATION", f"{duration_s:.1f}"),
        ("DIFFUSION OF VELOCITY", "NO"),
        ("LAW OF BOTTOM FRICTION", "4"),
        ("FRICTION COEFFICIENT", "0.035"),      # Manning n, channel + urban floodplain
        ("PREVIOUS COMPUTATION FILE", "'init_calgary.slf'"),   # rivers at base-flow level (v9: no
                                                              # COMPUTATION CONTINUED keyword needed)
        ("INITIAL TIME SET TO ZERO", "YES"),
        ("MASS-BALANCE", "YES"),
        ("VARIABLES FOR GRAPHIC PRINTOUTS", "U,V,H,B"),
    ]
    path.write_text("/ written by run_calgary.py\n" + "\n".join(f"{k} = {v}" for k, v in keys) + "\n")


def main():
    cfg = yaml.safe_load(open("config.yaml"))["calgary"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--ncores", type=int, default=4)
    args = ap.parse_args()
    raw, case = Path(cfg["raw_dir"]), Path(cfg["case_dir"]).resolve()
    case.mkdir(parents=True, exist_ok=True)
    flows_csv = Path(cfg["flows_csv"])
    if args.download or not flows_csv.exists():
        download_dem(raw)
        fetch_flows("2013-06-15", "2013-07-05", flows_csv)
    flows = pd.read_csv(flows_csv)

    model = build_model(raw)
    order = liquid_order(model)
    print(f"Mesh: {len(model.x)} nodes, {len(model.triangles)} triangles; "
          f"liquid boundaries in TELEMAC order: {order} (1 Bow in, 2 Elbow in, 3 outlet)")
    write_geometry(model, case / "geo_calgary.slf", case / "geo_calgary.cli")
    write_initial_state(model, case / "init_calgary.slf")
    levels, qs, slope = rating_curve(model)
    series = inflow_series(flows, cfg["start"], cfg["end"])
    stage = write_liquid_file(series, order, levels, qs, case / "liquid_boundaries.txt")
    first = {1: series[1].iloc[0], 2: series[2].iloc[0], "stage": stage[0]}
    duration = series["T"].iloc[-1]
    write_cas(case / "t2d_calgary.cas", order, first, duration)
    print(f"Outlet rating: bed slope {slope:.5f}, level {levels[0]:.2f}-{stage.max():.2f} m; "
          f"peak inflow {series[1].max():.0f} + {series[2].max():.0f} m3/s; {duration / 86400:.1f} days")

    sec = run_case(case / "t2d_calgary.cas", args.ncores, case / "t2d_calgary.log")
    summary = {"runtime_s": round(sec, 1), "nodes": len(model.x), "triangles": len(model.triangles),
               "outlet_slope": round(float(slope), 5), **parse_mass_balance(case / "t2d_calgary.log")}
    (case / "calgary_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
