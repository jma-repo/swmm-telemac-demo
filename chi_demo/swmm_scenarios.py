"""Build, batch-run and summarise SWMM scenarios with swmm-api.

Scenario = design storm (return period x climate uplift) x LID option.
The base model is EPA SWMM "Example 1" (US units: ft, acres, CFS). We keep
the model in its native units and convert RESULTS to metric. The design
storm is generated in mm/h and written to the model in in/h.
"""
from pathlib import Path
import datetime as dt

import pandas as pd
from swmm_api import SwmmInput, SwmmReport
from swmm_api.input_file.sections import LIDControl, LIDUsage, TimeseriesData
from swmm_api.run_swmm import swmm5_run_owa

from chi_demo.storms import design_storms

MM_PER_IN = 25.4
CMS_PER_CFS = 0.0283168
FT2_PER_ACRE = 43560.0
M3_PER_ACRE_FT = 1233.48


def permeable_pavement(name):
    """A simple permeable-pavement LID (SWMM US units: inches, in/h).

    Built with swmm-api objects so every parameter is visible and explainable:
      surface  : 0.1 in ponding, Manning n 0.015, 1% slope
      pavement : 6 in thick, 15% voids, permeability 100 in/h, no clogging
      storage  : 18 in gravel, 75% voids, 0.25 in/h seepage (tight Guelph till), no clogging
      drain    : none (coefficient 0) -> water leaves by seepage or surface overflow
    """
    L = LIDControl.LAYER_TYPES
    return LIDControl(name, LIDControl.LID_TYPES.PP, layer_dict={
        "SURFACE": L.Surface(StorHt=0.1, VegFrac=0.0, Rough=0.015, Slope=1.0, Xslope=0),
        "PAVEMENT": L.Pavement(Thick=6, Vratio=0.15, FracImp=0, Perm=100, Vclog=0),
        "STORAGE": L.Storage(Height=18, Vratio=0.75, Seepage=0.25, Vclog=0),
        "DRAIN": L.Drain(Coeff=0, Expon=0.5, Offset=0, Delay=6),
    })


def build_scenario(base_inp, storm_df, timestep_min, swmm_cfg, with_lid):
    """Return a new SwmmInput for one storm, with or without LID."""
    inp = base_inp.copy()

    # 1) Routing options: dynamic wave so pipes can surcharge and nodes flood.
    opt = inp["OPTIONS"]
    opt["FLOW_ROUTING"] = swmm_cfg["routing"]
    opt["ROUTING_STEP"] = swmm_cfg["routing_step_s"]
    opt["REPORT_STEP"] = dt.time(0, swmm_cfg["report_step_min"])
    opt["WET_STEP"] = dt.time(0, 1)            # 1-min runoff step keeps runoff continuity error small
    start = dt.datetime.combine(opt["START_DATE"], opt["START_TIME"])
    end = start + dt.timedelta(hours=swmm_cfg["sim_hours"])
    opt["END_DATE"], opt["END_TIME"] = end.date(), end.time()

    # 2) Replace the rain time series with the design storm (mm/h -> in/h).
    rows = []
    for t_min, i_mm_h in zip(storm_df["t_start_min"], storm_df["intensity_mm_h"]):
        hh, mm = divmod(int(t_min), 60)
        rows.append((f"{hh}:{mm:02d}", round(i_mm_h / MM_PER_IN, 4)))
    t_end = int(storm_df["t_start_min"].iloc[-1] + timestep_min)
    rows.append((f"{t_end // 60}:{t_end % 60:02d}", 0.0))
    inp["TIMESERIES"]["TS1"] = TimeseriesData("TS1", rows)
    gage = inp["RAINGAGES"]["RG1"]
    gage.interval = f"0:{timestep_min:02d}"

    # 3) LID option: start from no LID, then optionally add permeable pavement.
    inp["LID_USAGE"] = inp["LID_USAGE"].create_new_empty()
    if with_lid:
        lid = swmm_cfg["lid"]
        # Replace the test model's LID definitions with one clean control.
        inp["LID_CONTROLS"] = LIDControl.create_section()
        inp["LID_CONTROLS"].add_obj(permeable_pavement(lid["control"]))
        for name in lid["subcatchments"]:
            sub = inp["SUBCATCHMENTS"][name]
            area_ft2 = sub.area * FT2_PER_ACRE * lid["area_fraction"]
            inp["LID_USAGE"].add_obj(LIDUsage(
                subcatchment=name, lid=lid["control"], n_replicate=1,
                area=round(area_ft2, 1), width=10.0, saturation_init=0.0,
                impervious_portion=lid["from_impervious_pct"],
            ))
    return inp


def run_all(cfg):
    """Write every scenario .inp, run it with the OWA SWMM engine, return paths."""
    base = SwmmInput.read_file(cfg["paths"]["swmm_base_inp"])
    run_dir = Path(cfg["paths"]["swmm_runs_dir"]).resolve()  # SWMM runs inside this folder
    run_dir.mkdir(parents=True, exist_ok=True)
    storms = design_storms(cfg["storms"])
    runs = []
    for storm_name, storm_df in storms.items():
        for with_lid in (False, True):
            name = f"{storm_name}_{'LID' if with_lid else 'noLID'}"
            inp = build_scenario(base, storm_df, cfg["storms"]["timestep_min"], cfg["swmm"], with_lid)
            fn_inp = run_dir / f"{name}.inp"
            inp.write_file(fn_inp)
            swmm5_run_owa(fn_inp)  # writes <name>.rpt and <name>.out next to the .inp
            runs.append({"scenario": name, "storm": storm_name, "lid": with_lid,
                         "inp": fn_inp, "rpt": fn_inp.with_suffix(".rpt"),
                         "out": fn_inp.with_suffix(".out")})
    return runs


def summarise_run(run):
    """Pull the key numbers out of one SWMM report file (converted to metric)."""
    rpt = SwmmReport(run["rpt"])
    routing = rpt.flow_routing_continuity      # dict of dicts, volumes in acre-ft
    runoff = rpt.runoff_quantity_continuity
    flooding = rpt.node_flooding_summary       # one row per flooded node (may be empty)
    outfall = rpt.outfall_loading_summary      # one row per outfall
    storm_rp, uplift = run["storm"].split("_")
    return {
        "scenario": run["scenario"],
        "return_period": storm_rp,
        "uplift": uplift.lstrip("+"),
        "lid": "LID" if run["lid"] else "no LID",
        "nodes_flooded": 0 if flooding is None else int(len(flooding)),
        "flood_volume_m3": round(routing["Flooding Loss"]["Volume_acre-feet"] * M3_PER_ACRE_FT, 0),
        "peak_outfall_m3s": round(float(outfall["Max_Flow_CFS"].iloc[0]) * CMS_PER_CFS, 3),
        "routing_continuity_err_pct": routing["Continuity Error (%)"],
        "runoff_continuity_err_pct": runoff["Continuity Error (%)"],
    }


def results_table(runs):
    """One tidy row per scenario."""
    return pd.DataFrame([summarise_run(r) for r in runs])
