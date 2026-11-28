# From pipes to floodplain

**A reproducible Python workflow. It runs a SWMM 1D drainage model and an openTELEMAC-2D surface
flood model, then turns the results into decision-ready animations.**

| | |
|---|---|
| ![2D flood](media/telemac_flood_2d.gif) | ![SWMM network](media/swmm_network_100yr.gif) |
| Malpasset dam-break, TELEMAC-2D v9.1.2 | EPA SWMM Example 1, 100-yr +30% Chicago storm |

## Quick start (3 commands)

```bash
python -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt
source telemac_env.sh && python run_telemac.py && python run_swmm_scenarios.py && python run_urban_2d.py
python make_telemac_media.py --only validation 2d dashboard 3d html && python make_swmm_media.py && python make_urban_media.py && pytest -q
```

On **Windows**, install openTELEMAC with the official automatic installer, which bundles gfortran,
MPI and Python. Then run the same Python commands from the TELEMAC command prompt instead of
`source telemac_env.sh`. The SWMM part needs no TELEMAC at all.

## What's inside

```
config.yaml                 every tunable number: IDF, uplift, LID, render settings
run_telemac.py              copies the official Malpasset case, edits the .cas with TelemacCas, runs MPI, logs runtime + mass balance
run_swmm_scenarios.py       3 storms x 3 uplifts x {no LID, LID} = 18 SWMM runs -> media/swmm_results.csv
make_telemac_media.py       validation chart, 2D MP4/GIF, dashboard MP4, 3D MP4, HTML viewer, friction sensitivity
make_swmm_media.py          flooding summary chart, animated network GIF/MP4
run_calgary.py              Calgary June 2013: Copernicus DEM + WSC flows -> mesh, boundaries, TELEMAC run
make_calgary_media.py       Calgary depth map, animation, validation at WSC 05BH004
run_coupled_2way.py         rain on the TELEMAC mesh + SWMM pipes, two-way coupled (TelApy + pyswmm)
make_urban2way_media.py     compare Approach 1 (SWMM hydrology) and Approach 2 (rain on mesh)
run_urban_2d.py             TELEMAC-2D on the SWMM catchment: 1D->2D (manhole overflow as sources) and rain-on-mesh
make_urban_media.py         max-depth comparison map, side-by-side animation, flood statistics
chi_demo/
  storms.py                 IDF curve + Chicago hyetograph (built from cumulative depth, so volume is exact)
  swmm_scenarios.py         swmm-api: edit .inp, add permeable pavement, run OWA SWMM, parse .rpt
  swmm_plots.py             summary chart + network animation
  telemac_io.py             read .slf with xarray-selafin -> numpy dataclass
  telemac_plots.py          matplotlib tripcolor flood map, dashboard, validation vs physical model
  georef.py                 fit the Malpasset mesh to UTM 32N (Copernicus DEM) + Sentinel-2 backdrop
  telemac_3d.py             PyVista terrain + water surface + camera orbit
  viewer_html.py            single-file offline HTML viewer (canvas, slider, hover, click-to-plot)
  calgary.py                DEM mosaic/reprojection, river centre lines, channel burning, mesh, rating curve
  urban_mesh.py             mesh + synthetic DEM + curve numbers for EPA Example 1 (Triangle, TelemacFile)
  coupling.py               inlet law, exchange nodes, ledger for the two-way coupling
  urban_plots.py            2D flood maps and animation for the SWMM catchment
  anim.py                   save a matplotlib animation as MP4/GIF
pcswmm/export_max_depths.py IronPython-2.7-compatible PCSWMM script (stdlib only)
docs/1d2d_bridge.md         how Part A and Part B couple in a 1D/2D model
docs/input_parameters.md    every input: value, reason, file where it is set
tests/                      pytest: IDF maths, storm volume, scenario building, .slf reading, mass conservation
slides_outline.md           15-minute talk
interview_notes.md          12 likely questions with short answers
```

## Results (all produced by the scripts above)

**TELEMAC-2D, Malpasset** (official example, `geo_malpasset-small`: 13,541 nodes, 26,000 triangles, NERD scheme, dt = 0.5 s, 4,000 s):

| | |
|---|---|
| Runtime | 35 s on 4 MPI cores |
| Cumulated relative volume error | 1.7 × 10⁻¹⁵ (machine precision) |
| Peak water level vs 1:400 physical model (P6–P14) | RMSE 3.4 m (largest gap at P9, +8.4 m) |
| Wave travel time A→B / A→C (transformers) | 1,071 s / 1,202 s computed vs 1,140 s / 1,320 s observed |

**Friction sensitivity (stretch goal):** `run_telemac.py --friction-scale 0.8 / 1.2` (Strickler K = 24 / 36).
Peak levels change by less than 1 m at every gauge. Wave arrival at P14 shifts from 21 to 26 min
(about ±10%). Friction mainly controls **timing**, not peak height, which matters for warning
times (`media/telemac_sensitivity.png`).

**Calgary, June 2013 (Bow + Elbow rivers)** (`run_calgary.py`): a real Canadian urban river flood on public, low-resolution data, to show the workflow works on a real place.
- Terrain: Copernicus DEM GLO-30 (30 m DSM). River channels are burnt in along least-cost-path centre lines, because the DEM shows the water surface, not the bed.
- Inflows: Water Survey of Canada daily means for 05BH008 (Bow below Bearspaw Dam, peak 1,710 m³/s) and 05BJ001 (Elbow below Glenmore Dam, 624 m³/s; the gauge record is partial on 21 June).
- Outlet: water level from a Manning rating curve.
- Model: 76,600 triangles, finite volumes, 6 simulated days in 53 min on 4 cores, volume error 1.6 × 10⁻¹³.
- Check at Bow at Calgary (05BH004): modelled peak 1,832 m³/s vs 1,840 m³/s observed instantaneous peak.
- Stage rise is over-predicted (4.2 m vs about 2.5 m observed), which is expected with a 30 m DSM (buildings and trees, no bathymetry) and a crude burnt channel. A real study needs LiDAR plus surveyed bathymetry.
- Note: the 2013 flood was a rain-on-snowmelt event, not an ice jam.

![Calgary 2013](media/calgary_maxdepth.png)

**SWMM, EPA Example 1** (dynamic wave, illustrative IDF, see `config.yaml`):

| Storm | Flooding, no LID (m³) | Flooding, with LID (m³) | Reduction |
|---|---|---|---|
| 2-yr | 1,134 | 312 | −72% |
| 10-yr | 3,386 | 1,365 | −60% |
| 100-yr | 9,777 | 7,196 | −26% |
| 100-yr +30% | 16,308 | 13,846 | −15% |

**1D–2D on the SWMM catchment, two approaches.** Same pipes, storm (100-yr +30%) and 28.7 ha catchment; TELEMAC-2D finite element, 43,000 triangles.

| | Approach 1: SWMM hydrology + pipes → 2D (one-way) | Approach 2: rain on 2D mesh + SWMM pipes (two-way) |
|---|---|---|
| Water into pipes | 32,697 m³ | 8,056 m³ (through 13 manhole inlets) |
| Pipe overflow to surface | 16,305 m³ | 2,107 m³ |
| Peak outfall flow | 1.46 m³/s at 75 min | 1.02 m³/s at 81 min |
| Area deeper than 10 cm | 1.11 ha | 1.84 ha |
| Max depth | 0.41 m | 0.54 m |
| Runtime | 75 s (3 cores) | 209 s (1 core + SWMM, exchange every 10 s) |

![two approaches](media/urban2way_maxdepth.png)

Approach 2 is coupled through TelApy (TELEMAC's Python API) and pyswmm. The exchanged volumes
match SWMM's own report exactly (External Inflow, Flooding Loss). Why the results differ (inlet
capture, curve-number timing, where water enters the pipes) is explained in `interview_notes.md`,
Q20. Inputs and assumptions are in `docs/input_parameters.md`. The ground is **synthetic** (EPA
Example 1 is not a real place).

All 18 runs have routing and runoff continuity errors below 0.06%. Peak outfall flow levels off at
about 1.3–1.5 m³/s because the trunk pipes are full. Extra rain floods at the manholes instead of
reaching the outfall.

## Honest notes

- **Data licences.** Copernicus DEM © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA. Hydrometric data from Environment and Climate Change Canada (Water Survey of Canada), Open Government Licence – Canada.
- **IDF parameters are illustrative.** They were picked to look like southern Ontario values. For
  real Guelph work use the ECCC Engineering Climate Datasets (IDF files for the Guelph stations) or
  the City of Guelph design criteria.
- **The EPA example is in US units (ft, acres, CFS).** The model is kept as EPA ships it. Storms
  are generated in mm/h and written in in/h, and every result is converted to metric.
- **The LID in the pyswmm test file was replaced.** Its permeable-pavement definition gave a 24%
  LID continuity error, and swmm-api could not parse one of its fields. I replaced it with a
  clearly documented control (`swmm_scenarios.permeable_pavement`).
- **TELEMAC was built from source (v9.1.2) on Linux** with gfortran 13, OpenMPI 4.1 and METIS.
  TELEMAC source code was not changed. The example's own user Fortran (`user_fortran/`) is used
  as shipped.
- **The Malpasset maxima are taken from 20 s snapshots.** That slightly underestimates the true
  peaks. TELEMAC's own listing (`rfo_*.txt`) records the in-run maxima.
