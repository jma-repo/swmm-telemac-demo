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
run_urban_2d.py             TELEMAC-2D on the SWMM catchment: 1D->2D (manhole overflow as sources) and rain-on-mesh
make_urban_media.py         max-depth comparison map, side-by-side animation, flood statistics
chi_demo/
  storms.py                 IDF curve + Chicago hyetograph (built from cumulative depth, so volume is exact)
  swmm_scenarios.py         swmm-api: edit .inp, add permeable pavement, run OWA SWMM, parse .rpt
  swmm_plots.py             summary chart + network animation
  telemac_io.py             read .slf with xarray-selafin -> numpy dataclass
  telemac_plots.py          matplotlib tripcolor flood map, dashboard, validation vs physical model
  telemac_3d.py             PyVista terrain + water surface + camera orbit
  viewer_html.py            single-file offline HTML viewer (canvas, slider, hover, click-to-plot)
  urban_mesh.py             mesh + synthetic DEM + curve numbers for EPA Example 1 (Triangle, TelemacFile)
  urban_plots.py            2D flood maps and animation for the SWMM catchment
  anim.py                   save a matplotlib animation as MP4/GIF
pcswmm/export_max_depths.py IronPython-2.7-compatible PCSWMM script (stdlib only)
docs/1d2d_bridge.md         how Part A and Part B couple in a 1D/2D model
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

**SWMM, EPA Example 1** (dynamic wave, illustrative IDF, see `config.yaml`):

| Storm | Flooding, no LID (m³) | Flooding, with LID (m³) | Reduction |
|---|---|---|---|
| 2-yr | 1,134 | 312 | −72% |
| 10-yr | 3,386 | 1,365 | −60% |
| 100-yr | 9,777 | 7,196 | −26% |
| 100-yr +30% | 16,308 | 13,846 | −15% |

**From 1D to 2D: TELEMAC-2D on the SWMM catchment** (`run_urban_2d.py`). The same 100-yr +30% storm, on 55,600 triangles (42 ha), finite volumes (HLLC):

| | 1D→2D: SWMM manhole overflow as point sources | Rain-on-mesh, no pipes (SCS CN losses) |
|---|---|---|
| Water put on the surface | 16,305 m³ (= SWMM node flooding) | 44,668 m³ net rain |
| Area deeper than 10 cm | 1.2 ha | 3.45 ha |
| Max depth | 0.43 m | 0.64 m |
| Runtime (4 cores, 4 h simulated) | 55 s | 81 s |
| Relative volume error | 1.8 × 10⁻⁵ | 2 × 10⁻¹⁴ |

![2D comparison](media/urban2d_maxdepth.png)

EPA Example 1 has no real terrain, so the ground is **synthetic**: a smooth surface through the manhole rim
levels, with streets lowered 0.25 m along the pipe alignments. The coupling is **one-way**: street water
cannot re-enter the pipes. The rain-on-mesh run uses the official `pluie` example's user Fortran (block
hyetograph + spatial curve number) unchanged. The coupled run needs no Fortran.

All 18 runs have routing and runoff continuity errors below 0.06%. Peak outfall flow levels off at
about 1.3–1.5 m³/s because the trunk pipes are full. Extra rain floods at the manholes instead of
reaching the outfall.

## Honest notes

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
