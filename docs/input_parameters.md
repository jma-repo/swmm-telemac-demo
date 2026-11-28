# Input parameters: values, reasons and where they live

Every run is scripted. You change a number in `config.yaml` (or a script constant noted below)
and re-run the script, and it rewrites the model input files. The generated TELEMAC steering
files (`.cas`) are committed, so the exact inputs can be opened and read.

## Governing equations and assumptions

- **TELEMAC-2D** solves the 2D shallow-water equations, also called the 2D Saint-Venant
  equations: depth-averaged mass and momentum.
  - `∂h/∂t + ∇·(h u) = S`
  - `∂(h u)/∂t + ∇·(h u⊗u) = −g h ∇η − g n² |u| u / h^(1/3) + ∇·(h ν ∇u)`
  - Steering keyword: `EQUATIONS = 'SAINT-VENANT FE'` (finite element, Case A) or
    `'SAINT-VENANT FV'` (finite volume, Case B).
- **SWMM dynamic wave** solves the 1D Saint-Venant equations along each conduit, plus a volume
  balance at each node.
- **Assumptions (both engines):**
  - hydrostatic pressure
  - velocity uniform over the depth
  - horizontal scale much larger than depth
  - bed friction from Manning/Strickler (K = 1/n)
  - fixed bed (no erosion)
- HEC-RAS 2D's "SWE" option solves the same equations. Its "diffusion wave" option drops the
  inertia terms.

## Case A: 2D dam-break with TELEMAC-2D (Malpasset)

| Parameter | Value | Reason |
|---|---|---|
| Mesh | 13,541 nodes, 26,000 triangles | Official `geo_malpasset-small` mesh |
| Equations | Saint-Venant FE, wave-equation form | Official setting; stable at dt = 0.5 s |
| Advection | NERD scheme (14) for velocity | Recommended in the official case; keeps depth ≥ 0 |
| Wetting/drying | Tidal flats on, negative depths option 2 | The flood front runs over a dry valley |
| Friction | Strickler K = 30 m^(1/3)/s (n ≈ 0.033) | Official calibrated value; tested ±20% |
| Turbulence | Constant viscosity 1 m²/s | Official setting |
| Time step | 0.5 s × 8,000 steps = 4,000 s | Courant number ≈ 0.3–0.5 near the dam |
| Initial state | Reservoir at 100 m, sea at 0 m, valley dry | Instant total failure (official user Fortran) |
| Boundaries | All closed walls | The flood stays inside the domain for 67 min |
| Output | Every 20 s (my only change) | Smooth animation; the official case outputs every 200 s |

- **Files:**
  - `data/telemac/malpasset/t2d_malpasset_demo.cas` is written by `run_telemac.py` (with
    TELEMAC's `TelemacCas` class) from the official `t2d_malpasset-nerd.cas`.
  - The friction sensitivity runs use `run_telemac.py --friction-scale 0.8` and `1.2`.
- **Satellite layer:** Sentinel-2 L2A true colour, 22 Aug 2023. The mesh's local coordinates
  were fitted to UTM 32N by matching mesh bed levels to the Copernicus GLO-30 DEM
  (`chi_demo/georef.py`; RMS 4.9 m, rotation −94.6°, scale 1.0016; stored in
  `data/malpasset_geo/georef.json`). The image is for context only.

## Case B, 1D: SWMM (EPA SWMM Example 1)

| Parameter | Value | Reason |
|---|---|---|
| Model | EPA SWMM Example 1: 8 subcatchments, 13 junctions | Standard EPA test model (shipped with pyswmm) |
| Routing | Dynamic wave, 5 s step | Needed for surcharge and node flooding |
| Runoff | 1-min wet step, 8 h simulation | Runoff continuity error below 0.1% |
| Infiltration | Horton, EPA example values | Kept as published |
| Design storm | Chicago, 3 h, 5-min blocks, r = 0.4 | Common in Ontario municipal design |
| IDF | i = a/(t+b)^c for 2, 10 and 100 yr | Illustrative; real values come from ECCC Engineering Climate Datasets |
| Climate uplift | +0, +15, +30% intensity | Sensitivity range (assumption) |
| LID | Permeable pavement on 8% of subcatchments 1–5, taking 40% of impervious runoff | Documented control (`permeable_pavement()`) |
| Ponding | `ALLOW_PONDING = NO` | Overflow volume is reported, then passed to 2D |

- **Files:** the `storms` and `swmm` sections of `config.yaml`. `chi_demo/swmm_scenarios.py`
  writes `data/swmm/runs/*.inp`. Run with `python run_swmm_scenarios.py`.

## Case B, 1D–2D: SWMM + TELEMAC-2D

| Parameter | Value | Reason |
|---|---|---|
| Mesh | 42 ha, 55,600 triangles, each ≤ 12 m² | About 5 m edges, enough to resolve 8 m streets |
| Terrain | Spline through manhole rim levels; streets lowered 0.25 m | Example 1 has no real terrain, so it is synthetic |
| Equations | Saint-Venant FV, HLLC scheme | Robust for thin flow and wetting/drying |
| Time step | Variable, Courant number 0.9 | Explicit finite volume needs Courant < 1 |
| Friction | Manning n = 0.025 everywhere | Typical urban mix; not calibrated |
| Boundaries | Walls; outlet water level 0.1 m below ground | Free outfall at SWMM outfall 18 |
| 1D→2D sources | 10 manholes, SWMM node-flooding Q(t) at 1-min steps | One-way coupling; 16,305 m³ in = out |
| Rain-on-mesh | Same storm; SCS CN 76–86 | CN = 98·imp + 74·(1−imp); official `pluie` user Fortran |
| Duration | 4 h, output every 60 s | Covers the 3 h storm plus drainage |

- **Files:** the `urban2d` section of `config.yaml`. `run_urban_2d.py` writes
  `data/telemac/urban/t2d_coupled.cas`, `t2d_rain.cas`, `sources_swmm.txt` and
  `hyetograph.txt`. The mesh and DEM are built by `chi_demo/urban_mesh.py`.
