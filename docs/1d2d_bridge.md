# The 1D/2D bridge: how Part A (TELEMAC-2D) and Part B (SWMM) connect

In this demo the two models run **separately**: SWMM on an EPA example network, TELEMAC-2D on the
Malpasset valley. This page explains how they would be **coupled** for an urban flood study. That
coupling is where PCSWMM + TELEMAC integration is heading.

## The picture

```mermaid
flowchart LR
    R[Design storm<br/>Chicago, IDF x climate uplift] --> S[Subcatchments<br/>runoff: SWMM hydrology]
    S --> N[1D pipe network<br/>SWMM dynamic wave]
    N -- "surcharge: head at manhole > ground<br/>Q_up = C·A·sqrt(2g·(H_pipe − H_surface))" --> M[2D surface mesh<br/>TELEMAC-2D shallow water]
    M -- "drainage: surface water over inlet/manhole<br/>Q_down = weir or orifice law" --> N
    R -- "rain on mesh<br/>(direct rainfall)" --> M
    N --> O[Outfall / river / coast]
    M --> O
```

```
   rain ─────────────┐                      rain-on-mesh
                     ▼                           │
  ┌──────────── SURFACE (2D, TELEMAC) ───────────▼───────────┐
  │  triangles carry depth h and velocity (u, v) everywhere   │
  │      ▲ Q_up (surcharge)          │ Q_down (inlet capture) │
  └──────┼───────────────────────────┼────────────────────────┘
         │   exchange point = manhole / inlet node            │
  ┌──────┴───────────────────────────▼────────────────────────┐
  │  PIPES (1D, SWMM): node heads H, link flows Q              │
  └────────────────────────────────────────────────► outfall ─┘
```

## What this repo already does: one-way 1D → 2D

`run_urban_2d.py` takes SWMM's node-flooding hydrograph at each of the 10 overflowing manholes
(1-min, the 100-yr +30% storm) and feeds it to TELEMAC-2D as time-varying point sources
(`SOURCES FILE`). The whole 16,305 m³ reaches the 2D surface and flows along the streets to the outlet.
That is the up arrow below. The down arrow (inlets capturing street water back into the pipes) needs a
two-way exchange at every time step, which is what PCSWMM + TELEMAC integration provides.
A rain-on-mesh run with no pipes is the comparison: it floods about three times the area.

## Exchange points

| Item | 1D side (SWMM) | 2D side (TELEMAC) | Exchange law |
|---|---|---|---|
| Manhole / junction | node head `H_pipe`, rim elevation | water level `H_surf` in the triangle(s) around the manhole | orifice when submerged: `Q = C·A·√(2g·ΔH)`, sign follows ΔH |
| Street inlet (SWMM 5.2 `INLETS`) | captured flow into the node | surface depth and velocity along the curb | inlet capture curve, or weir `Q = C·L·h^1.5` |
| Outfall to river | outfall stage boundary | water level at the river cell | stage boundary condition, both ways |
| Culvert / channel reach | 1D conduit | breakline in the mesh at the inlet and outlet | flow taken out of one cell and added to another |

Each coupling step:
1. SWMM advances one step, then reports `H_pipe` and the surcharge flow at each exchange node.
2. The flow is added as a source term in the 2D cells around the node.
3. TELEMAC advances one step. Water can now pond, flow along streets and re-enter inlets.
4. The 2D depth at each inlet sets `Q_down`, which goes back to SWMM as a lateral inflow.

Mass balance must close on both sides. Report a combined continuity error, as in the Part A and
Part B tables.

## Quasi-2D (classic PCSWMM 2D) vs. a true 2D solver (TELEMAC-2D)

| | Quasi-2D in PCSWMM | TELEMAC-2D |
|---|---|---|
| Surface representation | a mesh of 2D cells joined by short **SWMM conduits** (rectangular/hex cells) | **unstructured triangles**, so streets, buildings and breaklines can be followed closely |
| Equations on the surface | SWMM's 1D dynamic-wave equation in each connector | full **2D shallow-water equations**: mass + x/y momentum |
| Momentum in 2D | lost at junctions, so flow cannot "turn" with inertia | conserved: jets, recirculation, a dam-break bore |
| Solver | SWMM's explicit link-node scheme | finite element (characteristics, NERD/ERIA for wetting and drying) or finite volume (HLLC, WAF, kinetic) |
| One model, one tool | yes: same engine, same GUI, familiar to SWMM users | needs coupling, but adds physics modules: **GAIA** (sediment), **WAQTEL** (water quality), **KHIONE** (ice), **TOMAWAC** (waves) |
| Best fit | urban pluvial flooding, fast and practical | dam breaks, rivers and estuaries, coastal surge, high-velocity overland flow, sediment and water-quality studies |

What the integration adds for clients: one study can go from pipe design to street flooding to
river and coastal flooding. It also gives defensible 2D hydraulics for high-hazard cases (dam
breaks, spillways). Malpasset is the textbook validation case for that.

## How my Python workflow automates client scenario runs

```
config.yaml  ──►  build scenarios  ──►  batch run  ──►  tidy table  ──►  charts / animations / viewer
(IDF, uplift,     (swmm-api edits       (OWA SWMM;      (one row per     (matplotlib, PyVista,
 LID, mesh,        .inp; TelemacCas      telemac2d.py    scenario, CSV    self-contained HTML)
 render opts)      edits .cas)           with MPI)       or Parquet)
```

- **Repeatable.** Every number comes from `config.yaml` plus a script. Re-running gives the same answer, and git keeps the history.
- **Scales.** 18 SWMM runs take about 1 s. The same loop could run 1,000 runs for a Monte-Carlo or a climate ensemble, run in parallel (multiprocessing or a cluster), with results kept in Parquet or a database. This is the data-engineering part of my background.
- **Quality-checked.** Continuity errors are pulled into the table automatically and covered by `pytest`, so a bad run can't slip into a client report.
- **Inside PCSWMM.** The same logic can be packaged as an IronPython script (`pcswmm/`) for users who never leave the GUI.
