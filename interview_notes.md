# Interview notes: 12 likely questions with short answers

### 1. What are the shallow water equations, and when do they apply?
Depth-averaged mass and momentum conservation (the Saint-Venant equations in 2D). The unknowns
are depth `h` and depth-averaged velocity `(u, v)`:
- mass: `∂h/∂t + ∂(hu)/∂x + ∂(hv)/∂y = sources` (rain, manhole inflow)
- momentum: `∂(hu)/∂t + advection = −g h ∂η/∂x − bed friction + turbulent diffusion (+ wind, Coriolis)`

Assumptions: horizontal scale much larger than depth, hydrostatic pressure, small vertical
velocities, and velocity roughly uniform over depth. They work for floodplains, rivers, estuaries
and dam breaks. They do not work for strongly 3D flow, such as stratified flow, flow right at a
structure, or a strongly curved free surface.

### 2. Finite element vs. finite volume vs. quasi-2D?
- **Finite element** (TELEMAC's classic kernel). The solution is approximated by basis functions on
  triangles, and the equations hold in a weighted-average sense. It is semi-implicit, using a
  wave-equation formulation, so it is efficient with large time steps. In my run, wetting and
  drying used NERD advection, which is edge-based and keeps depths positive.
- **Finite volume** (also in TELEMAC: HLLC, WAF, kinetic). Fluxes are balanced across cell
  faces, so it is conservative by construction. It captures shocks and hydraulic jumps very well.
  It is explicit, so the Courant number must stay below 1.
- **Quasi-2D** (classic PCSWMM 2D). Surface cells are linked by 1D SWMM conduits. It is fast and
  familiar, but momentum is not carried across the 2D field, so it is weaker for high-velocity or
  strongly 2D flow.

### 3. How do you choose mesh resolution and time step?
- Resolve what controls the flow: channel width (at least 3–5 elements across), embankments and
  roads as breaklines, and buildings if they are modelled. Refine where gradients are large, such
  as the gorge in Malpasset, and coarsen on the floodplain.
- Run a mesh-convergence check: halve the element size and confirm the peaks change by less than
  your tolerance.
- The time step follows from the Courant number. Explicit FV can use the
  `DESIRED COURANT NUMBER` option for an adaptive step. The Malpasset case uses a fixed dt = 0.5 s.

### 4. What is the Courant number, and what is it for Malpasset?
`C = (|u| + √(gh)) · Δt / Δx`. It is how many cells a wave crosses in one time step. Near the dam,
`h ≈ 50 m`, so `√(gh) ≈ 22 m/s`, and `|u|` is up to 20–30 m/s. With Δx ≈ 50–100 m and Δt = 0.5 s,
C ≈ 0.25–0.5. Explicit schemes need C < 1 for stability. TELEMAC's semi-implicit FE scheme can go
higher, but accuracy still falls off for very large C.

### 5. Why Malpasset? What is the validation data?
It is a real dam-break with a unique data set, and a standard benchmark, for example in the
CADAM project. The dam was an arch dam on the Reyran, upstream of Fréjus in France. It failed on
2 December 1959. About 50 million m³ was released and more than 400 people died. The wave reached
Fréjus in about 20 minutes. The data are:
- a police survey of maximum water levels
- the shut-down times of three electric transformers, which give the wave arrival times
- a 1:400 physical model built by EDF in 1964, gauges P6–P14

My run gives an RMSE of 3.4 m on the peak levels. Travel time is −6 % (A→B) and −9 % (A→C). Mass
is conserved to machine precision. The TELEMAC validation doc itself notes that gauge differences
partly come from the physical model and topography, not only the solver. My largest gap is at P9.

### 6. Manning vs. Strickler?
They are the same law, written two ways: `K = 1/n`. Strickler K = 30 m^(1/3)/s, the Malpasset
value, is Manning n ≈ 0.033. In TELEMAC, `LAW OF BOTTOM FRICTION = 3` is Strickler and 4 is
Manning. Friction is the main calibration knob on a floodplain. In my ±20 % sensitivity run, peak
levels moved by less than 1 m, but arrival time at P14 moved by about ±10 % (21–26 min).
Friction mostly controls timing, not peak height, in this confined dam-break.

### 7. What does a Chicago storm assume?
- Every duration inside the storm is as intense as the IDF curve says. The worst 5, 15 and 60 min
  windows are all nested around one peak.
- The peak position `r` (here 0.4) is a choice.

This makes it conservative, and it is built for sizing pipes. It is not a realistic single event,
and the result is sensitive to time step and duration. Areal reduction is ignored. The total
volume equals the IDF depth for the full duration. My test checks this to 1e-9.

Climate uplift here is a simple scaling of intensity. Real practice uses updated IDF curves, such
as the ECCC/MTO IDF tool or local studies. For Guelph, the source is the ECCC Engineering Climate
Datasets.

### 8. What are the limits of LID modelling in SWMM?
- LIDs are lumped. Each subcatchment gets "n units of area A", not real placement.
- Results depend on parameters that are rarely measured: seepage into native soil, clogging,
  initial saturation.
- They do well for frequent storms. In my results, flooding drops 72 % at 2-yr but only 15 % at
  100-yr +30 %, because storage fills up and then overflows.
- Long-term performance (clogging, maintenance) needs continuous simulation, not one design storm.

When I first used the test model's LID definition, the LID continuity error was 24 %. I traced it
to the layer definition and replaced it.

### 9. What is a continuity error, and what is acceptable?
It is (inflow − outflow − change in storage) / inflow, reported separately for runoff and for
routing. It shows numerical mass loss or gain. Many guides accept up to about 10 %, but I aim for
under 1–2 %. My 18 runs are all under 0.06 %.

High errors usually come from a large routing step with dynamic wave, very short or steep
conduits, or LID and storage parameter problems. The fixes are a smaller time step, conduit
lengthening, or correcting the inputs. TELEMAC reports the same thing as a relative volume
error, 1.7 × 10⁻¹⁵ in my run.

### 10. swmm-api vs. pyswmm?
- **swmm-api** (Markus Pichler, TU Graz) works on files. It reads, edits and writes the .inp,
  then parses the .rpt and .out files into pandas. It is ideal for building and batch-running
  scenarios, which is what I used.
- **pyswmm** (OWA) works at run time. It steps the SWMM engine, reads and sets values while the
  simulation runs, and suits real-time control or custom coupling logic, for example a 1D/2D
  exchange loop.

Both use the same OWA SWMM 5.2 engine (`swmm-toolkit`). I'd combine them: swmm-api to build
models, pyswmm for coupling and control.

### 11. What are the limits of IronPython 2.7 for PCSWMM scripting?
- Python 2.7 syntax: no f-strings, no type hints, `print` needs `from __future__`, and the
  str/unicode differences apply.
- No CPython C extensions, so no numpy, pandas or matplotlib. You use the standard library and
  .NET classes instead.
- The benefit is direct access to PCSWMM's .NET object model.

So I keep heavy analysis in external CPython and use IronPython for in-GUI tasks: exports,
batch edits, QA checks. My `pcswmm/` script follows that pattern, and its PCSWMM API calls are
flagged to verify against CHI's docs.

### 12. How would you help CHI's TELEMAC integration in your first months?
- **Support:** learn the integration by reproducing official examples, Malpasset first, then
  urban cases. Turn recurring support questions into tested scripts and short articles.
- **Training:** produce animations and offline viewers for webinars and courses ("PCSWMM 2D
  Modeling with TELEMAC").
- **R&D/QA:** automated regression runs of benchmark cases on each release (mass balance,
  validation metrics), and batch scenario tools for clients.

This is my data-engineering background applied to hydraulics.

---

### Bonus: numbers to know
- Malpasset run: 13,541 nodes, 26,000 triangles, dt 0.5 s, 8,000 steps, 35 s on 4 cores.
- Initial volume 96.75 Mm³. That is the reservoir plus the part of the sea inside the domain, so it is larger than the ~50 Mm³ released.
- SWMM: EPA Example 1, 8 subcatchments (~29 ha), 13 junctions, 1 outfall, dynamic wave, 5 s step.
- 100-yr +0 % storm: 120 mm in 3 h, 5-min peak 248 mm/h (illustrative IDF a=2720, b=15, c=0.8).

---

### 13. "Did AI build this? Then what was your role?"
Answer openly. Never hide it, and never apologise for it. Aim for about 45 seconds.

> "Yes, I used an AI coding assistant to write most of the code, the same way I use it every day as a data engineer. My job was the engineering: deciding what to build, judging whether the results were physically right, and catching the problems.
>
> Three concrete examples from this project:
> 1. **Choosing the problem and the validation.** I picked Malpasset because it has real measured data, and I checked the model against the 1964 physical model gauges and the transformer timings. A model that runs without errors can still be wrong.
> 2. **Catching a bad result.** The permeable-pavement LID in the test model gave a 24% continuity error. The code ran fine and the numbers looked plausible, but a 24% mass error is not acceptable. I traced it to the LID layer definition and replaced it.
> 3. **Interpreting the results.** For example, that friction changes the arrival time rather than the peak, and that LID helps frequent storms more than extreme ones. Those are the findings a client pays for.
>
> AI makes writing code cheap. Knowing what is physically right and what a client needs is still the engineer's job. That's also why I made sure I can explain every line, and I'm happy to walk through any file now."

Things to remember:
- **Show you understand it.** Offer to open any file (e.g. `chi_demo/storms.py`) and explain it. Spend the 5 evenings reading every module so you really can.
- **Say how you check AI output.** Run everything, add tests (16 pytest tests), compare against benchmarks, check mass balance, and question any number that looks "too clean".
- **Tie it to CHI.** "Their clients will use AI too. Someone who can check AI-generated models and scripts, and explain them in support tickets and training, is useful to CHI."
- **Avoid two traps.** Don't say "I did it all myself". Don't say "the AI did everything". Both damage trust.

---

### 14. "Your 2D model of the SWMM catchment: is the terrain real? Why rain-on-mesh as well?"
- **No.** EPA Example 1 is schematic, so I built a synthetic ground: a thin-plate spline through
  the manhole rim levels (invert + max depth), with streets lowered 0.25 m along the pipe routes.
  It is consistent with the SWMM model, but it is not a real place. With a LiDAR DEM the same
  script would interpolate the DEM instead.
- **One-way 1D → 2D.** SWMM's node-flooding hydrographs become TELEMAC point sources. The
  volume check is exact: 16,305 m³ out of SWMM and 16,302 m³ into TELEMAC. The limitation is
  that water on the street cannot drain back into inlets. That return path is what proper
  two-way coupling (PCSWMM + TELEMAC) adds.
- **Rain-on-mesh** is a common screening method: rain falls directly on the 2D mesh, with
  losses from an SCS curve number set by each subcatchment's imperviousness. With no pipes it is
  a worst case: 3.45 ha floods deeper than 10 cm, against 1.2 ha when the pipes carry most of
  the water. The comparison shows how much the minor system is worth.
- **Numerics:** finite volume (HLLC) with a variable time step at Courant 0.9. It is robust for
  thin sheet flow and wetting and drying. Manning n = 0.025. Outlet: water level prescribed just
  below the ground, so it behaves as a free fall.

---

### 15. "Quasi-2D (PCSWMM 2D) or full 2D (TELEMAC): which is more accurate?"
It depends on the question.
- For slow urban flooding dominated by ponding, both give similar depths. Accuracy is then limited by the DEM, how buildings are represented, inlet capacity and rainfall, not by the equations.
- For flow dominated by momentum, a full shallow-water solver is clearly more accurate. Examples: dam breaks, steep overland flow, flow around structures, rivers and coasts. Quasi-2D loses momentum at every junction.
- Evidence from this repo:
  - Malpasset reaches about 20 m/s, and peak levels match the physical model with an RMSE of 3.4 m.
  - Changing friction by ±20% shifts arrival time by about ±10%, but moves peak levels by less than 1 m.
  - On the SWMM catchment, 1.2 ha floods deeper than 10 cm with the pipes modelled, against 3.45 ha without them. How the pipe network is represented matters more than which surface solver is used.
- The best answer is both: SWMM for the pipes, TELEMAC for the surface, coupled two-way.

### 16. "Is HEC-RAS 2D quasi-2D or true 2D?"
- HEC-RAS 2D (version 5.0 onwards) is **true 2D**. It is a finite-volume solver on a 2D mesh and uses subgrid terrain, so each cell carries detailed elevation-area-volume tables.
- It offers two equation sets:
  - **Diffusion Wave**, the default. It drops the inertia terms, so it is simplified physics, but still true 2D.
  - **Full Shallow Water / Saint-Venant** (SWE-ELM, and SWE-EM from version 6). For a dam break, use the full equations, because the moving front is driven by inertia.
- Before version 5, HEC-RAS was 1D only. The usual dam-break workflow then was 1D reaches plus storage areas.

### 17. "Why is your 1D→2D coupling only one-way?"
- **What it does now:** SWMM runs first, and its manhole overflow hydrographs are fed to TELEMAC as point sources. Volume is conserved (16,305 → 16,302 m³).
- **Why one-way:** two-way coupling needs both engines advancing in lockstep and exchanging flows every few seconds:
  - pyswmm can step SWMM, and TelApy (TELEMAC's Python API) can step TELEMAC.
  - Q = C·A·√(2gΔH) must be evaluated at each manhole using the pipe head and the surface level.
  - The exchange must be damped so it doesn't oscillate.
  - Mass balance has to close across both models.
  - That was too much for five evenings, so I documented it as the next step.
- **What one-way misses:**
  - Street water cannot drain back into inlets downstream where the pipes have spare capacity, so it overestimates surface flooding there.
  - Surface depth does not push back on the manhole head.
  - The SWMM run assumes overflow is lost (ALLOW_PONDING = NO).
- **This is exactly what PCSWMM + TELEMAC integration solves.**

---

### 18. "HEC-RAS and EPA SWMM are free. Why PCSWMM? Is PCSWMM's 1D–2D one-way?"
- **PCSWMM 2D is two-way by design.**
  - The 2D surface cells are SWMM junctions, linked by short conduits.
  - Manhole-to-cell connections (orifices, weirs) are ordinary links in the same network.
  - Pipes and surface are solved in one dynamic-wave solver, in the same time step.
  - My demo is one-way only because SWMM and TELEMAC are separate engines. (Verify the details of CHI's SWMM–TELEMAC coupling with them.)
- **HEC-RAS vs PCSWMM (different home turf):**
  - HEC-RAS: rivers, floodplains, dam breaks; true 2D; widely accepted by FEMA and USACE.
  - PCSWMM: urban storm and sewer networks, subcatchment hydrology, LID, real-time control, water quality, and pipes and surface coupled two-way.
- **EPA SWMM 5 / openswmm v6 vs PCSWMM:**
  - It is the same SWMM 5 engine, so 1D results should match.
  - PCSWMM adds the workflow: GIS, 2D mesh generation, calibration and sensitivity tools, scenario management, design-storm and LID tools, scripting, support and training.
  - openswmm v6 is still alpha.
- **One-liner:** "The engine is free; the workflow isn't. What I scripted by hand in Python, PCSWMM has already turned into a product."
- Don't put down the free tools: CHI is a major contributor to the SWMM community.

---

### 19. "Calgary 2013: what caused it, and what does your model show?"
- **Cause:** it was **not** an ice jam. Heavy rain (more than 200 mm in 2–3 days in the foothills) fell on snowpack and saturated ground in June 2013, so the Bow and Elbow rose together. Canada's well-known ice-jam flood is Fort McMurray in April 2020; ice is what TELEMAC's KHIONE module is for.
- **Model:**
  - Terrain: Copernicus GLO-30 DEM (30 m).
  - Channels: burnt in along least-cost-path centre lines.
  - Inflows: WSC daily means for the Bow below Bearspaw and the Elbow below Glenmore.
  - Outlet: water level from a Manning rating curve.
  - Size and speed: 76,600 triangles, finite volume, 6 days in 53 min on 4 cores.
- **Check:** at Bow at Calgary (05BH004), the modelled peak is 1,832 m³/s against 1,840 m³/s observed.
- **Weak point:** the stage rise is over-predicted, about 4.2 m against 2.5 m observed. The 30 m DSM includes buildings and trees and has no bathymetry, so the channel conveyance is too small.
- **Point for CHI:** the same scripted workflow works on a real Canadian river with free data in an afternoon. A real study would swap in LiDAR, surveyed bathymetry, hourly inflows and calibrated roughness.

---

### 20. "You ran rain-on-mesh with pipes and SWMM hydrology with pipes. Why don't they agree?"
Same pipes, storm and 28.7 ha catchment, two-way coupled through TelApy and pyswmm.

| | Approach 1: SWMM hydrology | Approach 2: rain on the mesh |
|---|---|---|
| Water into the pipes | 32,700 m³ | 8,100 m³ |
| Peak outfall flow | 1.46 m³/s | 1.02 m³/s |
| Area flooded deeper than 10 cm | 1.1 ha | 1.8 ha |

Where they agree: runoff volume per hectare is within about 7% (Horton vs curve number).

Why they differ:
1. **Inlet capture.** SWMM sends 100% of subcatchment runoff straight into its outlet manhole, with unlimited inlet capacity. On the mesh, water must reach one of only 13 manholes (one per junction) through inlets of limited size (3 m weir), so most of it flows past them to the low corner. A real network has many catch basins, so inlet representation controls rain-on-mesh results.
2. **Timing.** The curve-number initial abstraction holds back the first 8–13 mm, even on roads. SWMM's impervious areas run off almost at once, so Approach 1's outfall rises from 10 min and Approach 2's from about 70 min.
3. **Where water enters.** Inflow concentrates at a few low manholes, so upstream pipes surcharge locally while the trunk main is not full (1.02 against 1.46 m³/s).

Takeaway: neither approach is "right". Rain-on-mesh needs realistic catch basins and loss parameters; lumped hydrology needs realistic subcatchment widths and assumes perfect capture. I would calibrate both against observed flows.

Coupling details: exchange every 10 s using a weir or orifice law at each manhole; depth edits on the mesh, inflow in SWMM. The volumes agree with SWMM's own report (External Inflow = 8,056 m³, Flooding Loss = 2,107 m³; continuity −0.08%).
