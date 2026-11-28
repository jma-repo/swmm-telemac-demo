# 15-minute talk (current deck, 17 slides; aim for ~12 min)

Slide titles state facts. Each case shows its input parameters (value, reason, file) before the results.
Full parameter tables: `docs/input_parameters.md`.

| # | Slide | Time |
|---|---|---|
| 1 | SWMM 1D and TELEMAC-2D modelling with Python | 0:00–0:15 |
| 2 | Background | 0:15–1:00 |
| 3 | Scope: two modelling cases | 1:00–1:45 |
| 4 | Workflow: inputs are files, runs are scripts | 1:45–2:45 |
| 5 | Governing equations and assumptions | 2:45–3:45 |
| 6 | Case A inputs: 2D dam-break with TELEMAC-2D | 3:45–4:45 |
| 7 | Case A results: Malpasset (+ live HTML viewer) | 4:45–6:00 |
| 8 | Case A validation: 1964 physical model | 6:00–6:45 |
| 9 | Case A sensitivity: Strickler K ±20% | 6:45–7:15 |
| 10 | Case B inputs: 1D SWMM | 7:15–8:15 |
| 11 | Case B 1D results: 18 scenarios | 8:15–9:15 |
| 12 | Case B inputs: two 1D–2D approaches | 9:15–10:15 |
| 13 | Case B results: approach 1 (SWMM hydrology, one-way) vs approach 2 (rain on mesh + pipes, two-way) | 10:15–11:00 |
| 14 | Why the two approaches differ | 11:00–11:45 |
| 15 | Limitations and next steps | 11:45–12:30 |
| 16 | Relevance to the role at CHI | 12:30–13:45 |
| 17 | Questions | 13:45–15:00 |

If short of time, skip slide 9 (sensitivity) and slide 4 (workflow).

Removed from the deck (still in the repo): the 3D animation, the Calgary 2013 model and the separate 1D/2D bridge slide.

---

## Earlier outline (for reference)

# 15-minute talk: "From pipes to floodplain"

Informal format: about 8 slides, two live moments (the HTML viewer and the terminal). Each slide
has a headline (what the panel should remember), what is on screen, and what to say. Times add
up to 15:00.

---

## 1. Me (1:00) — 0:00–1:00
**Headline:** a water resources engineer who spent several years as a data engineer, now coming back to hydraulics with the tooling.
- On screen: name, a 3-line timeline (WRE degree → data engineering: Python, SQL, Spark, Databricks, ADF, Kafka → this project).
- Say: "I build pipelines that run the same analysis 1,000 times without anyone touching it. I want to use that on SWMM and TELEMAC models."

## 2. The client question (1:00) — 1:00–2:00
**Headline:** "Where does the water go when the pipes are full, and how much worse does it get with climate change?"
- On screen: one sentence, plus a photo-like frame from the 2D animation.
- Say: "A municipality asks two things: will my network cope with the 100-year storm plus 30%, and where does the surface flooding go? The first is a 1D question. The second is a 2D question."

## 3. Workflow diagram (2:00) — 2:00–4:00
**Headline:** one config file → batch runs → tidy table → visuals, for both engines.
- On screen: the pipeline diagram from `docs/1d2d_bridge.md` (config.yaml → swmm-api / TelemacCas → OWA SWMM / telemac2d.py with MPI → CSV → matplotlib / PyVista / HTML).
- Say: every number lives in `config.yaml`; 16 pytest tests guard the maths and mass balance; the whole thing re-runs with 3 commands.
- Mention: TELEMAC v9.1.2 compiled from source; the official Malpasset example used as-is (no Fortran changes).

## 4. TELEMAC animation + takeaways (4:00) — 4:00–8:00
**Headline:** a true 2D shallow-water solver, validated against a real dam failure, in 35 seconds on a laptop.
- 4:00 Hook: "Malpasset failed on 2 December 1959 — 67 years ago this week."
- 4:20 Play `media/telemac_flood_2d.mp4` (≈17 s). Point out: the bore in the gorge, the spread on the floodplain, the velocity arrows.
- 5:00 Play `media/telemac_flood_3d.mp4`: terrain + water surface, camera orbit.
- 5:40 **Live:** open `media/telemac_viewer.html`. Drag the slider, hover the gorge (≈ 20 m/s), click a floodplain point to plot its hydrograph. (Fallback if the laptop misbehaves: `media/telemac_dashboard.mp4`.)
- 6:40 Validation slide `media/telemac_validation.png`: peak levels at P6–P14 vs the 1:400 physical model, RMSE 3.4 m; wave timing A→B 1071 s vs 1140 s observed; volume error 1.7 × 10⁻¹⁵.
- 7:05 Sensitivity `media/telemac_sensitivity.png`: Strickler ±20% moves peak levels by < 1 m but arrival at P14 by ±10% (21–26 min). Friction mainly controls timing, so warning time is the uncertain quantity.
- 7:20 Three takeaways:
  1. Validation first: a known benchmark before any client model.
  2. Mass balance is checked automatically on every run.
  3. One results file can feed four kinds of output for different audiences: engineer, client, public, trainee.

## 5. SWMM scenarios (2:00) — 8:00–10:00
**Headline:** LID helps a lot for frequent storms and much less for extreme ones. Climate uplift makes it worse.
- On screen: `media/swmm_network_100yr.gif` (pipes turn full, red rings at flooding manholes) next to `media/swmm_flooding_summary.png`.
- Numbers: permeable pavement cuts flooding −72% at 2-yr but only −15% at 100-yr +30%. Peak outfall flow levels off at ~1.4 m³/s because the pipes are full, and the extra water appears on the surface. **That surface water is exactly what the 2D model is for.**
- Say: 18 runs in ~1 s; continuity < 0.06% on every run; Chicago storms from IDF (illustrative — real Guelph IDF from ECCC Engineering Climate Datasets).

## 5b. 1D → 2D on a TELEMAC mesh (1:30) — 9:00–10:30
**Headline:** where the manhole overflow actually goes.
- On screen: `media/urban2d_compare.mp4` (left: SWMM overflow as point sources; right: rain-on-mesh, no pipes).
- Numbers: 16,305 m³ handed over with volume conserved; 1.2 ha vs 3.45 ha deeper than 10 cm; 55 s runtime on 55,600 triangles.
- Be upfront: the ground is synthetic, built from manhole rim levels, and the coupling is one-way.

## 6. The 1D/2D bridge and how I'd help CHI (3:00) — 10:00–13:00
**Headline:** the manhole is the handshake between SWMM and TELEMAC.
- On screen: the exchange diagram from `docs/1d2d_bridge.md`, plus the quasi-2D vs TELEMAC table.
- Say (1:30): surcharge goes up through manholes with an orifice law; surface water comes back through inlets with a weir law. Quasi-2D is fast and familiar. TELEMAC adds momentum, unstructured meshes, and the GAIA / WAQTEL / KHIONE modules.
- How I'd help (1:30), as three concrete offers:
  1. **Support:** turn repeat client questions into scripts and tested examples. Show `pcswmm/export_max_depths.py`, written in the style of a CHI support article and IronPython-compatible.
  2. **Training and webinars:** these animations and the HTML viewer are teaching material for "PCSWMM 2D Modeling with TELEMAC".
  3. **R&D:** batch scenario and uncertainty runs, plus QA of coupled mass balance as the integration matures.

## 7. Limitations and next steps (1:00) — 13:00–14:00
- The models are not coupled yet. The two parts are separate demonstrations.
- IDF values are illustrative. The EPA example network is in US units, converted on output.
- The PCSWMM script's API calls are marked "verify". I had no licence to test them.
- Next steps: a small coupled urban case in PCSWMM + TELEMAC; real Guelph IDF; a mesh-convergence check (the friction ±20% sensitivity is already done).

## 8. Buffer / questions (1:00) — 14:00–15:00
- If there's spare time, show the terminal: `python run_swmm_scenarios.py` finishes in ~1 s, live.

---

### Practical checklist for the day
- Laptop: all videos open locally, and the HTML viewer is a single file that needs no internet.
- Keep `media/` open in a file browser in case slides fail.
- Have the README results tables to hand for exact numbers.
