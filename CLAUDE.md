# PBL: L-Network and Stub-Based Impedance Matching for an Antenna

College PBL for EC372IA (Antennas and 5G Cellular Communication), RVCE.
Topic: "Design and Evaluation of L-Network and Stub-Based Impedance Matching for an Antenna".

## Environment
- WSL Ubuntu 24.04, Python 3.12, project root `~/pbl-antenna`, virtualenv `.venv`.
- Open-source tools only: openEMS, scikit-rf, numpy, matplotlib.
- The disk is shared with Windows, so avoid installing large things you don't need.
- Do NOT install the large openEMS libraries until the user explicitly says so.

## Design
- Edge-fed rectangular microstrip patch at 2.4 GHz with **no inset**, so it is mismatched on purpose
  (expected edge Rin ≈ 200–300 Ω).
- Substrate: RT/Duroid, εr = 2.2, h = 1.57 mm.
- Expected Stage 1 values: W ≈ 49.38 mm, εreff ≈ 2.11, ΔL ≈ 0.828 mm, L ≈ 41.34 mm,
  50 Ω feed width ≈ 4.83 mm, guided wavelength ≈ 91.3 mm.

## Stage 1 results (approved 2026-11-15) — `results/stage1_design.json`
- W = 49.376 mm, L = 41.337 mm (εreff patch = 2.1105, ΔL = 0.8277 mm).
- 50 Ω feed width = 4.837 mm (W/h = 3.081, εreff feed = 1.871).
- Edge Rin = 244.8 Ω (G1 + G12 model; G1-only gives 318 Ω). Unmatched S11 = −3.60 dB, VSWR 4.90.
- **Use the feed-line λg = 91.3 mm for all stub / line lengths.** The 86.0 mm value is λg *under the patch*,
  so don't use it for stubs.

## Stage 2 status (run 2026-11-15, ACCEPTED) — `stage2_openems.py`
- openEMS/CSXCAD built headless from source into `~/opt/openEMS` (sources in `~/opt/src`); no VTK/CGAL/Qt.
  Python bindings installed into `.venv`. Apt deps: libhdf5-dev, libtinyxml-dev, 6 boost libs.
- Untuned (Stage 1 L = 41.337 mm): resonance 2.330 GHz (Re Zin peak 234 Ω), Zin(2.4 GHz) = 23.3 − j61.0 Ω.
  A finer mesh confirms this (2.338 GHz). Kept as `results/stage2_untuned_*` for the formula-vs-simulation comparison.
- User chose option A: retune L. **Tuned L = 40.131 mm** (Stage 1 L × 2.330/2.4, one correction only).
  Resonance 2.3954 GHz (−4.6 MHz, inside the 20 MHz limit, so no second correction).
  **Zin(2.4 GHz) = 213.0 − j38.8 Ω**, S11 = −4.01 dB; Re Zin peak 225.4 Ω at 2.394 GHz.
  `results/stage2_tuned_patch_edge.s1p` is the load for Stages 3–4 (50 Ω ref, plane at the patch edge).
  Run: `python stage2_openems.py --L 40.131 --prefix stage2_tune1` (outputs then renamed to `stage2_tuned_*`).

## Stage 3 status (run 2026-11-15, ACCEPTED) — `stage3_matching.py`
- Stage 2 tuned result accepted by the user. Matching designed at 2.4 GHz for ZL = 213.02 − j38.83 Ω
  (plus an idealised 250 + j0 Ω comparison). Outputs: `results/stage3_matching.json`, `results/stage3_smith.png`.
- L-network: sol 1 = shunt C 0.501 pF + series L 6.116 nH; sol 2 = shunt L 7.202 nH + series C 0.719 pF.
- Stub (λg 91.316 mm): sol 1 d = 15.736 mm, open 30.851 / short 8.022 mm;
  sol 2 d = 28.654 mm, open 14.807 / short 37.636 mm.

## Stage 4 status (run 2026-11-15, ACCEPTED) — `stage4_analysis.py`
- Stage 3 accepted by the user. The antenna = `stage2_tuned_patch_edge.s1p`; lines/stubs = skrf MLine
  (W 4.84 mm, εr 2.2, h 1.57 mm, tanδ 0.0009, Kirschning–Jansen dispersion, lossless zero-thickness conductors,
  no T-junction or open-end models). MLine λg(2.4 GHz) = 90.81 mm vs 91.316 mm design → stubs slightly detuned.
- At 2.4 GHz: ideal L-nets exact match, −10 dB BW 32.4 MHz (1.35 %); stubs −26.8 to −35.7 dB, BW 28.4–31.7 MHz.
- Finite Q (QL 30, QC 100): S11 ≈ −29 dB but only 92–93 % delivered (0.33–0.36 dB lost in the parts).
- Tolerance worst at ±10 %: L-net 1 −15.9 dB, L-net 2 −14.1 dB. Stub ±1 mm on both l and d: −9.97 to −12.6 dB.
- Outputs: `results/stage4_*` (7 PNGs, comparison CSV/MD, results JSON, log).

## PROJECT STATUS: ALL STAGES COMPLETE (Stages 1–5 accepted; final deliverables written 2026-12-02)
- Final deliverables: `results/master_comparison.csv/.md` (built by `make_master_table.py` from saved
  Stage 4/5 results; no new simulations) and `results/README.md` (viva: equations, assumptions,
  formula-vs-simulation differences, plot guide, limitations).
- If results are regenerated, re-run `make_master_table.py` and check the README numbers against it.

## Stage 5 status (run 2026-11-15, ACCEPTED 2026-12-02) — `stage5_stub_fullwave.py`
- Stage 4 accepted by the user. Board: feed 62 mm with a 25 mm MSL port (a 15 mm port gave a bad baseline:
  Z0 53.4 Ω, Zin 153.6 + j99.4 Ω — keep the port at 25 mm). Baseline no-stub Zin(2.4 GHz) = 217.7 − j14.7 Ω.
- Conventions: d = patch edge → stub centre line; l = feed-line edge → stub end; short = ideal PEC wall;
  S11 referenced at the junction centre. 21 runs (baseline + 4 designs × {nom, l±1, d±1}), all converged
  to −40 dB. Runs are cached in `results/stage5_touchstone/` (use `--rerun` to redo).
- Nominal full-wave S11 at 2.4 GHz: stub1 open −16.5, stub1 short −23.7, stub2 open −21.1, stub2 short −24.8 dB;
  minima 2–8 MHz below the MLine prediction; BW 31–34 MHz. Open stubs prefer l − 1 mm (open-end effect).

## Stages
1. Hand design in Python → `results/stage1_design.json`.
2. openEMS simulation of the patch (S11, Zin), export Touchstone.
3. Matching design: both L-network solutions and both single shunt-stub solutions, Smith chart.
4. scikit-rf analysis: cascade networks; S11, VSWR, accepted power, mismatch loss, −10 dB bandwidth;
   finite-Q and ±5% / ±10% tolerance sweeps.
5. Full-wave stub check in openEMS with a sweep of stub length and position.

Final output: `results/` folder with plots, a comparison table (CSV and Markdown), and a README
with the equations and assumptions, for the viva.

## Rules
- Work one stage at a time and **stop for the user's sign-off** before starting the next.
- Show the full output of runs.
- Flag anything that looks wrong; never fix it silently.
- If openEMS can't be built after a reasonable attempt, do Stages 3 and 4 with a synthetic load
  of 250 + j0 Ω.
