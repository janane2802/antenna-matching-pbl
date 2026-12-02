# L-Network and Stub-Based Impedance Matching for a 2.4 GHz Patch Antenna

**Course:** EC372IA, Antennas and 5G Cellular Communication (RVCE), Project-Based Learning
**Tools:** openEMS 0.37-dev (FDTD, built headless from source), scikit-rf 2.2, numpy, matplotlib. All open source.

---

## 1. The problem

A rectangular microstrip patch fed **at its radiating edge, with no inset**, has a high input resistance
(here about 220–245 Ω) at resonance. Connected to a 50 Ω line, it reflects about 40 % of the incident power
(S11 ≈ −4 dB, VSWR ≈ 4.4). The project designs two kinds of matching network to fix this and compares them
at 2.4 GHz:

1. **Lumped L-network** (two reactive components), both solutions: low-pass and high-pass.
2. **Single shunt stub** (a length of line *d* and a stub of length *l*), both solutions, each as an open
   stub and as a short-circuited stub.

The networks are compared on S11, VSWR, accepted power, mismatch loss, −10 dB bandwidth and
sensitivity to manufacturing error, using circuit simulation (scikit-rf) and full-wave simulation (openEMS).

**Headline result.** Every design moves S11 at 2.4 GHz from −4.0 dB to between −16.5 dB and an exact
match, recovering about 2.2 dB of mismatch loss. The −10 dB bandwidth is about 28–34 MHz (≈1.3 %)
for **all** methods, because the patch's own Q limits it, not the matching network. The real differences are in
**losses** (lossy lumped parts throw away 7–8 % of the power while still showing an excellent S11) and in
**sensitivity**: ±10 % on both lumped parts keeps S11 at −14.1 dB or better. A ±1 mm error in one stub
dimension keeps it at −11.7 dB or better in full-wave. With both stub dimensions 1 mm off together
(scikit-rf only), the worst case reaches −10.0 dB.

---

## 2. Design flow

| Stage | What | Script | Key output |
|---|---|---|---|
| 1 | Hand design: patch W, L, edge Rin, 50 Ω feed width | `stage1_design.py` | `stage1_design.json` |
| 2 | openEMS simulation of the bare patch; one length correction to bring resonance to 2.4 GHz | `stage2_openems.py` | `stage2_tuned_patch_edge.s1p` (the load) |
| 3 | Matching design at 2.4 GHz: 2 L-network + 2 stub solutions, Smith chart | `stage3_matching.py` | `stage3_matching.json`, `stage3_smith.png` |
| 4 | Circuit analysis in scikit-rf: cascade each network onto the simulated antenna; finite Q, tolerance, ±1 mm | `stage4_analysis.py` | `stage4_*` |
| 5 | Full-wave openEMS check of the stubs with a ±1 mm length/position sweep (21 runs) | `stage5_stub_fullwave.py` | `stage5_*`, `stage5_touchstone/` |
| — | Master comparison table | `make_master_table.py` | `master_comparison.csv/.md` |

Each stage's design values were checked by the user before the next stage started. To reproduce, run the
scripts in order inside the project's virtualenv (`.venv/bin/python <script>`). Stage 2 is run as
`stage2_openems.py --L 40.131 --prefix stage2_tune1` for the tuned patch (outputs renamed `stage2_tuned_*`).
Stage 5 caches finished runs; `--rerun` forces new runs.

### Fixed design data

| Quantity | Value |
|---|---|
| Design frequency f₀ | 2.4 GHz (λ₀ = 124.914 mm) |
| Substrate | RT/Duroid 5880: εr = 2.2, h = 1.57 mm, tanδ = 0.0009 |
| Patch (hand design) | W = 49.376 mm, L = 41.337 mm |
| Patch (after simulation retune) | W = 49.376 mm, **L = 40.131 mm** |
| 50 Ω feed / stub width | 4.837 mm (hand); 4.84 mm used in Stages 4–5 |
| Reference impedance Z₀ | 50 Ω |

---

## 3. Equations used

### 3.1 Patch antenna, transmission-line model (Balanis, *Antenna Theory*, ch. 14)

```
W       = c / (2 f0) · sqrt( 2 / (εr + 1) )                                  (14-6)
εreff   = (εr + 1)/2 + (εr − 1)/2 · (1 + 12 h / W)^(−1/2)                     (14-1)
ΔL      = 0.412 h · (εreff + 0.3)(W/h + 0.264) / [ (εreff − 0.258)(W/h + 0.8) ]  (14-2)
L       = c / (2 f0 sqrt(εreff)) − 2 ΔL                                        (14-7)
```

Edge input resistance, from the conductance of the two radiating slots:

```
G1   = I1 / (120 π²),   I1 = ∫₀^π [ sin(k0 W cosθ / 2) / cosθ ]² sin³θ dθ          (14-12, 14-13)
G12  = 1 / (120 π²) ∫₀^π [ sin(k0 W cosθ / 2) / cosθ ]² J0(k0 L sinθ) sin³θ dθ      (14-18a)
Rin  = 1 / [ 2 (G1 + G12) ]                                                         (14-17)
```

Results: εreff = 2.1105, ΔL = 0.8277 mm, G1 = 1.572 mS, G12 = 0.470 mS → **Rin = 244.8 Ω**.
Ignoring the coupling (G12 = 0) gives 318 Ω. The small-patch shortcut G1 ≈ W²/(90 λ0²) overestimates
G1 by about 10 % here, because W ≈ 0.4 λ0 is not small.

### 3.2 Microstrip line (Pozar, *Microwave Engineering*, sec. 3.8; Hammerstad)

```
B    = 377 π / (2 Z0 sqrt(εr))
W/h  = (2/π) · [ B − 1 − ln(2B − 1) + (εr − 1)/(2 εr) · ( ln(B − 1) + 0.39 − 0.61/εr ) ]   (W/h > 2)
εreff (feed) = (εr + 1)/2 + (εr − 1)/2 · (1 + 12 h / W)^(−1/2)
λg   = λ0 / sqrt(εreff)
```

Result: W/h = 3.081 → W = 4.837 mm; εreff = 1.871; **λg = 91.316 mm** (used for all stub lengths).
scikit-rf's `MLine` (Hammerstad–Jensen with Kirschning–Jansen dispersion) gives εreff = 1.892 and
λg = 90.81 mm at 2.4 GHz for the same line (see section 5).

### 3.3 Reflection, VSWR and power

```
Γ          = (ZL − Z0) / (ZL + Z0)
S11 (dB)   = 20 log10 |Γ|            (return loss = −S11 in dB)
VSWR       = (1 + |Γ|) / (1 − |Γ|)
Accepted power fraction  = 1 − |Γ|²
Mismatch loss (dB)       = −10 log10 (1 − |Γ|²)
```

Power **delivered to the antenna** through a (possibly lossy) 2-port matching network M with load Γ_L:

```
P_del / P_inc = |S21|² (1 − |Γ_L|²) / |1 − S22 Γ_L|²
```

This equals the accepted power for a lossless network. For lossy parts it is smaller, because the
difference is dissipated in the network.

### 3.4 L-network (Pozar sec. 5.1), case R_L > Z0

The shunt element goes **across the load** and the series element toward the 50 Ω source. With ZL = RL + jXL:

```
B = [ XL ± sqrt(RL/Z0) · sqrt(RL² + XL² − Z0 RL) ] / (RL² + XL²)
X = 1/B + XL Z0 / RL − Z0 / (B RL)
```

Converting the values to components at ω = 2π f0:

```
B > 0 → shunt C = B/ω        B < 0 → shunt L = −1/(ω B)
X > 0 → series L = X/ω       X < 0 → series C = −1/(ω X)
```

Check for a purely real load (Q-matching): Q = sqrt(RL/Z0 − 1), X = Q·Z0, B = Q/RL.
For 250 Ω this gives Q = 2, X = 100 Ω, B = 8 mS, exactly what the script returns.

For the simulated load ZL = 213.02 − j38.83 Ω:

| Solution | Shunt (across patch) | Series (to source) | Type |
|---|---|---|---|
| 1 | C = 0.501 pF (B = +7.55 mS) | L = 6.116 nH (X = +92.2 Ω) | low-pass |
| 2 | L = 7.202 nH (B = −9.21 mS) | C = 0.719 pF (X = −92.2 Ω) | high-pass |

### 3.5 Single shunt stub (Pozar sec. 5.2)

With t = tan(βd):

```
t = [ XL ± sqrt( RL ((Z0 − RL)² + XL²) / Z0 ) ] / (RL − Z0)              (RL ≠ Z0)
d/λ = (1/2π) arctan t          (t ≥ 0)
d/λ = (1/2π) (π + arctan t)    (t < 0)
B   = [ RL² t − (Z0 − XL t)(XL + Z0 t) ] / ( Z0 [ RL² + (XL + Z0 t)² ] )
open stub:   l_o/λ = −(1/2π) arctan(B / Y0)
short stub:  l_s/λ =  (1/2π) arctan(Y0 / B)       (add λ/2 if negative)
```

The stub supplies susceptance −B, cancelling the B seen at distance d, where the real part of the admittance
is already Y0. With λg = 91.316 mm:

| Solution | d (from patch edge) | open stub l | short stub l |
|---|---|---|---|
| 1 | 15.736 mm (0.1723 λ) | 30.851 mm (0.3379 λ) | 8.022 mm (0.0879 λ) |
| 2 | 28.654 mm (0.3138 λ) | 14.807 mm (0.1621 λ) | 37.636 mm (0.4121 λ) |

### 3.6 Finite-Q component models (scikit-rf `inductor_q`, `capacitor_q`)

```
Inductor:  L in series with R ≈ ωL / Q   (plus a small DC part, 5 % of R at f0 by default)
Capacitor: C in parallel with R = Q / (ω0 C)
```

### 3.7 Other relations used

```
Resonance retune (Stage 2):   L_new = L_old · f_res,sim / f0 = 41.337 · 2.330/2.4 = 40.131 mm
Open-end extension (Hammerstad, same form as ΔL above), feed line W/h = 3.083:
    Δl_oc = 0.412 h (εreff + 0.3)(W/h + 0.264) / [ (εreff − 0.258)(W/h + 0.8) ] ≈ 0.75 mm
−10 dB bandwidth: the contiguous band where |S11| < −10 dB around 2.4 GHz, with band edges found by
    linear interpolation of S11 (dB) between frequency points
```

---

## 4. Assumptions

**Antenna and simulation (openEMS)**
- Conductors are perfect electric conductors (PEC) of zero thickness. The substrate loss is included as
  conductivity κ = ω0 ε0 εr tanδ, with tanδ = 0.0009 (datasheet value at 10 GHz, assumed constant).
- Board: patch plus 20 mm of substrate/ground margin. The Stage 2 feed is 25 mm; the Stage 5 feed is 62 mm,
  so every stub position fits. PML absorbing boundaries are 40 mm of air away. The mesh is λ/20 in the
  substrate at 3.4 GHz with 0.5 mm resolution at metal edges and 4 cells through the substrate.
- Excitation: a Gaussian pulse from 1.4 to 3.4 GHz; each run stops when the field energy falls to −40 dB.
  Every run reached this criterion.
- The port is a microstrip (MSL) port, 25 mm long, terminated in 50 Ω. Its reference plane is moved
  (de-embedded) to the patch edge (Stage 2) or to the centre of the stub junction (Stage 5).
  A 15 mm port was tried and rejected: it gave Z0 = 53.4 Ω and a wrong patch impedance.
- Frequency sampling: 1001 points from 1.4 to 3.4 GHz, a 2 MHz step.

**Matching (Stages 3–4)**
- The matching is designed at a single frequency, 2.4 GHz, for the simulated Zin = 213.02 − j38.83 Ω.
- Lumped parts are ideal (or finite-Q in the sweep) and sit **directly at the patch edge**: no pads,
  no connecting line, no parasitic effects.
- Stubs and lines use scikit-rf `MLine`: W = 4.84 mm, frequency-dependent εreff, tanδ = 0.0009,
  lossless zero-thickness conductors. **There is no T-junction or open-end model.**
- Stub lengths are designed with the hand-calculated λg = 91.316 mm, as decided in Stage 1.

**Full-wave stubs (Stage 5)**
- *d* is measured from the patch edge to the stub's **centre line**. *l* is measured from the **edge** of the
  feed line to the stub end. Measuring *l* from the feed's centre line instead would add 2.42 mm.
- The short stub ends in an ideal PEC wall across its full width (no via inductance).
- The sweep changes one variable at a time: nominal, l ± 1 mm and d ± 1 mm for each of the 4 designs.

---

## 5. Formula vs simulation: the differences found

| # | Quantity | Formula / circuit model | Simulation | Difference and reason |
|---|---|---|---|---|
| 1 | Patch resonance with L = 41.337 mm | 2.400 GHz | **2.330 GHz** (Im Zin = 0, Re Zin peak); finer mesh: 2.338 GHz | **−2.9 %** (−70 MHz). The ΔL formula underestimates the fringing on this fairly thick substrate (h/λ0 = 0.0126). Fixed by one length scaling to L = 40.131 mm, which resonates at 2.3954 GHz (−4.6 MHz). |
| 2 | Edge resistance at resonance | 244.8 Ω (G1 + G12) | 233.8 Ω (untuned), 234.8 Ω (fine mesh), 225.4 Ω (tuned), 220.4 Ω (Stage 5 board) | −4 to −10 %. The formula is good to within about 10 %; ignoring G12 (318 Ω) would be 35–45 % off. |
| 3 | Zin at exactly 2.4 GHz after the retune | ≈ 245 + j0 Ω expected | 213.0 − j38.8 Ω | Near resonance the reactance changes by about 7.5 Ω/MHz, so the remaining 4.6 MHz offset gives −j39 Ω. The matching was designed for the simulated value. |
| 4 | Feed-line guided wavelength | **91.32 mm** (quasi-static εreff = 1.871) | 90.81 mm (MLine, dispersive εreff 1.892); 89.7–90.6 mm (openEMS port) | **−0.55 %** in scikit-rf, so stubs built to 91.32 mm are electrically slightly long. In scikit-rf the stubs then reach −27 to −36 dB rather than a perfect match. |
| 5 | Stub-matched S11 minimum | MLine prediction | openEMS full-wave | The full-wave minima are **2–8 MHz lower** (stub 1 open −8, stub 1 short −4, stub 2 open −6, stub 2 short −2 MHz). That is only 1–4 steps of the 2 MHz grid. Cause: the T-junction and stub-end effects that MLine does not model. |
| 6 | Best open-stub length | design l | full-wave best at l − 1 mm | The open end's fringing field makes the stub act ≈ 0.75 mm longer (Δl_oc, sec. 3.7). Stub 1 open improves from −16.5 to −24.8 dB at l − 1 mm. Short stubs (ideal wall, no fringing) are best at nominal length. |
| 7 | Bare-patch Zin, Stage 2 board vs Stage 5 board | — | 213.0 − j38.8 → 217.7 − j14.7 Ω | The longer feed and new mesh moved the resonance by +4 MHz. The stub designs still predict about −30 dB on the Stage 5 baseline. |

---

## 6. Results

The full table, with every row labelled **scikit-rf** or **openEMS full-wave**, is in
[`master_comparison.md`](master_comparison.md) / `master_comparison.csv`. In summary, at 2.4 GHz:

| Design | Source | S11 (dB) | VSWR | Mismatch loss (dB) | −10 dB BW (MHz) | Worst S11 under error |
|---|---|---|---|---|---|---|
| Unmatched | openEMS | −4.01 | 4.41 | 2.199 | — | — |
| L-net low-pass (0.501 pF ∥, 6.116 nH series) | scikit-rf | exact | 1.00 | 0 | 32.4 | −15.9 dB at ±10 % |
| L-net high-pass (7.202 nH ∥, 0.719 pF series) | scikit-rf | exact | 1.00 | 0 | 32.4 | −14.1 dB at ±10 % |
| L-net, QL = 30, QC = 100 | scikit-rf | −29.2 / −28.4 | 1.07–1.08 | 0.005 | 34 | **only 92–93 % delivered** |
| Stub 1 open | scikit-rf / **openEMS** | −30.4 / **−16.5** | 1.06 / 1.35 | 0.004 / 0.098 | 31.1 / 33.9 | −15.6 / −11.7 dB at ±1 mm |
| Stub 1 short | scikit-rf / **openEMS** | −35.7 / **−23.7** | 1.03 / 1.14 | 0.001 / 0.019 | 31.7 / 33.0 | −16.0 / −15.2 dB at ±1 mm |
| Stub 2 open | scikit-rf / **openEMS** | −30.2 / **−21.1** | 1.06 / 1.19 | 0.004 / 0.034 | 29.9 / 31.3 | −15.3 / −13.0 dB at ±1 mm |
| Stub 2 short | scikit-rf / **openEMS** | −26.8 / **−24.8** | 1.10 / 1.12 | 0.009 / 0.014 | 28.4 / 32.1 | −14.4 / −14.4 dB at ±1 mm |

**What to take from it**
- **Every network fixes the mismatch.** At 2.4 GHz the mismatch loss falls from 2.2 dB to below 0.1 dB.
- **Bandwidth is set by the patch, not by the matching.** All designs give about 28–34 MHz
  (1.2–1.4 %). The patch's own Q limits this; a single-frequency, two-element match cannot widen it.
- **Good S11 can hide loss.** With lossy parts (QL = 30, QC = 100) S11 stays near −29 dB, but 7–8 % of the
  power (0.33–0.36 dB) is dissipated in the L-network. S11 alone does not show this.
- **Sensitivity:** ±10 % on both lumped parts keeps S11 at −14 dB or better. A ±1 mm error on a stub
  dimension keeps S11 at −11.7 dB or better in full-wave; both dimensions off together reach −10.0 dB in
  scikit-rf (stub 2 short). Stubs further from the patch (solution 2) and the
  longer open stub (stub 1 open) are the most sensitive.
- **Full-wave confirms the stub designs** to within a few MHz. The circuit model's main blind spot is the
  open-end effect: open stubs come out about 0.75–1 mm too long.

---

## 7. What each plot shows

| File | What it shows |
|---|---|
| `stage2_untuned_s11.png` | S11 of the hand-designed patch (L = 41.337 mm): minimum −3.98 dB at 2.352 GHz, not at 2.4 GHz. |
| `stage2_untuned_zin.png` | Re/Im Zin at the patch edge: resonance (Re peak 234 Ω, Im = 0) at 2.330 GHz, so the formula is 2.9 % high. |
| `stage2_tuned_s11.png` | S11 after the retune (L = 40.131 mm): minimum −4.15 dB at 2.418 GHz; −4.01 dB at 2.4 GHz. |
| `stage2_tuned_zin.png` | Zin after the retune: resonance 2.3954 GHz, 225 Ω peak; Zin(2.4 GHz) = 213.0 − j38.8 Ω (the load for Stages 3–4). |
| `stage3_smith.png` | How each design reaches the Smith chart centre. L-network: along a constant-conductance circle (shunt element), then a constant-resistance circle (series element). Stub: rotation along a constant-\|Γ\| circle (line d), then a constant-conductance circle (stub). |
| `stage4_s11.png` | S11 vs frequency for the unmatched patch, both L-networks and all four stubs (scikit-rf). |
| `stage4_vswr.png` | The same as VSWR; the line marks VSWR = 2. |
| `stage4_accepted_power.png` | Accepted power 1 − \|Γ\|² vs frequency; the line marks 0.9 (= −10 dB). |
| `stage4_smith.png` | Smith-chart loops of each matched network from 2.2 to 2.6 GHz, with markers at 2.4 GHz. |
| `stage4_lnet_q.png` | L-networks with QL = 60/30 and QC = 100: how S11 and the delivered power change. |
| `stage4_lnet_tolerance.png` | Maps of S11 at 2.4 GHz against the shunt and series part errors (−10 to +10 %), with −10/−15/−20 dB contours. |
| `stage4_stub_sweep.png` | S11 at 2.4 GHz vs stub length and position errors of ±1 mm (scikit-rf, continuous). |
| `stage5_s11_nominal.png` | Nominal stubs: full-wave vs MLine prediction vs the bare patch, on the same Stage 5 board. |
| `stage5_s11_sweeps.png` | Full-wave S11 for each stub: nominal, l ± 1 mm and d ± 1 mm. |
| `stage5_sweep_2p4.png` | S11 at 2.4 GHz vs Δl and Δd: openEMS points against the MLine curves. |
| `stage5_smith.png` | Full-wave Smith-chart loops of the four nominal stub designs, 2.2–2.6 GHz. |

Data files: `stage1_design.json`, `stage2_*_summary.json`, `stage2_*_patch_edge.s1p`, `stage3_matching.json`,
`stage4_results.json`, `stage4_comparison.*`, `stage5_results.json`, `stage5_comparison.*`,
`stage5_touchstone/*.s1p` (21 full-wave runs), and the logs `stage*_log.txt` and `stage5_run.txt`.

---

## 8. Limitations and honest caveats

1. **The L-networks were never simulated in 3D.** Their results are circuit-level only: ideal or finite-Q parts
   placed exactly at the patch edge. A real board needs a short line to the parts, solder pads (about 0.1–0.2 pF
   each) and parts with their own parasitics and self-resonance. None of this is in the results, so the
   L-network rows are best cases. The stub rows have both circuit and full-wave results.
2. **The 0.5 pF capacitor is fragile.** In the low-pass L-network, typical pad capacitance is 20–40 % of the
   value. ±10 % already degrades S11 to −15.9 dB, and pad parasitics alone can exceed that. 0.5 pF parts are also
   usually only available with ±0.05–0.1 pF tolerance (10–20 %). The high-pass solution (0.719 pF) is
   slightly less exposed to this, but its ±10 % worst case is −14.1 dB.
3. **Lossy-part figures are model-dependent.** The QL = 30/60 and QC = 100 values are generic. Real chip
   inductors at 2.4 GHz have frequency-dependent Q, and the scikit-rf loss models are simple (sec. 3.6).
4. **The short stub is idealised.** It ends in a perfect metal wall. A real via (or row of vias) adds inductance
   and would detune the short stubs; their good full-wave results are a best case.
5. **The circuit model omits junction and end effects.** MLine has no T-junction and no open-end extension.
   This explains most of the 2–8 MHz offset and the open-stub preference for l − 1 mm.
6. **The design λg was kept at the hand value (91.3 mm) on purpose.** Using the dispersive 90.8 mm would have
   brought the scikit-rf stubs closer to a perfect match. The difference is reported rather than tuned away.
7. **Resolution limits.** The Touchstone data has a 2 MHz step, so the full-wave minimum frequencies and the
   2–8 MHz shifts are quantised (1–4 steps), and the deepest nulls (−45 dB) are not resolved. The bandwidths are
   robust: the native 2 MHz grid and a 0.1 MHz interpolated grid agree within 0.06 MHz.
8. **Mesh convergence was only checked once,** on the untuned patch (2.330 → 2.338 GHz with a finer mesh).
   The Stage 5 runs move the stub by 1 mm on a 0.5–3 mm mesh, so part of each ±1 mm change is mesh variation.
9. **The ±1 mm sweep is coarse.** With one variable changed at a time and 3 points per axis, the true full-wave
   optimum of (l, d) is not located. A finer 2D sweep would be needed.
10. **The matching is single-frequency, and the load moved.** The designs target the Stage 2 load. The Stage 5
    board's patch resonance moved by +4 MHz, which changes Zin(2.4 GHz) noticeably because the reactance
    near resonance is steep. Any real build will be detuned similarly by its connector, board size and εr
    tolerance (RT5880: εr 2.20 ± 0.02).
11. **Not modelled at all:** conductor loss and copper thickness, surface roughness, the SMA connector,
    radiation pattern and efficiency, and measurement. Accepted power is not radiated power.
12. **The stub dimension conventions are a modelling choice** (sec. 4). A different convention for l shifts
    every stub by 2.42 mm, more than the ±1 mm sweep.
