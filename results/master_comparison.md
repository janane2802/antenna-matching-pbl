# Master comparison: matching an edge-fed 2.4 GHz patch (ZL ≈ 213 − j39 Ω) to 50 Ω

| Design | Source | S11 @2.4 GHz (dB) | VSWR @2.4 | Accepted power (%) | Mismatch loss (dB) | Delivered to antenna (%) | -10 dB BW (MHz) | Worst S11 under error (dB) | Error basis |
|---|---|---|---|---|---|---|---|---|---|
| Patch edge, no matching | openEMS s1p | -4.01 | 4.41 | 60.27 | 2.199 | 60.27 | — | — | — |
| Patch edge, no matching (Stage 5 board) | **openEMS FW** | -4.04 | 4.375 | 60.57 | 2.177 | 60.57 | — | — | — |
| L-network low-pass (sol 1): ideal parts | scikit-rf | exact (−∞) | 1.0 | 100.0 | 0.0 | 100.0 | 32.41 | -15.95 | ±10 % on both parts (±5 %: -22.1 dB) |
| L-network low-pass (sol 1): QL = 30, QC = 100 | scikit-rf | -29.2 | 1.072 | 99.88 | 0.005 | 92.6 | 34.06 | — | see ideal row |
| L-network high-pass (sol 2): ideal parts | scikit-rf | exact (−∞) | 1.0 | 100.0 | 0.0 | 100.0 | 32.4 | -14.14 | ±10 % on both parts (±5 %: -20.8 dB) |
| L-network high-pass (sol 2): QL = 30, QC = 100 | scikit-rf | -28.41 | 1.079 | 99.86 | 0.006 | 91.91 | 33.79 | — | see ideal row |
| Stub 1 open | scikit-rf | -30.42 | 1.062 | 99.91 | 0.004 | 99.44 | 31.08 | -15.59 | ±1 mm on l or d, one at a time (both together: -12.6 dB) |
| Stub 1 open | **openEMS FW** | -16.51 | 1.352 | 97.76 | 0.098 | — | 33.89 | -11.66 | ±1 mm on l or d, one at a time (4 runs) |
| Stub 1 short | scikit-rf | -35.68 | 1.033 | 99.97 | 0.001 | 99.71 | 31.7 | -16.04 | ±1 mm on l or d, one at a time (both together: -12.1 dB) |
| Stub 1 short | **openEMS FW** | -23.71 | 1.14 | 99.57 | 0.019 | — | 32.95 | -15.22 | ±1 mm on l or d, one at a time (4 runs) |
| Stub 2 open | scikit-rf | -30.17 | 1.064 | 99.9 | 0.004 | 99.4 | 29.85 | -15.27 | ±1 mm on l or d, one at a time (both together: -10.5 dB) |
| Stub 2 open | **openEMS FW** | -21.14 | 1.192 | 99.23 | 0.034 | — | 31.29 | -12.98 | ±1 mm on l or d, one at a time (4 runs) |
| Stub 2 short | scikit-rf | -26.83 | 1.095 | 99.79 | 0.009 | 99.04 | 28.41 | -14.35 | ±1 mm on l or d, one at a time (both together: -10.0 dB) |
| Stub 2 short | **openEMS FW** | -24.81 | 1.122 | 99.67 | 0.014 | — | 32.1 | -14.36 | ±1 mm on l or d, one at a time (4 runs) |

**Sources.**
- *scikit-rf* = Stage 4 circuit analysis. The antenna is the openEMS Stage 2 Touchstone file; matching parts are ideal or finite-Q lumped models, and stubs/lines are scikit-rf `MLine` microstrip (Hammerstad–Jensen, Kirschning–Jansen dispersion, tanδ = 0.0009, no T-junction or open-end model).
- *openEMS FW* = Stage 5 full-wave FDTD of the whole board: patch, 62 mm feed, and the stub drawn as metal. Includes junction, end and coupling effects. The L-networks were **not** simulated full-wave.
- *openEMS s1p* = the Stage 2 simulated patch impedance, evaluated directly.

**Definitions.** Accepted power = 1 − |Γ|² at the input. Mismatch loss = −10 log₁₀(1 − |Γ|²). Delivered to antenna = power that reaches the patch after any loss in the matching network (not computed for the full-wave runs, where network and antenna are one structure). −10 dB BW = contiguous band with |S11| < −10 dB around 2.4 GHz. Worst S11 under error = the worst |S11| at 2.4 GHz over the stated error cases.

**Caution when comparing rows.** The two unmatched rows differ because the Stage 5 board (longer feed, new mesh) moved the patch resonance by +4 MHz; the reactance near resonance changes by about 7.5 Ω/MHz. Sensitivity bases differ (±10 % on a part vs ±1 mm on a length), so compare within a method, not across.
