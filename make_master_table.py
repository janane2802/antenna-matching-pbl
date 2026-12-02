"""Final deliverable: master comparison table merging Stage 4 (scikit-rf) and Stage 5 (openEMS full-wave).

Reads only saved results (no new simulations):
  results/stage4_results.json, results/stage3_matching.json, results/stage2_tuned_patch_edge.s1p,
  results/stage5_touchstone/*.s1p
Writes: results/master_comparison.csv, results/master_comparison.md
"""

import csv
import json
from pathlib import Path

import numpy as np
import skrf as rf

from stage5_stub_fullwave import bandwidth, RUNS   # import is safe: Stage 5 runs only under __main__

ROOT = Path(__file__).parent
RES = ROOT / "results"
s4 = json.loads((RES / "stage4_results.json").read_text())
s3 = json.loads((RES / "stage3_matching.json").read_text())["sim"]
F0 = 2.4e9

SRC_SKRF = "scikit-rf (Stage 4): openEMS antenna s1p + ideal/lossy lumped parts or MLine stubs"
SRC_FW = "openEMS full-wave (Stage 5): whole board incl. stub, junction and open/short end"


def from_gamma(g):
    g = abs(g)
    return {"S11": 20 * np.log10(g) if g > 1e-12 else -np.inf, "VSWR": (1 + g) / (1 - g),
            "acc": (1 - g**2) * 100, "ML": abs(10 * np.log10(1 - g**2))}


def fw_row(name):
    n = rf.Network(str(RES / "stage5_touchstone" / f"{name}.s1p"))
    i0 = int(np.argmin(np.abs(n.f - F0)))
    m = from_gamma(n.s[i0, 0, 0])
    bw = bandwidth(n.f, 20 * np.log10(np.abs(n.s[:, 0, 0])))
    return m, bw


rows = []


def add(method, design, source, m, bw_mhz, bw_note, delivered, sens, sens_basis, notes=""):
    rows.append({
        "Method": method, "Design": design, "Data source": source,
        "S11 @2.4 GHz (dB)": None if not np.isfinite(m["S11"]) else round(m["S11"], 2),
        "VSWR @2.4": round(m["VSWR"], 3), "Accepted power (%)": round(m["acc"], 2),
        "Mismatch loss (dB)": round(m["ML"], 3),
        "Delivered to antenna (%)": None if delivered is None else round(delivered, 2),
        "-10 dB BW (MHz)": None if bw_mhz is None else round(bw_mhz, 2), "BW note": bw_note,
        "Worst S11 under error (dB)": None if sens is None else round(sens, 2),
        "Error basis": sens_basis, "Notes": notes})


R4 = s4["results"]

# ---- Unmatched ----
r = R4["Unmatched"]
add("Unmatched", "Patch edge, no matching", "openEMS Stage 2 tuned s1p (evaluated in scikit-rf)",
    {"S11": r["S11_dB"], "VSWR": r["VSWR"], "acc": r["accepted"] * 100, "ML": r["mismatch_loss_dB"]},
    None, "never below -10 dB", r["accepted"] * 100, None, "—",
    "Zin = 213.0 - j38.8 ohm; load used for the Stage 3 designs")
m, bw = fw_row("baseline")
add("Unmatched", "Patch edge, no matching (Stage 5 board)", "openEMS full-wave (Stage 5 baseline)",
    m, None, "never below -10 dB", m["acc"], None, "—",
    "Zin = 217.7 - j14.7 ohm; 62 mm feed, re-meshed; resonance +4 MHz vs Stage 2")

# ---- L-networks (scikit-rf only) ----
LABEL = {"L-net 1": "L-network low-pass (sol 1)", "L-net 2": "L-network high-pass (sol 2)"}
for k in ("L-net 1", "L-net 2"):
    sol = s3["L_network"][int(k[-1]) - 1]
    parts = (f"series {sol['series'][0]} {sol['series'][1]:.3f} {sol['series'][2]}, "
             f"shunt {sol['shunt'][0]} {sol['shunt'][1]:.3f} {sol['shunt'][2]}")
    r = R4[k]
    tol = s4["tolerance"][k]
    add("L-network", f"{LABEL[k]}: ideal parts", SRC_SKRF,
        {"S11": r["S11_dB"] if r["S11_dB"] > -150 else -np.inf, "VSWR": r["VSWR"],
         "acc": r["accepted"] * 100, "ML": r["mismatch_loss_dB"]},
        r["bw_fine"]["BW_Hz"] / 1e6, "0.1 MHz interpolated grid", r["delivered"] * 100,
        tol["10%"]["worst_dB"], f"±10 % on both parts (±5 %: {tol['5%']['worst_dB']:.1f} dB)",
        parts + "; exact match at 2.4 GHz (S11 below numerical noise)")
    q = s4["finite_Q"][k]["QL=30, QC=100"]
    add("L-network", f"{LABEL[k]}: QL = 30, QC = 100", SRC_SKRF,
        {"S11": q["S11_dB"], "VSWR": q["VSWR"], "acc": q["accepted"] * 100, "ML": q["mismatch_loss_dB"]},
        q["BW_fine_Hz"] / 1e6, "0.1 MHz interpolated grid; widened by loss", q["delivered"] * 100,
        None, "see ideal row", "lossy parts: S11 still good, but power is lost as heat in the network")

# ---- Stubs: scikit-rf and full-wave, side by side ----
for k in (1, 2):
    for kind in ("open", "short"):
        name = f"Stub {k} {kind}"
        sol = s3["shunt_stub"][k - 1]
        geo = f"d = {sol['d_mm']:.2f} mm, l = {sol[f'{kind}_l_mm']:.2f} mm"
        r = R4[name]
        sw = s4["stub_sweep"][name]
        add("Shunt stub", f"{name}", SRC_SKRF,
            {"S11": r["S11_dB"], "VSWR": r["VSWR"], "acc": r["accepted"] * 100, "ML": r["mismatch_loss_dB"]},
            r["bw_fine"]["BW_Hz"] / 1e6, "0.1 MHz interpolated grid", r["delivered"] * 100,
            max(sw["worst_len_dB"], sw["worst_pos_dB"]),
            f"±1 mm on l or d, one at a time (both together: {sw['worst_both_dB']:.1f} dB)",
            geo + "; MLine has no T-junction / open-end model; lambda_g 90.81 vs 91.32 mm design")
        m, bw = fw_row(f"stub{k}_{kind}_nom")
        var = [20 * np.log10(abs(rf.Network(str(RES / "stage5_touchstone" / f"stub{k}_{kind}_{t}.s1p"))
                                 .s[int(np.argmin(np.abs(rf.Network(str(RES / 'stage5_touchstone' / 'baseline.s1p')).f - F0))), 0, 0]))
               for t in ("l-1", "l+1", "d-1", "d+1")]
        note = "" if bw and bw["contains_f0"] else "band does not contain 2.4 GHz"
        add("Shunt stub", f"{name}", SRC_FW, m,
            bw["BW_Hz"] / 1e6 if bw else None, ("2 MHz grid, linear edge interpolation " + note).strip(),
            None, max(var), "±1 mm on l or d, one at a time (4 runs)",
            geo + f"; best variant at 2.4 GHz: {min(zip(var, ('l-1', 'l+1', 'd-1', 'd+1')))[1]} "
                  f"({min(var):.1f} dB)")

cols = list(rows[0].keys())
with open(RES / "master_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)

SHORT = {SRC_SKRF: "scikit-rf", SRC_FW: "**openEMS FW**",
         "openEMS Stage 2 tuned s1p (evaluated in scikit-rf)": "openEMS s1p",
         "openEMS full-wave (Stage 5 baseline)": "**openEMS FW**"}
md_cols = ["Design", "Source", "S11 @2.4 GHz (dB)", "VSWR @2.4", "Accepted power (%)", "Mismatch loss (dB)",
           "Delivered to antenna (%)", "-10 dB BW (MHz)", "Worst S11 under error (dB)", "Error basis"]
md = ["# Master comparison: matching an edge-fed 2.4 GHz patch (ZL ≈ 213 − j39 Ω) to 50 Ω", "",
      "| " + " | ".join(md_cols) + " |", "|" + "|".join(["---"] * len(md_cols)) + "|"]
for r in rows:
    vals = []
    for c in md_cols:
        if c == "Source":
            vals.append(SHORT[r["Data source"]])
        elif c == "S11 @2.4 GHz (dB)" and r[c] is None:
            vals.append("exact (−∞)")
        else:
            vals.append("—" if r[c] in (None, "") else str(r[c]))
    md.append("| " + " | ".join(vals) + " |")
md += ["",
       "**Sources.**",
       "- *scikit-rf* = Stage 4 circuit analysis. The antenna is the openEMS Stage 2 Touchstone file; matching "
       "parts are ideal or finite-Q lumped models, and stubs/lines are scikit-rf `MLine` microstrip "
       "(Hammerstad–Jensen, Kirschning–Jansen dispersion, tanδ = 0.0009, no T-junction or open-end model).",
       "- *openEMS FW* = Stage 5 full-wave FDTD of the whole board: patch, 62 mm feed, and the stub drawn as metal. "
       "Includes junction, end and coupling effects. The L-networks were **not** simulated full-wave.",
       "- *openEMS s1p* = the Stage 2 simulated patch impedance, evaluated directly.",
       "",
       "**Definitions.** Accepted power = 1 − |Γ|² at the input. Mismatch loss = −10 log₁₀(1 − |Γ|²). "
       "Delivered to antenna = power that reaches the patch after any loss in the matching network "
       "(not computed for the full-wave runs, where network and antenna are one structure). "
       "−10 dB BW = contiguous band with |S11| < −10 dB around 2.4 GHz. "
       "Worst S11 under error = the worst |S11| at 2.4 GHz over the stated error cases.",
       "",
       "**Caution when comparing rows.** The two unmatched rows differ because the Stage 5 board (longer feed, "
       "new mesh) moved the patch resonance by +4 MHz; the reactance near resonance changes by about 7.5 Ω/MHz. "
       "Sensitivity bases differ (±10 % on a part vs ±1 mm on a length), so compare within a method, not across."]
(RES / "master_comparison.md").write_text("\n".join(md) + "\n")
print("\n".join(md))
print("\nSaved results/master_comparison.csv and results/master_comparison.md")
