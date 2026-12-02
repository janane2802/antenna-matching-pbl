"""Stage 3: matching-network design at f0 = 2.4 GHz.

Load: the tuned patch edge impedance from Stage 2 (results/stage2_tuned_patch_edge.s1p).
An idealised 250 + j0 ohm load is also designed, for comparison in the report.

Designs (Pozar, "Microwave Engineering", 4th ed., sec. 5.1 and 5.2):
  * L-network, both solutions. Since R_L > Z0, the shunt element goes across the load
    and the series element is on the 50 ohm side.
  * Single shunt stub, both solutions (distance d from the load, stub length l),
    open-circuited stub (no via, the natural choice in microstrip) and the
    short-circuited alternative.
Lengths use the hand-calculated feed-line lambda_g = 91.316 mm (Stage 1).

Every design is checked by computing Zin of the ideal network at f0.

Outputs: results/stage3_matching.json, results/stage3_smith.png
"""

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import skrf as rf

ROOT = Path(__file__).parent
RES = ROOT / "results"
s1 = json.loads((RES / "stage1_design.json").read_text())

F0 = s1["inputs"]["f0_Hz"]
Z0 = 50.0
LAM_G = s1["feed"]["lambda_g_mm"]       # 91.316 mm, feed line (user decision)
W = 2 * np.pi * F0

ntw = rf.Network(str(RES / "stage2_tuned_patch_edge.s1p"))
i0 = int(np.argmin(np.abs(ntw.f - F0)))
assert abs(ntw.f[i0] - F0) < 1.0, "2.4 GHz is not on the Touchstone grid"
ZL_SIM = complex(ntw.z[i0, 0, 0])
ZL_IDEAL = 250 + 0j


def x_to_part(X):
    """Series reactance -> component."""
    return ("L", X / W * 1e9, "nH") if X > 0 else ("C", -1 / (W * X) * 1e12, "pF")


def b_to_part(B):
    """Shunt susceptance -> component."""
    return ("C", B / W * 1e12, "pF") if B > 0 else ("L", -1 / (W * B) * 1e9, "nH")


def l_network(ZL):
    """Pozar 5.1, R_L > Z0 case: shunt jB across the load, series jX toward the source."""
    RL, XL = ZL.real, ZL.imag
    assert RL > Z0, "this form needs R_L > Z0"
    root = np.sqrt(RL / Z0) * np.sqrt(RL**2 + XL**2 - Z0 * RL)
    sols = []
    for sgn in (+1, -1):
        B = (XL + sgn * root) / (RL**2 + XL**2)
        X = 1 / B + XL * Z0 / RL - Z0 / (B * RL)
        Zin = 1j * X + 1 / (1j * B + 1 / ZL)
        sols.append({"B_S": B, "X_ohm": X, "shunt": b_to_part(B), "series": x_to_part(X),
                     "Zin_check_ohm": Zin})
    return sols


def shunt_stub(ZL):
    """Pozar 5.2: single shunt stub. Returns d and the open and short stub lengths."""
    RL, XL = ZL.real, ZL.imag
    Y0 = 1 / Z0
    root = np.sqrt(RL * ((Z0 - RL) ** 2 + XL**2) / Z0)
    sols = []
    for sgn in (+1, -1):
        t = (XL + sgn * root) / (RL - Z0)
        d_lam = np.arctan(t) / (2 * np.pi)
        if d_lam < 0:
            d_lam += 0.5
        # Susceptance seen at distance d (to be cancelled by the stub)
        Zd = Z0 * (ZL + 1j * Z0 * t) / (Z0 + 1j * ZL * t)
        G, B = (1 / Zd).real, (1 / Zd).imag
        Bs = -B                                          # stub must supply -B
        lo = np.arctan(Bs / Y0) / (2 * np.pi)            # open: Y = jY0 tan(bl)
        ls = np.arctan(-Y0 / Bs) / (2 * np.pi)           # short: Y = -jY0 cot(bl)
        lo, ls = lo % 0.5, ls % 0.5
        Yin_o = 1 / Zd + 1j * Y0 * np.tan(2 * np.pi * lo)
        Yin_s = 1 / Zd - 1j * Y0 / np.tan(2 * np.pi * ls)
        sols.append({"t": t, "d_lambda": d_lam, "d_mm": d_lam * LAM_G,
                     "G_at_d_S": G, "B_at_d_S": B, "B_stub_S": Bs,
                     "open_l_lambda": lo, "open_l_mm": lo * LAM_G,
                     "short_l_lambda": ls, "short_l_mm": ls * LAM_G,
                     "Zin_check_open_ohm": 1 / Yin_o, "Zin_check_short_ohm": 1 / Yin_s})
    return sols


def fmt_z(z):
    return f"{z.real:.3f} {z.imag:+.3f}j"


def report(name, ZL):
    gam = (ZL - Z0) / (ZL + Z0)
    print("=" * 72)
    print(f"LOAD: {name}   ZL = {ZL.real:.2f} {ZL.imag:+.2f}j ohm   "
          f"|Gamma| = {abs(gam):.4f} ({20*np.log10(abs(gam)):.2f} dB), "
          f"zL = {fmt_z(ZL/Z0)}")
    print("=" * 72)
    ln = l_network(ZL)
    print("L-network (shunt across load, series toward 50 ohm source)")
    for k, s in enumerate(ln, 1):
        sh, se = s["shunt"], s["series"]
        print(f"  Solution {k}: B = {s['B_S']*1e3:+.4f} mS -> shunt {sh[0]} = {sh[1]:.3f} {sh[2]};"
              f"  X = {s['X_ohm']:+.3f} ohm -> series {se[0]} = {se[1]:.3f} {se[2]}")
        print(f"              check: Zin = {fmt_z(s['Zin_check_ohm'])} ohm")
    st = shunt_stub(ZL)
    print(f"Single shunt stub (lambda_g = {LAM_G:.3f} mm)")
    for k, s in enumerate(st, 1):
        print(f"  Solution {k}: d = {s['d_lambda']:.4f} lambda = {s['d_mm']:.3f} mm;"
              f"  y(d) = {s['G_at_d_S']*Z0:.4f} {s['B_at_d_S']*Z0:+.4f}j (norm), stub b = {s['B_stub_S']*Z0:+.4f}")
        print(f"              open stub  l = {s['open_l_lambda']:.4f} lambda = {s['open_l_mm']:.3f} mm"
              f"   check: Zin = {fmt_z(s['Zin_check_open_ohm'])} ohm")
        print(f"              short stub l = {s['short_l_lambda']:.4f} lambda = {s['short_l_mm']:.3f} mm"
              f"   check: Zin = {fmt_z(s['Zin_check_short_ohm'])} ohm")
    return ln, st


# ---------------- Design ----------------
print(f"f0 = {F0/1e9:.3f} GHz, Z0 = {Z0:.0f} ohm, feed lambda_g = {LAM_G:.3f} mm")
print(f"Load read from stage2_tuned_patch_edge.s1p at {ntw.f[i0]/1e9:.4f} GHz")
designs = {"sim": (ZL_SIM, *report("openEMS tuned patch edge", ZL_SIM)),
           "ideal": (ZL_IDEAL, *report("idealised 250 + j0", ZL_IDEAL))}

# Plausibility flags
print("=" * 72)
print("Flags")
flags = []
for key, (ZL, ln, st) in designs.items():
    for k, s in enumerate(ln, 1):
        for kind, (part, val, unit) in (("shunt", s["shunt"]), ("series", s["series"])):
            if (unit == "pF" and val < 0.3) or (unit == "nH" and val < 1.0):
                flags.append(f"{key} L-net sol {k}: {kind} {part} = {val:.3f} {unit} is very small; "
                             "pad/parasitic values at 2.4 GHz are comparable")
            if (unit == "pF" and val > 50) or (unit == "nH" and val > 50):
                flags.append(f"{key} L-net sol {k}: {kind} {part} = {val:.3f} {unit} is large; "
                             "self-resonance may be near 2.4 GHz")
    for k, s in enumerate(ln, 1):
        err = abs(s["Zin_check_ohm"] - Z0)
        if err > 1e-6:
            flags.append(f"{key} L-net sol {k}: check failed, |Zin-50| = {err:.2e}")
    for k, s in enumerate(st, 1):
        for typ in ("open", "short"):
            err = abs(s[f"Zin_check_{typ}_ohm"] - Z0)
            if err > 1e-6:
                flags.append(f"{key} stub sol {k} {typ}: check failed, |Zin-50| = {err:.2e}")
print("\n".join("  - " + f for f in flags) if flags else "  none")

# ---------------- Smith chart (simulated load) ----------------
BLUE, ORANGE, INK, MUTED = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e"
g = lambda z: (z / Z0 - 1) / (z / Z0 + 1)
ZL, ln, st = designs["sim"]
fig, axes = plt.subplots(1, 2, figsize=(12, 6.2), tight_layout=True)
tt = np.linspace(0, 1, 200)

ax = axes[0]
rf.plotting.smith(ax=ax, draw_labels=True, ref_imm=Z0)
for k, (s, col, ls) in enumerate(zip(ln, (BLUE, ORANGE), ("-", "--")), 1):
    y1 = 1 / ZL + 1j * s["B_S"] * tt                      # shunt B: constant-G circle
    z1 = 1 / y1[-1]
    z2 = z1 + 1j * s["X_ohm"] * tt                        # series X: constant-R circle
    G1, G2 = g(1 / y1), g(z2)
    sh, se = s["shunt"], s["series"]
    ax.plot(G1.real, G1.imag, color=col, ls=ls, lw=2,
            label=f"Sol {k}: shunt {sh[0]} {sh[1]:.2f} {sh[2]}, series {se[0]} {se[1]:.2f} {se[2]}")
    ax.plot(G2.real, G2.imag, color=col, ls=ls, lw=2)
    ax.plot(G1[-1].real, G1[-1].imag, "o", ms=6, color=col, mec="white", mew=1.5)
ax.plot(g(ZL).real, g(ZL).imag, "s", ms=9, color=INK, mec="white", mew=1.5, label=f"ZL = {ZL.real:.1f} {ZL.imag:+.1f}j Ω")
ax.plot(0, 0, "*", ms=12, color=INK)
ax.set_title("L-network: shunt element, then series element", color=INK)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), fontsize=8.5, frameon=False)

ax = axes[1]
rf.plotting.smith(ax=ax, draw_labels=True, ref_imm=Z0)
for k, (s, col, ls) in enumerate(zip(st, (BLUE, ORANGE), ("-", "--")), 1):
    Gl = g(ZL) * np.exp(-2j * 2 * np.pi * s["d_lambda"] * tt)   # toward generator
    yd = 1 / (Z0 * (1 + Gl[-1]) / (1 - Gl[-1]))
    ys = yd + 1j * s["B_stub_S"] * tt                           # stub: constant-G circle
    Gs = g(1 / ys)
    ax.plot(Gl.real, Gl.imag, color=col, ls=ls, lw=2,
            label=f"Sol {k}: d = {s['d_mm']:.2f} mm, open stub {s['open_l_mm']:.2f} mm "
                  f"(short {s['short_l_mm']:.2f} mm)")
    ax.plot(Gs.real, Gs.imag, color=col, ls=ls, lw=2)
    ax.plot(Gl[-1].real, Gl[-1].imag, "o", ms=6, color=col, mec="white", mew=1.5)
ax.plot(g(ZL).real, g(ZL).imag, "s", ms=9, color=INK, mec="white", mew=1.5, label=f"ZL = {ZL.real:.1f} {ZL.imag:+.1f}j Ω")
ax.plot(0, 0, "*", ms=12, color=INK)
ax.set_title(f"Single shunt stub: line d, then stub (λg = {LAM_G:.1f} mm)", color=INK)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), fontsize=8.5, frameon=False)
fig.suptitle("Stage 3 matching at 2.4 GHz, tuned patch load (circle = end of first element)",
             color=INK)
fig.savefig(RES / "stage3_smith.png", dpi=150, bbox_inches="tight")


# ---------------- Save ----------------
def clean(o):
    if isinstance(o, complex):
        return [o.real, o.imag]
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.generic):
        return clean(o.item())
    return o


out = {"f0_Hz": F0, "Z0_ohm": Z0, "lambda_g_mm": LAM_G, "flags": flags}
for key, (ZL, ln, st) in designs.items():
    out[key] = {"ZL_ohm": ZL, "L_network": ln, "shunt_stub": st}
(RES / "stage3_matching.json").write_text(json.dumps(clean(out), indent=2))
print("Saved results/stage3_matching.json, results/stage3_smith.png")
