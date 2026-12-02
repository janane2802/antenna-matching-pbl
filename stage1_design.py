"""Stage 1: hand design of an edge-fed rectangular microstrip patch (no inset).

Equations follow Balanis, "Antenna Theory", ch. 14 (transmission-line model) and
Pozar, "Microwave Engineering", sec. 3.8 (microstrip synthesis).
A scikit-rf MLine is used as an independent check of the 50 ohm feed line.

Output: results/stage1_design.json
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import j0
import skrf as rf
from skrf.media import MLine

# ---------------- Inputs ----------------
C0 = 299_792_458.0          # speed of light, m/s
F0 = 2.4e9                  # design frequency, Hz
EPS_R = 2.2                 # RT/Duroid
H = 1.57e-3                 # substrate height, m
Z0_FEED = 50.0              # feed-line impedance, ohm

lam0 = C0 / F0
k0 = 2 * np.pi / lam0


def eps_eff(w, h, er):
    """Quasi-static effective permittivity (W/h >= 1 form, Balanis 14-1)."""
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 12 * h / w) ** -0.5


# ---------------- Patch dimensions ----------------
W = C0 / (2 * F0) * np.sqrt(2 / (EPS_R + 1))                     # Balanis 14-6
ereff_patch = eps_eff(W, H, EPS_R)                               # Balanis 14-1
dL = 0.412 * H * ((ereff_patch + 0.3) * (W / H + 0.264)) / \
     ((ereff_patch - 0.258) * (W / H + 0.8))                     # Balanis 14-2
L_eff = C0 / (2 * F0 * np.sqrt(ereff_patch))
L = L_eff - 2 * dL                                               # Balanis 14-7

# ---------------- Edge input resistance (no inset) ----------------
# Slot self-conductance G1 (Balanis 14-12, 14-13)
def _g1_integrand(t):
    c = np.cos(t)
    if abs(c) < 1e-12:
        return 0.0
    return (np.sin(k0 * W / 2 * c) / c) ** 2 * np.sin(t) ** 3

I1, _ = quad(_g1_integrand, 0, np.pi, limit=200)
G1 = I1 / (120 * np.pi ** 2)

# Mutual conductance G12 between the two radiating slots (Balanis 14-18a)
def _g12_integrand(t):
    c = np.cos(t)
    if abs(c) < 1e-12:
        return 0.0
    return (np.sin(k0 * W / 2 * c) / c) ** 2 * j0(k0 * L * np.sin(t)) * np.sin(t) ** 3

I12, _ = quad(_g12_integrand, 0, np.pi, limit=200)
G12 = I12 / (120 * np.pi ** 2)

R_in_edge_selfonly = 1 / (2 * G1)                                # ignoring coupling
R_in_edge = 1 / (2 * (G1 + G12))                                 # Balanis 14-17 ("+" for odd mode)

# Small-W approximation for comparison: G1 ~ W^2 / (90 lam0^2)
G1_approx = W ** 2 / (90 * lam0 ** 2)

# ---------------- 50 ohm feed line (Hammerstad synthesis, Pozar 3.197) ----------------
A = Z0_FEED / 60 * np.sqrt((EPS_R + 1) / 2) + (EPS_R - 1) / (EPS_R + 1) * (0.23 + 0.11 / EPS_R)
B = 377 * np.pi / (2 * Z0_FEED * np.sqrt(EPS_R))
w_h_narrow = 8 * np.exp(A) / (np.exp(2 * A) - 2)
if w_h_narrow < 2:
    w_h = w_h_narrow
    branch = "W/h < 2 (A formula)"
else:
    w_h = 2 / np.pi * (B - 1 - np.log(2 * B - 1) +
                       (EPS_R - 1) / (2 * EPS_R) * (np.log(B - 1) + 0.39 - 0.61 / EPS_R))
    branch = "W/h > 2 (B formula)"
W_feed = w_h * H
ereff_feed = eps_eff(W_feed, H, EPS_R)
lam_g_feed = lam0 / np.sqrt(ereff_feed)
lam_g_patch = lam0 / np.sqrt(ereff_patch)

# Analysis check: Z0 of the synthesised width (Pozar 3.196, W/h >= 1)
Z0_check = 120 * np.pi / (np.sqrt(ereff_feed) * (w_h + 1.393 + 0.667 * np.log(w_h + 1.444)))

# ---------------- Independent check with scikit-rf ----------------
freq = rf.Frequency(F0, F0, 1, unit="Hz")
skrf_out = {}
for label, disp in (("quasi_static", "none"), ("kirschning_jansen", "kirschningjansen")):
    ml = MLine(frequency=freq, w=W_feed, h=H, t=None, ep_r=EPS_R, tand=0,
               model="hammerstadjensen", disp=disp, z0_port=50)
    z0 = float(np.real(ml.z0_characteristic[0]))
    ereff = float((ml.beta[0] / k0) ** 2)
    skrf_out[label] = {"Z0_ohm": z0, "eps_reff": ereff,
                       "lambda_g_mm": lam0 / np.sqrt(ereff) * 1e3}

# ---------------- Report ----------------
mm = 1e3
gamma_edge = (R_in_edge - Z0_FEED) / (R_in_edge + Z0_FEED)
vswr_edge = (1 + abs(gamma_edge)) / (1 - abs(gamma_edge))
s11_edge_db = 20 * np.log10(abs(gamma_edge))

lines = [
    "=" * 64,
    "STAGE 1: Edge-fed rectangular microstrip patch (hand design)",
    "=" * 64,
    f"f0                      = {F0/1e9:.3f} GHz",
    f"eps_r                   = {EPS_R}",
    f"h                       = {H*mm:.3f} mm",
    f"lambda0                 = {lam0*mm:.3f} mm",
    "-" * 64,
    "Patch",
    f"  W                     = {W*mm:.3f} mm",
    f"  eps_reff (patch)      = {ereff_patch:.4f}",
    f"  delta L               = {dL*mm:.4f} mm",
    f"  L_eff                 = {L_eff*mm:.3f} mm",
    f"  L                     = {L*mm:.3f} mm",
    f"  lambda_g in patch     = {lam_g_patch*mm:.3f} mm",
    "-" * 64,
    "Edge input resistance (transmission-line model)",
    f"  G1 (integral)         = {G1*1e3:.4f} mS",
    f"  G1 (W^2/90lam0^2)     = {G1_approx*1e3:.4f} mS",
    f"  G12                   = {G12*1e3:.4f} mS",
    f"  Rin edge, G1 only     = {R_in_edge_selfonly:.1f} ohm",
    f"  Rin edge, G1 + G12    = {R_in_edge:.1f} ohm",
    f"  |Gamma| vs 50 ohm     = {abs(gamma_edge):.4f}",
    f"  S11 (unmatched)       = {s11_edge_db:.2f} dB",
    f"  VSWR (unmatched)      = {vswr_edge:.2f}",
    "-" * 64,
    f"50 ohm feed line ({branch})",
    f"  W/h                   = {w_h:.4f}",
    f"  W_feed                = {W_feed*mm:.3f} mm",
    f"  eps_reff (feed)       = {ereff_feed:.4f}",
    f"  lambda_g in feed      = {lam_g_feed*mm:.3f} mm",
    f"  lambda_g/4 in feed    = {lam_g_feed/4*mm:.3f} mm",
    f"  Z0 check (analysis)   = {Z0_check:.3f} ohm",
    "-" * 64,
    "scikit-rf MLine check of the feed (t = 0, lossless)",
]
for label, d in skrf_out.items():
    lines.append(f"  {label:20s}: Z0 = {d['Z0_ohm']:.3f} ohm, eps_reff = {d['eps_reff']:.4f}, "
                 f"lambda_g = {d['lambda_g_mm']:.3f} mm")
lines.append("=" * 64)
print("\n".join(lines))

results = {
    "inputs": {"f0_Hz": F0, "eps_r": EPS_R, "h_mm": H * mm, "Z0_feed_ohm": Z0_FEED},
    "lambda0_mm": lam0 * mm,
    "patch": {
        "W_mm": W * mm, "eps_reff": ereff_patch, "delta_L_mm": dL * mm,
        "L_eff_mm": L_eff * mm, "L_mm": L * mm, "lambda_g_patch_mm": lam_g_patch * mm,
    },
    "edge_input": {
        "G1_S": G1, "G1_approx_S": G1_approx, "G12_S": G12,
        "Rin_edge_G1_only_ohm": R_in_edge_selfonly, "Rin_edge_ohm": R_in_edge,
        "gamma_mag": abs(gamma_edge), "S11_dB": s11_edge_db, "VSWR": vswr_edge,
    },
    "feed": {
        "W_over_h": w_h, "W_feed_mm": W_feed * mm, "eps_reff": ereff_feed,
        "lambda_g_mm": lam_g_feed * mm, "quarter_wave_mm": lam_g_feed / 4 * mm,
        "Z0_check_ohm": Z0_check, "synthesis_branch": branch,
    },
    "skrf_feed_check": skrf_out,
}
out = Path(__file__).parent / "results" / "stage1_design.json"
out.parent.mkdir(exist_ok=True)
out.write_text(json.dumps(results, indent=2))
print(f"Saved {out.relative_to(Path(__file__).parent)}")
