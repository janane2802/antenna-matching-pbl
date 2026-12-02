"""Stage 2: openEMS full-wave simulation of the edge-fed patch (no inset).

Geometry comes from results/stage1_design.json. The patch is fed by a 50 ohm
microstrip line modelled as an openEMS MSL port. The port reference plane is
de-embedded to the patch's radiating edge, so Zin and S11 are those of the
bare patch edge: this is the load the Stage 3 matching networks will see.

Usage: python stage2_openems.py [--L <mm>] [--prefix <name>]
  --L       patch length in mm (default: Stage 1 L). Used for the resonance retune.
  --prefix  output-file prefix (default: stage2)

Outputs (results/, <prefix> = stage2 by default):
  stage2_patch_edge.s1p    Touchstone, 50 ohm reference, plane at the patch edge
  stage2_s11.png           S11 (dB) vs frequency
  stage2_zin.png           Re/Im Zin at the patch edge vs frequency
  stage2_summary.json      key numbers
"""

import argparse
import json
import os
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import skrf as rf

from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0, EPS0

ROOT = Path(__file__).parent
RES = ROOT / "results"
SIM_PATH = str(ROOT / "sim" / "stage2_patch")
d = json.loads((RES / "stage1_design.json").read_text())

ap = argparse.ArgumentParser()
ap.add_argument("--L", type=float, default=d["patch"]["L_mm"], help="patch length, mm")
ap.add_argument("--prefix", default="stage2")
args = ap.parse_args()
P = args.prefix

# ---------------- Geometry (mm) ----------------
f0 = d["inputs"]["f0_Hz"]
eps_r = d["inputs"]["eps_r"]
h = d["inputs"]["h_mm"]
W = d["patch"]["W_mm"]          # along x (non-resonant)
L = args.L                      # along y (resonant, feed direction)
wf = d["feed"]["W_feed_mm"]
tan_d = 0.0009                  # RT/Duroid 5880 loss tangent at 10 GHz (datasheet)

feed_len = 25.0                 # 50 ohm line from board edge to patch edge
margin_x = 20.0                 # substrate/ground margin beyond the patch (about 13h)
margin_top = 20.0
sub_x = (-W / 2 - margin_x, W / 2 + margin_x)
sub_y = (-L / 2 - feed_len, L / 2 + margin_top)
air = 40.0                      # air gap from board to the PML boundary (about lambda0/3)

# ---------------- FDTD setup ----------------
fc = 1.0e9                      # 20 dB corner frequency -> excitation 1.4 to 3.4 GHz
FDTD = openEMS(NrTS=80000, EndCriteria=1e-4)    # stop at -40 dB residual energy
FDTD.SetGaussExcite(f0, fc)
FDTD.SetBoundaryCond(["PML_8"] * 6)

CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(1e-3)

lam_min = C0 / (f0 + fc) / 1e-3                  # mm, in vacuum
mesh_res = lam_min / np.sqrt(eps_r) / 20         # lambda/20 inside the substrate
edge_res = 0.5                                   # thirds-rule resolution at metal edges

# Metal: patch + feed (PEC, zero thickness)
pec = CSX.AddMetal("pec")
pec.AddBox([-W / 2, -L / 2, h], [W / 2, L / 2, h], priority=10)
pec.AddBox([-wf / 2, sub_y[0], h], [wf / 2, -L / 2, h], priority=10)
FDTD.AddEdges2Grid(dirs="xy", properties=pec, metal_edge_res=edge_res)

# Substrate with dielectric loss (kappa = omega0 * eps0 * eps_r * tan_d)
kappa = 2 * np.pi * f0 * EPS0 * eps_r * tan_d
sub = CSX.AddMaterial("rt5880", epsilon=eps_r, kappa=kappa)
sub.AddBox([sub_x[0], sub_y[0], 0], [sub_x[1], sub_y[1], h], priority=0)

gnd = CSX.AddMetal("gnd")
gnd.AddBox([sub_x[0], sub_y[0], 0], [sub_x[1], sub_y[1], 0], priority=10)
FDTD.AddEdges2Grid(dirs="xy", properties=gnd)

mesh.AddLine("z", np.linspace(0, h, 5))          # 4 cells through the substrate
mesh.AddLine("x", [sub_x[0] - air, sub_x[1] + air])
mesh.AddLine("y", [sub_y[0] - air, sub_y[1] + air])
mesh.AddLine("z", [-air, h + air * 1.5])
mesh.SmoothMeshLines("all", mesh_res, 1.4)

# MSL port: covers the full feed line, excited near the board edge,
# terminated in 50 ohm so the reflected wave isn't re-reflected by the source.
port = FDTD.AddMSLPort(1, pec, [-wf / 2, sub_y[0], h], [wf / 2, -L / 2, 0], "y", "z",
                       excite=-1, FeedShift=3.0, Feed_R=50, priority=10)

nx, ny, nz = (len(mesh.GetLines(a)) for a in "xyz")
print(f"Mesh: {nx} x {ny} x {nz} = {nx*ny*nz/1e3:.0f} k cells, "
      f"max res {mesh_res:.2f} mm, edge res {edge_res} mm")
print(f"Port measurement plane {port.measplane_shift:.3f} mm from the board edge, "
      f"de-embedding {feed_len:.1f} mm to the patch edge")

os.makedirs(SIM_PATH, exist_ok=True)
FDTD.Run(SIM_PATH, cleanup=True)

# ---------------- Post-processing ----------------
f = np.linspace(f0 - fc, f0 + fc, 1001)
port.CalcPort(SIM_PATH, f)                       # Z_ref = extracted line impedance
ZL_line = np.array(port.Z_ref, dtype=complex)
beta = np.real(port.beta)
port.CalcPort(SIM_PATH, f, ref_impedance=50, ref_plane_shift=feed_len)
Zin = port.uf_tot / port.if_tot
s11 = port.uf_ref / port.uf_inc
s11_db = 20 * np.log10(np.abs(s11))

i0 = np.argmin(np.abs(f - f0))
imin = np.argmin(s11_db)
# Resonance by the usual definitions: Re(Zin) peak and Im(Zin) zero crossing
ipk = np.argmax(np.real(Zin))
zc = np.where(np.diff(np.sign(np.imag(Zin))) != 0)[0]
f_zc = [f[k] - np.imag(Zin[k]) * (f[k + 1] - f[k]) / (np.imag(Zin[k + 1]) - np.imag(Zin[k]))
        for k in zc]

eps_eff_sim = (beta[i0] * C0 / (2 * np.pi * f[i0])) ** 2
lam_g_sim = 2 * np.pi / beta[i0] * 1e3

print("=" * 64)
print("STAGE 2: openEMS edge-fed patch, reference plane at the patch edge")
print("=" * 64)
print(f"Patch W x L             = {W:.3f} x {L:.3f} mm (Stage 1 L = {d['patch']['L_mm']:.3f} mm)")
print(f"Feed-line check at {f[i0]/1e9:.3f} GHz: Z0 = {ZL_line[i0].real:.2f} "
      f"{ZL_line[i0].imag:+.2f}j ohm, eps_reff = {eps_eff_sim:.4f}, lambda_g = {lam_g_sim:.2f} mm")
print(f"Zin(2.400 GHz)          = {Zin[i0].real:.1f} {Zin[i0].imag:+.1f}j ohm")
print(f"S11(2.400 GHz)          = {s11_db[i0]:.2f} dB")
print(f"S11 minimum             = {s11_db[imin]:.2f} dB at {f[imin]/1e9:.4f} GHz "
      f"(Zin = {Zin[imin].real:.1f} {Zin[imin].imag:+.1f}j ohm)")
print(f"Re(Zin) peak            = {Zin[ipk].real:.1f} ohm at {f[ipk]/1e9:.4f} GHz")
print("Im(Zin) zero crossings  = " + (", ".join(f"{x/1e9:.4f} GHz" for x in f_zc) or "none"))
f_res = min(f_zc, key=lambda x: abs(x - f[ipk])) if f_zc else f[ipk]
print(f"Resonance (Im Zin = 0 nearest Re peak) = {f_res/1e9:.4f} GHz, "
      f"offset from 2.4 GHz = {(f_res-f0)/1e6:+.1f} MHz")
print(f"Shift of S11 min from design: {(f[imin]-f0)/1e6:+.1f} MHz ({(f[imin]-f0)/f0*100:+.2f} %)")
print(f"Stage 1 hand Rin = {d['edge_input']['Rin_edge_ohm']:.1f} ohm, "
      f"S11 = {d['edge_input']['S11_dB']:.2f} dB")
print("=" * 64)

# ---------------- Outputs ----------------
RES.mkdir(exist_ok=True)
ntw = rf.Network(frequency=rf.Frequency.from_f(f, unit="Hz"), s=s11.reshape(-1, 1, 1),
                 z0=50, name="patch_edge")
ntw.write_touchstone(str(RES / f"{P}_patch_edge"))

fig, ax = plt.subplots(figsize=(7, 4), tight_layout=True)
ax.plot(f / 1e9, s11_db, lw=2, label="S11 (openEMS)")
ax.axvline(f0 / 1e9, ls="--", c="gray", lw=1, label="2.4 GHz design")
ax.plot(f[imin] / 1e9, s11_db[imin], "o", c="C3",
        label=f"min {s11_db[imin]:.2f} dB @ {f[imin]/1e9:.3f} GHz")
ax.axhline(-10, ls=":", c="gray", lw=1)
ax.set(xlabel="Frequency (GHz)", ylabel="|S11| (dB)",
       title=f"Edge-fed patch, L = {L:.2f} mm, unmatched (50 Ω ref, plane at edge)")
ax.grid(alpha=.4); ax.legend(); ax.set_xmargin(0)
fig.savefig(RES / f"{P}_s11.png", dpi=150)

fig, ax = plt.subplots(figsize=(7, 4), tight_layout=True)
ax.plot(f / 1e9, Zin.real, lw=2, label="Re Zin")
ax.plot(f / 1e9, Zin.imag, lw=2, ls="--", label="Im Zin")
ax.axvline(f0 / 1e9, ls="--", c="gray", lw=1)
ax.set(xlabel="Frequency (GHz)", ylabel="Ω", title=f"Input impedance at the patch edge (L = {L:.2f} mm)")
ax.grid(alpha=.4); ax.legend(); ax.set_xmargin(0)
fig.savefig(RES / f"{P}_zin.png", dpi=150)

summary = {
    "L_mm": L, "W_mm": W, "f_res_Hz": f_res,
    "assumptions": {"conductors": "PEC, zero thickness", "tan_delta": tan_d,
                    "board_mm": [sub_x[1] - sub_x[0], sub_y[1] - sub_y[0]],
                    "feed_len_mm": feed_len, "boundary": "PML_8",
                    "mesh_cells": [nx, ny, nz], "ref_plane": "patch radiating edge",
                    "Z_ref_ohm": 50},
    "feed_line_sim": {"Z0_ohm": [ZL_line[i0].real, ZL_line[i0].imag],
                      "eps_reff": eps_eff_sim, "lambda_g_mm": lam_g_sim},
    "at_f0": {"f_Hz": f[i0], "Zin_ohm": [Zin[i0].real, Zin[i0].imag], "S11_dB": s11_db[i0]},
    "s11_min": {"f_Hz": f[imin], "S11_dB": s11_db[imin],
                "Zin_ohm": [Zin[imin].real, Zin[imin].imag]},
    "ReZin_peak": {"f_Hz": f[ipk], "R_ohm": Zin[ipk].real},
    "ImZin_zero_crossings_Hz": f_zc,
}
(RES / f"{P}_summary.json").write_text(json.dumps(summary, indent=2, default=float))
print(f"Saved results/{P}_patch_edge.s1p, {P}_s11.png, {P}_zin.png, {P}_summary.json")
