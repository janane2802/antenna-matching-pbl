"""Stage 5: full-wave (openEMS) check of the single-shunt-stub matching.

Geometry: the tuned patch from Stage 2 (W = 49.376 mm, L = 40.131 mm) on the same substrate, but
with a longer 50 ohm feed (62 mm) so that every stub position fits between the port and the patch.

Runs:
  baseline : no stub. Zin de-embedded to the patch edge, compared with Stage 2, and used as the
             antenna for the MLine (Stage 4 method) prediction of every stub geometry.
  stubs    : Stage 3 solutions 1 and 2, open and short, each at nominal and with the stub length
             and the stub position changed by +/-1 mm one at a time (5 runs per design).

Stub conventions (an assumption; see the flags):
  * d is from the patch edge to the CENTRE LINE of the stub (the junction centre).
  * l is measured from the EDGE of the feed line (x = W_feed/2) to the open or shorted end.
  * The short is an ideal PEC wall across the stub's full width at its end (no via inductance).
  * S11 is de-embedded to the junction centre, the same plane as in Stage 4.

Outputs: results/stage5_touchstone/*.s1p, results/stage5_*.png, stage5_comparison.csv/.md,
         stage5_results.json, stage5_log.txt
Usage:   python stage5_stub_fullwave.py [--only NAME ...] [--rerun]   (finished runs are cached)
"""

import argparse
import csv
import json
import os
import shutil
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import skrf as rf
from skrf.media import MLine

from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0, EPS0

ROOT = Path(__file__).parent
RES = ROOT / "results"
TS = RES / "stage5_touchstone"
SIMROOT = ROOT / "sim" / "stage5"
s1 = json.loads((RES / "stage1_design.json").read_text())
s2 = json.loads((RES / "stage2_tuned_summary.json").read_text())
s3 = json.loads((RES / "stage3_matching.json").read_text())["sim"]

F0 = 2.4e9
FC = 1.0e9
EPS_R = s1["inputs"]["eps_r"]
H = s1["inputs"]["h_mm"]
W = s2["W_mm"]
L = s2["L_mm"]                     # tuned length (40.131 mm)
WF = 4.84                          # feed / stub width, mm (as in Stage 4)
TAN_D = 0.0009
FEED_LEN = 62.0                    # board edge -> patch edge (port 25 mm + room for d <= 29.7 mm)
PORT_LEN = 25.0                    # MSL port section at the board edge (same as Stage 2)
MARGIN_X, MARGIN_TOP, AIR = 20.0, 20.0, 40.0
FREQ = np.linspace(F0 - FC, F0 + FC, 1001)
i0 = int(np.argmin(np.abs(FREQ - F0)))

# ---------------- Run list ----------------
RUNS = {"baseline": {"stub": None}}
for k, s in enumerate(s3["shunt_stub"], 1):
    for kind in ("open", "short"):
        for tag, dd, dl in (("nom", 0, 0), ("l-1", 0, -1), ("l+1", 0, 1), ("d-1", -1, 0), ("d+1", 1, 0)):
            RUNS[f"stub{k}_{kind}_{tag}"] = {"stub": kind, "design": f"Stub {k} {kind}", "tag": tag,
                                             "d": s["d_mm"] + dd, "l": s[f"{kind}_l_mm"] + dl,
                                             "dd": dd, "dl": dl}


def simulate(name, cfg):
    """Build and run one openEMS model. Returns (f, S11 at the reference plane) and writes .s1p."""
    sim_path = SIMROOT / name
    sub_x = (-W / 2 - MARGIN_X, W / 2 + MARGIN_X)
    sub_y = (-L / 2 - FEED_LEN, L / 2 + MARGIN_TOP)
    y_edge = -L / 2

    FDTD = openEMS(NrTS=100000, EndCriteria=1e-4)
    FDTD.SetGaussExcite(F0, FC)
    FDTD.SetBoundaryCond(["PML_8"] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh_res = C0 / (F0 + FC) / 1e-3 / np.sqrt(EPS_R) / 20
    edge_res = 0.5

    pec = CSX.AddMetal("pec")
    pec.AddBox([-W / 2, -L / 2, H], [W / 2, L / 2, H], priority=10)                       # patch
    pec.AddBox([-WF / 2, sub_y[0] + PORT_LEN, H], [WF / 2, y_edge, H], priority=10)       # feed beyond port
    if cfg["stub"]:
        yj = y_edge - cfg["d"]
        x_end = WF / 2 + cfg["l"]
        pec.AddBox([WF / 2, yj - WF / 2, H], [x_end, yj + WF / 2, H], priority=10)        # stub
        if cfg["stub"] == "short":
            pec.AddBox([x_end, yj - WF / 2, 0], [x_end, yj + WF / 2, H], priority=10)     # shorting wall
            mesh.AddLine("x", x_end)
    FDTD.AddEdges2Grid(dirs="xy", properties=pec, metal_edge_res=edge_res)
    mesh.AddLine("y", [sub_y[0], sub_y[0] + PORT_LEN])                                    # port section ends

    kappa = 2 * np.pi * F0 * EPS0 * EPS_R * TAN_D
    sub = CSX.AddMaterial("rt5880", epsilon=EPS_R, kappa=kappa)
    sub.AddBox([sub_x[0], sub_y[0], 0], [sub_x[1], sub_y[1], H], priority=0)
    gnd = CSX.AddMetal("gnd")
    gnd.AddBox([sub_x[0], sub_y[0], 0], [sub_x[1], sub_y[1], 0], priority=10)
    FDTD.AddEdges2Grid(dirs="xy", properties=gnd)

    mesh.AddLine("z", np.linspace(0, H, 5))
    mesh.AddLine("x", [sub_x[0] - AIR, sub_x[1] + AIR])
    mesh.AddLine("y", [sub_y[0] - AIR, sub_y[1] + AIR])
    mesh.AddLine("z", [-AIR, H + AIR * 1.5])
    mesh.SmoothMeshLines("all", mesh_res, 1.4)

    port = FDTD.AddMSLPort(1, pec, [-WF / 2, sub_y[0], H], [WF / 2, sub_y[0] + PORT_LEN, 0], "y", "z",
                           excite=-1, FeedShift=3.0, Feed_R=50, priority=10)
    ncell = np.prod([len(mesh.GetLines(a)) for a in "xyz"])

    if sim_path.exists():
        shutil.rmtree(sim_path)
    os.makedirs(sim_path)
    FDTD.Run(str(sim_path), cleanup=True, verbose=0)

    # Reference plane: patch edge (baseline) or the stub junction centre
    y_ref = y_edge if not cfg["stub"] else y_edge - cfg["d"]
    port.CalcPort(str(sim_path), FREQ)
    z0_line = complex(port.Z_ref[i0])
    port.CalcPort(str(sim_path), FREQ, ref_impedance=50, ref_plane_shift=y_ref - sub_y[0])
    s11 = port.uf_ref / port.uf_inc
    ntw = rf.Network(frequency=rf.Frequency.from_f(FREQ, unit="Hz"), s=s11.reshape(-1, 1, 1), z0=50, name=name)
    ntw.write_touchstone(str(TS / name))
    meta = {"cells": int(ncell), "Z0_line_2p4": [z0_line.real, z0_line.imag]}
    (TS / f"{name}.json").write_text(json.dumps(meta))
    shutil.rmtree(sim_path, ignore_errors=True)
    return ntw


# ---------------- MLine prediction (Stage 4 method) ----------------
def mline_pred(ant, cfg):
    m = MLine(frequency=ant.frequency, w=WF * 1e-3, h=H * 1e-3, t=None, ep_r=EPS_R, tand=TAN_D, rho=0,
              model="hammerstadjensen", disp="kirschningjansen", z0_port=50)
    l, d = cfg["l"] * 1e-3, cfg["d"] * 1e-3
    stub = m.shunt_delay_open(l, "m") if cfg["stub"] == "open" else m.shunt_delay_short(l, "m")
    return stub ** m.line(d, "m") ** ant


def bandwidth(f, s_db, lim=-10.0):
    below = s_db < lim
    k = i0 if below[i0] else int(np.argmin(np.where(np.abs(f - F0) < 150e6, s_db, 0)))
    if not below[k]:
        return None
    lo = hi = k
    while lo > 0 and below[lo - 1]:
        lo -= 1
    while hi < len(f) - 1 and below[hi + 1]:
        hi += 1
    x = lambda a, b: f[a] + (lim - s_db[a]) * (f[b] - f[a]) / (s_db[b] - s_db[a])
    return {"fL": x(lo - 1, lo), "fH": x(hi, hi + 1), "BW_Hz": x(hi, hi + 1) - x(lo - 1, lo),
            "contains_f0": bool(below[i0])}


def summarize(G, f):
    s_db = 20 * np.log10(np.abs(G))
    win = np.abs(f - F0) < 150e6
    imin = int(np.argmin(np.where(win, s_db, 0)))
    return {"S11_2p4_dB": s_db[i0], "f_min_Hz": f[imin], "S11_min_dB": s_db[imin], "bw": bandwidth(f, s_db)}


# ---------------- Main ----------------
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--rerun", action="store_true")
    args = ap.parse_args()
    TS.mkdir(parents=True, exist_ok=True)
    todo = args.only or list(RUNS)
    for n, name in enumerate(todo, 1):
        f_ts = TS / f"{name}.s1p"
        if f_ts.exists() and not args.rerun:
            print(f"[{n}/{len(todo)}] {name}: cached")
            continue
        print(f"[{n}/{len(todo)}] {name}: running ...", flush=True)
        simulate(name, RUNS[name])
        print(f"[{n}/{len(todo)}] {name}: done", flush=True)

    if not all((TS / f"{k}.s1p").exists() for k in RUNS):
        print("Not all runs are finished; skipping the analysis.")
        raise SystemExit(0)

    log = []
    out = lambda s="": (print(s), log.append(s))
    flags = []
    nets = {k: rf.Network(str(TS / f"{k}.s1p")) for k in RUNS}
    meta = {k: json.loads((TS / f"{k}.json").read_text()) for k in RUNS}
    base = nets["baseline"]
    z_b = base.z[i0, 0, 0]
    s2_z = complex(*s2["at_f0"]["Zin_ohm"])
    out("=" * 92)
    out("STAGE 5: full-wave stub check (openEMS) vs MLine prediction (Stage 4 method)")
    out("=" * 92)
    out(f"Board: feed {FEED_LEN} mm (Stage 2: 25 mm), patch {W:.3f} x {L:.3f} mm, cells per run "
        f"{min(m['cells'] for m in meta.values())/1e3:.0f}-{max(m['cells'] for m in meta.values())/1e3:.0f} k")
    out(f"Baseline patch-edge Zin(2.4 GHz) = {z_b.real:.1f} {z_b.imag:+.1f}j ohm "
        f"(Stage 2 tuned: {s2_z.real:.1f} {s2_z.imag:+.1f}j ohm)")
    zb = base.z[:, 0, 0]
    ipk = int(np.argmax(zb.real))
    out(f"Baseline Re(Zin) peak {zb.real[ipk]:.1f} ohm at {base.f[ipk]/1e9:.4f} GHz "
        f"(Stage 2 tuned: {s2['ReZin_peak']['R_ohm']:.1f} ohm at {s2['ReZin_peak']['f_Hz']/1e9:.4f} GHz)")
    if abs(z_b - s2_z) > 15:
        flags.append(f"Baseline Zin at 2.4 GHz differs from Stage 2 by {abs(z_b - s2_z):.1f} ohm "
                     "(longer feed / larger ground plane / different mesh).")
    out(f"Feed-line Z0 from the port at 2.4 GHz: {meta['baseline']['Z0_line_2p4'][0]:.2f} "
        f"{meta['baseline']['Z0_line_2p4'][1]:+.2f}j ohm")
    out("")
    hdr = (f"{'Run':20s} {'d mm':>7s} {'l mm':>7s} | {'FW S11@2.4':>10s} {'FW fmin GHz':>11s} {'FW min dB':>9s} "
           f"{'FW BW MHz':>9s} | {'ML S11@2.4':>10s} {'ML fmin GHz':>11s} {'ML BW MHz':>9s}")
    out(hdr)
    out("-" * len(hdr))
    rows = []
    for name, cfg in RUNS.items():
        if not cfg["stub"]:
            continue
        fw = summarize(nets[name].s[:, 0, 0], nets[name].f)
        ml = summarize(mline_pred(base, cfg).s[:, 0, 0], base.f)
        bwfw = fw["bw"]["BW_Hz"] / 1e6 if fw["bw"] else float("nan")
        bwml = ml["bw"]["BW_Hz"] / 1e6 if ml["bw"] else float("nan")
        out(f"{name:20s} {cfg['d']:7.3f} {cfg['l']:7.3f} | {fw['S11_2p4_dB']:10.2f} {fw['f_min_Hz']/1e9:11.4f} "
            f"{fw['S11_min_dB']:9.2f} {bwfw:9.2f} | {ml['S11_2p4_dB']:10.2f} {ml['f_min_Hz']/1e9:11.4f} {bwml:9.2f}")
        rows.append({"run": name, "design": cfg["design"], "variant": cfg["tag"], "d_mm": round(cfg["d"], 3),
                     "l_mm": round(cfg["l"], 3),
                     "FW S11 @2.4 GHz (dB)": round(fw["S11_2p4_dB"], 2),
                     "FW f at min (GHz)": round(fw["f_min_Hz"] / 1e9, 4),
                     "FW S11 min (dB)": round(fw["S11_min_dB"], 2),
                     "FW -10 dB BW (MHz)": round(bwfw, 2) if fw["bw"] else None,
                     "FW BW contains 2.4 GHz": fw["bw"]["contains_f0"] if fw["bw"] else False,
                     "MLine S11 @2.4 GHz (dB)": round(ml["S11_2p4_dB"], 2),
                     "MLine f at min (GHz)": round(ml["f_min_Hz"] / 1e9, 4),
                     "MLine -10 dB BW (MHz)": round(bwml, 2) if ml["bw"] else None,
                     "f shift FW-MLine (MHz)": round((fw["f_min_Hz"] - ml["f_min_Hz"]) / 1e6, 1)})
        if cfg["tag"] == "nom" and fw["S11_2p4_dB"] > -10:
            flags.append(f"{cfg['design']} nominal: full-wave S11 at 2.4 GHz is {fw['S11_2p4_dB']:.1f} dB "
                         f"(> -10 dB); minimum {fw['S11_min_dB']:.1f} dB at {fw['f_min_Hz']/1e9:.4f} GHz.")

    # Best variant per design (of the 5 runs) and the full-wave trend
    out("")
    out("Per design: nominal shift and best of the 5 runs at 2.4 GHz")
    for dsg in sorted({r["design"] for r in rows}):
        rr = [r for r in rows if r["design"] == dsg]
        nom = next(r for r in rr if r["variant"] == "nom")
        best = min(rr, key=lambda r: r["FW S11 @2.4 GHz (dB)"])
        out(f"  {dsg:13s}: nominal FW min at {nom['FW f at min (GHz)']:.4f} GHz "
            f"({nom['f shift FW-MLine (MHz)']:+.1f} MHz vs MLine), "
            f"best at 2.4 GHz = {best['variant']} ({best['FW S11 @2.4 GHz (dB)']:.2f} dB)")
        if best["variant"] != "nom" and best["FW S11 @2.4 GHz (dB)"] < nom["FW S11 @2.4 GHz (dB)"] - 3:
            flags.append(f"{dsg}: the {best['variant']} variant beats nominal at 2.4 GHz by "
                         f"{nom['FW S11 @2.4 GHz (dB)'] - best['FW S11 @2.4 GHz (dB)']:.1f} dB in full-wave "
                         "(junction/end effects not in the MLine model).")

    # ---------------- Plots ----------------
    INK, MUTED, GRAY = "#0b0b0b", "#52514e", "#8a8984"
    COL = {"Stub 1 open": "#1baf7a", "Stub 1 short": "#eda100", "Stub 2 open": "#e87ba4", "Stub 2 short": "#008300"}
    plt.rcParams.update({"axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "grid.color": "#d8d7d2", "font.size": 10})
    fz = (base.f > 2.2e9) & (base.f < 2.6e9)
    fg = base.f[fz] / 1e9
    designs = list(COL)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True, tight_layout=True)
    for ax, dsg in zip(axes.flat, designs):
        k, kind = dsg.split()[1], dsg.split()[2]
        nm = f"stub{k}_{kind}_nom"
        G_fw = nets[nm].s[:, 0, 0]
        G_ml = mline_pred(base, RUNS[nm]).s[:, 0, 0]
        ax.plot(fg, 20 * np.log10(np.abs(base.s[:, 0, 0]))[fz], color=GRAY, lw=1.4, ls=(0, (1, 1.5)),
                label="No stub (baseline)")
        ax.plot(fg, 20 * np.log10(np.abs(G_ml))[fz], color=COL[dsg], lw=1.6, ls="--", label="MLine prediction")
        ax.plot(fg, 20 * np.log10(np.abs(G_fw))[fz], color=COL[dsg], lw=2.2, label="openEMS full-wave")
        ax.axvline(2.4, color=MUTED, lw=.8, ls="--")
        ax.axhline(-10, color=MUTED, lw=.8, ls=":")
        ax.set_title(f"{dsg}: d = {RUNS[nm]['d']:.2f} mm, l = {RUNS[nm]['l']:.2f} mm", color=INK)
        ax.grid(alpha=.6, lw=.6)
        ax.set_ylim(-40, 1)
        ax.set_xmargin(0)
        ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    for ax in axes[1]:
        ax.set_xlabel("Frequency (GHz)")
    for ax in axes[:, 0]:
        ax.set_ylabel("|S11| (dB)")
    fig.suptitle("Stage 5: nominal stubs, full-wave vs MLine (same baseline antenna)", color=INK)
    fig.savefig(RES / "stage5_s11_nominal.png", dpi=150)
    plt.close(fig)

    VAR = [("nom", INK, "-"), ("l-1", "#86b6ef", "--"), ("l+1", "#1c5cab", "--"),
           ("d-1", "#f0a58a", "-."), ("d+1", "#b8461d", "-.")]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True, tight_layout=True)
    for ax, dsg in zip(axes.flat, designs):
        k, kind = dsg.split()[1], dsg.split()[2]
        for tag, col, ls in VAR:
            G = nets[f"stub{k}_{kind}_{tag}"].s[:, 0, 0]
            lab = {"nom": "nominal", "l-1": "l − 1 mm", "l+1": "l + 1 mm", "d-1": "d − 1 mm", "d+1": "d + 1 mm"}[tag]
            ax.plot(fg, 20 * np.log10(np.abs(G))[fz], color=col, lw=2 if tag == "nom" else 1.5, ls=ls,
                    label=f"{lab}: {20*np.log10(abs(G[i0])):.1f} dB @2.4")
        ax.axvline(2.4, color=MUTED, lw=.8, ls="--")
        ax.axhline(-10, color=MUTED, lw=.8, ls=":")
        ax.set_title(f"{dsg} (openEMS)", color=INK)
        ax.grid(alpha=.6, lw=.6)
        ax.set_ylim(-40, 1)
        ax.set_xmargin(0)
        ax.legend(frameon=False, fontsize=8, loc="lower left")
    for ax in axes[1]:
        ax.set_xlabel("Frequency (GHz)")
    for ax in axes[:, 0]:
        ax.set_ylabel("|S11| (dB)")
    fig.suptitle("Stage 5: ±1 mm length / position sweep, full-wave", color=INK)
    fig.savefig(RES / "stage5_s11_sweeps.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True, tight_layout=True)
    dx = np.linspace(-1, 1, 41)
    for ax, key in zip(axes, ("l", "d")):
        for dsg in designs:
            k, kind = dsg.split()[1], dsg.split()[2]
            cfg0 = RUNS[f"stub{k}_{kind}_nom"]
            ml = [20 * np.log10(abs(mline_pred(base, {**cfg0, key: cfg0[key] + x}).s[i0, 0, 0])) for x in dx]
            ax.plot(dx, ml, color=COL[dsg], lw=1.4, ls="--")
            tags = ("l-1", "nom", "l+1") if key == "l" else ("d-1", "nom", "d+1")
            fw = [20 * np.log10(abs(nets[f"stub{k}_{kind}_{t}"].s[i0, 0, 0])) for t in tags]
            ax.plot([-1, 0, 1], fw, "o-", color=COL[dsg], lw=2, ms=7, mec="white", mew=1.5, label=dsg)
        ax.axhline(-10, color=MUTED, lw=.8, ls=":")
        ax.axvline(0, color=MUTED, lw=.8, ls="--")
        ax.set(xlabel=f"Stub {'length' if key == 'l' else 'position d'} change (mm)",
               title=f"S11 at 2.4 GHz vs {'length' if key == 'l' else 'position'}: "
                     "dots = openEMS, dashed = MLine", ylim=(-45, 0))
        ax.grid(alpha=.6, lw=.6)
        ax.legend(frameon=False, fontsize=8.5)
    axes[0].set_ylabel("|S11| at 2.4 GHz (dB)")
    fig.savefig(RES / "stage5_sweep_2p4.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 6.2), tight_layout=True)
    for ax, kinds in zip(axes, (("Stub 1 open", "Stub 1 short"), ("Stub 2 open", "Stub 2 short"))):
        rf.plotting.smith(ax=ax, draw_labels=True, ref_imm=50)
        for dsg in kinds:
            k, kind = dsg.split()[1], dsg.split()[2]
            G = nets[f"stub{k}_{kind}_nom"].s[:, 0, 0]
            ax.plot(G[fz].real, G[fz].imag, color=COL[dsg], lw=2, ls="-" if kind == "open" else "--", label=dsg)
            ax.plot(G[i0].real, G[i0].imag, "o", color=COL[dsg], ms=8, mec="white", mew=1.5)
        ax.set_title("Full-wave nominal, 2.2-2.6 GHz, markers at 2.4 GHz", color=INK)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=9)
    fig.savefig(RES / "stage5_smith.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---------------- Table / save ----------------
    cols = list(rows[0].keys())
    with open(RES / "stage5_comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    mdc = ["design", "variant", "d_mm", "l_mm", "FW S11 @2.4 GHz (dB)", "FW f at min (GHz)", "FW S11 min (dB)",
           "FW -10 dB BW (MHz)", "MLine S11 @2.4 GHz (dB)", "MLine f at min (GHz)", "f shift FW-MLine (MHz)"]
    md = ["| " + " | ".join(mdc) + " |", "|" + "|".join(["---"] * len(mdc)) + "|"]
    md += ["| " + " | ".join("—" if r[c] is None else str(r[c]) for c in mdc) + " |" for r in rows]
    md += ["", "FW = openEMS full-wave. MLine = Stage 4 method applied to this stage's baseline (no-stub) "
           "antenna, so both use the same board. S11 is referenced to 50 ohm at the stub junction centre. "
           "d: patch edge to stub centre line; l: feed-line edge to stub end. "
           "FW BW is the -10 dB band around the minimum nearest 2.4 GHz (see the CSV column "
           "'FW BW contains 2.4 GHz')."]
    (RES / "stage5_comparison.md").write_text("\n".join(md) + "\n")
    out("")
    out("Flags")
    out("\n".join("  - " + f for f in flags) if flags else "  none")
    (RES / "stage5_results.json").write_text(json.dumps(
        {"baseline_Zin_2p4": [z_b.real, z_b.imag], "rows": rows, "flags": flags}, indent=2, default=float))
    (RES / "stage5_log.txt").write_text("\n".join(log) + "\n")
    out("Saved results/stage5_{s11_nominal,s11_sweeps,sweep_2p4,smith}.png, stage5_comparison.csv/.md, "
        "stage5_results.json, stage5_log.txt, stage5_touchstone/")
