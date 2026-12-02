"""Stage 4: scikit-rf analysis of the Stage 3 matching networks on the simulated antenna.

Antenna : results/stage2_tuned_patch_edge.s1p (openEMS, 50 ohm ref, plane at the patch edge).
Designs : from results/stage3_matching.json (load "sim"):
          L-network solutions 1 and 2 (lumped components),
          single shunt stub, solutions 1 and 2, each open and short.
Lines   : scikit-rf MLine, W = 4.84 mm, eps_r = 2.2, h = 1.57 mm, tan_d = 0.0009,
          Hammerstad-Jensen with Kirschning-Jansen dispersion; zero-thickness lossless
          conductors (same as the openEMS model). T-junction and open-end effects are NOT
          modelled here (checked full-wave in Stage 5).

Topology (port 1 = 50 ohm source, last = antenna):
  L-network : series element -> shunt element (across the patch edge) -> antenna
  Stub      : shunt stub at the junction -> line of length d -> antenna

Metrics : S11 (dB), VSWR, accepted power 1-|G|^2, mismatch loss, power delivered to the
          antenna (accounts for loss inside the matching network), -10 dB bandwidth
          (on the Touchstone grid and on a 0.1 MHz cubic-interpolated grid as a resolution check).
Sweeps  : L-net component Q (inductor ideal/60/30, capacitor ideal/100) and +/-5 %, +/-10 %
          tolerance; stub length and position +/-1 mm.

Outputs : results/stage4_*.png, stage4_comparison.csv/.md, stage4_results.json, stage4_log.txt
"""

import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import skrf as rf
from skrf.media import MLine, DefinedGammaZ0
from skrf.constants import c as C0

ROOT = Path(__file__).parent
RES = ROOT / "results"
s1 = json.loads((RES / "stage1_design.json").read_text())
s3 = json.loads((RES / "stage3_matching.json").read_text())["sim"]

F0 = 2.4e9
Z0 = 50.0
W_LINE, H, EPS_R, TAN_D = 4.84e-3, 1.57e-3, 2.2, 0.0009
LAM_G_DESIGN = s1["feed"]["lambda_g_mm"]
UNIT = {"nH": 1e-9, "pF": 1e-12}
FLAGS = []

ant = rf.Network(str(RES / "stage2_tuned_patch_edge.s1p"))
df_native = ant.f[1] - ant.f[0]
i0 = int(np.argmin(np.abs(ant.f - F0)))
assert abs(ant.f[i0] - F0) < 1


def media(freq):
    return MLine(frequency=freq, w=W_LINE, h=H, t=None, ep_r=EPS_R, tand=TAN_D, rho=0,
                 model="hammerstadjensen", disp="kirschningjansen", z0_port=Z0)


# ---------------- Building blocks ----------------
def series_el(m, part, val, Q=None):
    if part == "L":
        return m.inductor_q(val, F0, Q) if Q else m.inductor(val)
    return m.capacitor_q(val, F0, Q) if Q else m.capacitor(val)


def shunt_el(m, part, val, Q=None):
    return m.shunt(series_el(m, part, val, Q) ** m.short())


def lnet_2port(m, sol, k_sh=1.0, k_se=1.0, QL=None, QC=None):
    sp, sv, su = sol["shunt"]
    tp, tv, tu = sol["series"]
    q = lambda p: QL if p == "L" else QC
    return series_el(m, tp, tv * UNIT[tu] * k_se, q(tp)) ** shunt_el(m, sp, sv * UNIT[su] * k_sh, q(sp))


def stub_2port(m, d_mm, l_mm, kind):
    stub = m.shunt_delay_open(l_mm * 1e-3, "m") if kind == "open" else m.shunt_delay_short(l_mm * 1e-3, "m")
    return stub ** m.line(d_mm * 1e-3, "m")


# ---------------- Metrics ----------------
def gamma(ntw):
    return ntw.s[:, 0, 0]


def delivered(M, a):
    """Fraction of incident power delivered into the antenna through 2-port M."""
    GL = a.s[:, 0, 0]
    return np.abs(M.s[:, 1, 0]) ** 2 * (1 - np.abs(GL) ** 2) / np.abs(1 - M.s[:, 1, 1] * GL) ** 2


def bandwidth(f, s_db, f0=F0, lim=-10.0):
    """Contiguous -10 dB band containing f0 (or around the nearest minimum within 100 MHz).
    Band edges are found by linear interpolation of S11(dB) between grid points."""
    below = s_db < lim
    k = int(np.argmin(np.abs(f - f0)))
    note = ""
    if not below[k]:
        win = np.where(np.abs(f - f0) < 100e6)[0]
        k = win[np.argmin(s_db[win])]
        if not below[k]:
            return None
        note = "band does not contain 2.4 GHz"
    lo, hi = k, k
    while lo > 0 and below[lo - 1]:
        lo -= 1
    while hi < len(f) - 1 and below[hi + 1]:
        hi += 1
    if lo == 0 or hi == len(f) - 1:
        note += " band hits the edge of the frequency grid"
    x = lambda a, b: f[a] + (lim - s_db[a]) * (f[b] - f[a]) / (s_db[b] - s_db[a])
    fL = x(lo - 1, lo) if lo > 0 else f[lo]
    fH = x(hi, hi + 1) if hi < len(f) - 1 else f[hi]
    return {"fL": fL, "fH": fH, "BW_Hz": fH - fL, "points": hi - lo + 1, "note": note.strip()}


def metrics(G, f, idx):
    g = abs(G[idx])
    return {"S11_dB": 20 * np.log10(g), "gamma": g, "VSWR": (1 + g) / (1 - g),
            "accepted": 1 - g**2, "mismatch_loss_dB": abs(-10 * np.log10(1 - g**2))}


# ---------------- Design list ----------------
LN = s3["L_network"]
ST = s3["shunt_stub"]
COL = {"L-net 1": "#2a78d6", "L-net 2": "#eb6834", "Stub 1 open": "#1baf7a",
       "Stub 1 short": "#eda100", "Stub 2 open": "#e87ba4", "Stub 2 short": "#008300"}
GRAY, INK, MUTED = "#8a8984", "#0b0b0b", "#52514e"

designs = {}
for k, s in enumerate(LN, 1):
    designs[f"L-net {k}"] = {"kind": "lnet", "sol": s,
                             "desc": f"{s['series'][0]} {s['series'][1]:.3f} {s['series'][2]} series, "
                                     f"{s['shunt'][0]} {s['shunt'][1]:.3f} {s['shunt'][2]} shunt"}
for k, s in enumerate(ST, 1):
    for kind in ("open", "short"):
        designs[f"Stub {k} {kind}"] = {"kind": "stub", "d": s["d_mm"], "l": s[f"{kind}_l_mm"],
                                       "stub": kind,
                                       "desc": f"d = {s['d_mm']:.3f} mm, {kind} l = {s[f'{kind}_l_mm']:.3f} mm"}


def build(name, m, **kw):
    D = designs[name]
    if D["kind"] == "lnet":
        return lnet_2port(m, D["sol"], **kw)
    return stub_2port(m, D["d"] + kw.get("dd", 0), D["l"] + kw.get("dl", 0), D["stub"])


log_lines = []


def out(s=""):
    print(s)
    log_lines.append(s)


# ---------------- Line model check ----------------
m_full = media(ant.frequency)
beta0 = m_full.beta[i0]
eps_eff0 = (beta0 / (2 * np.pi * F0 / C0)) ** 2
lam_g_ml = 2 * np.pi / beta0 * 1e3
out("=" * 78)
out("STAGE 4: scikit-rf analysis on the openEMS antenna (tuned, L = 40.131 mm)")
out("=" * 78)
out(f"Touchstone grid: {ant.f[0]/1e9:.3f}-{ant.f[-1]/1e9:.3f} GHz, {len(ant.f)} pts, step {df_native/1e6:.1f} MHz")
out(f"Antenna at 2.4 GHz: Zin = {ant.z[i0,0,0].real:.2f} {ant.z[i0,0,0].imag:+.2f}j ohm")
out(f"MLine at 2.4 GHz: Z0 = {m_full.z0_characteristic[i0].real:.3f} {m_full.z0_characteristic[i0].imag:+.3f}j ohm, "
    f"eps_eff = {eps_eff0:.4f}, lambda_g = {lam_g_ml:.3f} mm, "
    f"loss = {m_full.alpha[i0]*8.686:.3f} dB/m")
out(f"Design lambda_g (Stage 1 hand) = {LAM_G_DESIGN:.3f} mm -> MLine is "
    f"{(lam_g_ml/LAM_G_DESIGN-1)*100:+.2f} % (stub lines electrically longer than designed)")
if abs(lam_g_ml / LAM_G_DESIGN - 1) > 0.003:
    FLAGS.append(f"MLine lambda_g at 2.4 GHz is {lam_g_ml:.2f} mm vs {LAM_G_DESIGN:.2f} mm used for the "
                 f"stub design ({(lam_g_ml/LAM_G_DESIGN-1)*100:+.2f} %); stub designs are slightly detuned.")

# Topology check: with an ideal line of the design lambda_g the stubs must give Gamma = 0
ant0 = ant[i0:i0 + 1]
beta_d = 2 * np.pi / (LAM_G_DESIGN * 1e-3)
ideal = DefinedGammaZ0(frequency=ant0.frequency, z0=Z0, gamma=1j * beta_d)
out("Topology check (ideal line, design lambda_g; ideal L/C): |S11| at 2.4 GHz should be ~ 0")
for name in designs:
    mm = ideal if designs[name]["kind"] == "stub" else media(ant0.frequency)
    g = abs(gamma(build(name, mm) ** ant0)[0])
    out(f"  {name:13s}: |S11| = {g:.2e}")
    if g > 1e-3:
        FLAGS.append(f"Topology check failed for {name}: |S11| = {g:.3g}")

# ---------------- Main analysis (native grid and a 0.1 MHz resolution check) ----------------
fine_freq = rf.Frequency(2.2, 2.6, 4001, "GHz")
ant_fine = ant.interpolate(fine_freq, kind="cubic")
m_fine = media(fine_freq)
i0f = int(np.argmin(np.abs(fine_freq.f - F0)))

nets, rows, results = {}, [], {}
G_unm = gamma(ant)
for name in ["Unmatched"] + list(designs):
    if name == "Unmatched":
        G, Gf, deliv = G_unm, gamma(ant_fine), 1 - np.abs(G_unm) ** 2
    else:
        M = build(name, m_full)
        G = gamma(M ** ant)
        Gf = gamma(build(name, m_fine) ** ant_fine)
        deliv = delivered(M, ant)
    nets[name] = G
    met = metrics(G, ant.f, i0)
    s_db = 20 * np.log10(np.abs(G))
    bw = bandwidth(ant.f, s_db)
    bwf = bandwidth(fine_freq.f, 20 * np.log10(np.abs(Gf)))
    imin = int(np.argmin(np.where(np.abs(ant.f - F0) < 200e6, s_db, 0)))
    results[name] = {**met, "delivered": float(deliv[i0]), "f_min_Hz": ant.f[imin],
                     "S11_min_dB": s_db[imin], "bw": bw, "bw_fine": bwf}

out("")
out("Performance at 2.4 GHz (nominal, ideal L/C, MLine stubs)")
out(f"{'Design':14s} {'S11 dB':>8s} {'|G|':>7s} {'VSWR':>6s} {'Pacc %':>7s} {'ML dB':>6s} {'Pdel %':>7s} "
    f"{'S11min dB @ GHz':>18s} {'BW MHz (grid)':>14s} {'BW MHz (0.1MHz)':>15s}")
for name, r in results.items():
    bw = f"{r['bw']['BW_Hz']/1e6:.2f}" if r["bw"] else "none"
    bwf = f"{r['bw_fine']['BW_Hz']/1e6:.2f}" if r["bw_fine"] else "none"
    out(f"{name:14s} {r['S11_dB']:8.2f} {r['gamma']:7.4f} {r['VSWR']:6.2f} {r['accepted']*100:7.2f} "
        f"{r['mismatch_loss_dB']:6.3f} {r['delivered']*100:7.2f} "
        f"{r['S11_min_dB']:8.2f} @ {r['f_min_Hz']/1e9:.4f} {bw:>14s} {bwf:>15s}")
    if name != "Unmatched":
        if r["gamma"] > 0.1:
            FLAGS.append(f"{name}: |Gamma| at 2.4 GHz = {r['gamma']:.3f} ({r['S11_dB']:.1f} dB), not ~0; "
                         f"S11 minimum sits at {r['f_min_Hz']/1e9:.4f} GHz.")
        if r["bw"] and r["bw_fine"]:
            d = abs(r["bw"]["BW_Hz"] - r["bw_fine"]["BW_Hz"])
            if d > 0.5e6 or r["bw"]["points"] < 10:
                FLAGS.append(f"{name}: -10 dB BW depends on resolution: {r['bw']['BW_Hz']/1e6:.2f} MHz on the "
                             f"{df_native/1e6:.0f} MHz grid ({r['bw']['points']} pts) vs "
                             f"{r['bw_fine']['BW_Hz']/1e6:.2f} MHz at 0.1 MHz.")
        for key in ("bw", "bw_fine"):
            if r[key] and r[key]["note"]:
                FLAGS.append(f"{name} ({key}): {r[key]['note']}")

# ---------------- L-network: finite Q ----------------
Q_CASES = [("ideal", None, None), ("QL=60", 60, None), ("QL=30", 30, None), ("QC=100", None, 100),
           ("QL=60, QC=100", 60, 100), ("QL=30, QC=100", 30, 100)]
q_res = {}
out("")
out("L-network finite-Q at 2.4 GHz (Pdel = power reaching the antenna; loss in L/C is not radiated)")
out(f"{'Design':9s} {'Case':15s} {'S11 dB':>8s} {'VSWR':>6s} {'Pacc %':>7s} {'Pdel %':>7s} {'net loss dB':>11s} {'BW MHz':>7s}")
q_curves = {}
for k in (1, 2):
    name = f"L-net {k}"
    q_res[name] = {}
    q_curves[name] = {}
    for lab, QL, QC in Q_CASES:
        M = lnet_2port(m_full, LN[k - 1], QL=QL, QC=QC)
        G = gamma(M ** ant)
        q_curves[name][lab] = G
        met = metrics(G, ant.f, i0)
        pdel = float(delivered(M, ant)[i0])
        Mf = lnet_2port(m_fine, LN[k - 1], QL=QL, QC=QC)
        bwf = bandwidth(fine_freq.f, 20 * np.log10(np.abs(gamma(Mf ** ant_fine))))
        q_res[name][lab] = {**met, "delivered": pdel,
                            "BW_fine_Hz": bwf["BW_Hz"] if bwf else None}
        out(f"{name:9s} {lab:15s} {met['S11_dB']:8.2f} {met['VSWR']:6.3f} {met['accepted']*100:7.2f} "
            f"{pdel*100:7.2f} {abs(10*np.log10(met['accepted']/pdel)):11.3f} "
            f"{(bwf['BW_Hz']/1e6 if bwf else float('nan')):7.2f}")

# ---------------- L-network: tolerance ----------------
f0f = ant0.frequency
m0 = media(f0f)
tol_res = {}
out("")
out("L-network tolerance at 2.4 GHz (ideal Q). k = multiplier on the nominal value")
for k in (1, 2):
    name = f"L-net {k}"
    sol = LN[k - 1]
    tol_res[name] = {}
    out(f"  {name}: shunt {sol['shunt'][0]} {sol['shunt'][1]:.3f} {sol['shunt'][2]}, "
        f"series {sol['series'][0]} {sol['series'][1]:.3f} {sol['series'][2]}")
    for tol in (5, 10):
        cases = []
        for ksh in (-tol, 0, tol):
            for kse in (-tol, 0, tol):
                if ksh == kse == 0:
                    continue
                g = abs(gamma(lnet_2port(m0, sol, 1 + ksh / 100, 1 + kse / 100) ** ant0)[0])
                cases.append((ksh, kse, 20 * np.log10(g)))
        for ksh, kse, sdb in cases:
            out(f"    shunt {ksh:+3d} %, series {kse:+3d} % : S11 = {sdb:7.2f} dB")
        worst = max(cases, key=lambda c: c[2])
        tol_res[name][f"{tol}%"] = {"cases": cases, "worst_dB": worst[2], "worst_case": worst[:2]}
        out(f"    -> worst at +/-{tol} %: {worst[2]:.2f} dB (shunt {worst[0]:+d} %, series {worst[1]:+d} %)")

pct = np.linspace(-10, 10, 81)
tol_maps = {}
for k in (1, 2):
    Z = np.empty((len(pct), len(pct)))
    for a, ksh in enumerate(pct):
        for b, kse in enumerate(pct):
            Z[a, b] = 20 * np.log10(abs(gamma(lnet_2port(m0, LN[k - 1], 1 + ksh / 100, 1 + kse / 100) ** ant0)[0]))
    tol_maps[f"L-net {k}"] = Z

# ---------------- Stub: length / position sweep ----------------
dmm = np.linspace(-1, 1, 41)
stub_sweep = {}
out("")
out("Stub sensitivity at 2.4 GHz (S11 dB). Nominal includes the MLine lambda_g offset.")
out(f"{'Design':13s} {'nominal':>8s} {'l-1mm':>7s} {'l+1mm':>7s} {'d-1mm':>7s} {'d+1mm':>7s} {'worst corner (both +/-1)':>26s}")
for name, D in designs.items():
    if D["kind"] != "stub":
        continue
    s_l = np.array([20 * np.log10(abs(gamma(build(name, m0, dl=x) ** ant0)[0])) for x in dmm])
    s_d = np.array([20 * np.log10(abs(gamma(build(name, m0, dd=x) ** ant0)[0])) for x in dmm])
    corners = [(a, b, 20 * np.log10(abs(gamma(build(name, m0, dd=a, dl=b) ** ant0)[0])))
               for a in (-1, 1) for b in (-1, 1)]
    wc = max(corners, key=lambda c: c[2])
    j = lambda x: int(np.argmin(np.abs(dmm - x)))
    stub_sweep[name] = {"len": s_l, "pos": s_d, "corners": corners,
                        "worst_len_dB": max(s_l[j(-1)], s_l[j(1)]),
                        "worst_pos_dB": max(s_d[j(-1)], s_d[j(1)]), "worst_both_dB": wc[2],
                        "best_dl_mm": dmm[np.argmin(s_l)], "best_dd_mm": dmm[np.argmin(s_d)]}
    out(f"{name:13s} {s_l[j(0)]:8.2f} {s_l[j(-1)]:7.2f} {s_l[j(1)]:7.2f} {s_d[j(-1)]:7.2f} {s_d[j(1)]:7.2f} "
        f"{wc[2]:10.2f} (d{wc[0]:+d}, l{wc[1]:+d} mm)")
    out(f"{'':13s} best S11 within +/-1 mm: length {dmm[np.argmin(s_l)]:+.2f} mm -> {s_l.min():.1f} dB, "
        f"position {dmm[np.argmin(s_d)]:+.2f} mm -> {s_d.min():.1f} dB")

# ---------------- Plots ----------------
plt.rcParams.update({"axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.titlecolor": INK, "grid.color": "#d8d7d2",
                     "font.size": 10})
fz = (ant.f > 2.2e9) & (ant.f < 2.6e9)
fg = ant.f[fz] / 1e9
groups = [("L-networks (ideal L, C)", ["L-net 1", "L-net 2"]),
          ("Single shunt stubs (MLine)", ["Stub 1 open", "Stub 1 short", "Stub 2 open", "Stub 2 short"])]
DASH = {"L-net 1": "-", "L-net 2": "--", "Stub 1 open": "-", "Stub 1 short": "--",
        "Stub 2 open": "-.", "Stub 2 short": ":"}


def two_panel(fname, ylabel, fn, ylim=None, ref=None, title=""):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True, tight_layout=True)
    for ax, (gt, names) in zip(axes, groups):
        ax.plot(fg, fn(nets["Unmatched"])[fz], color=GRAY, lw=1.5, ls=(0, (1, 1.5)), label="Unmatched")
        for n in names:
            ax.plot(fg, fn(nets[n])[fz], color=COL[n], lw=2, ls=DASH[n], label=n)
        ax.axvline(2.4, color=MUTED, lw=0.8, ls="--")
        if ref is not None:
            ax.axhline(ref, color=MUTED, lw=0.8, ls=":")
        ax.set(title=gt, xlabel="Frequency (GHz)")
        if ylim:
            ax.set_ylim(*ylim)
        ax.grid(alpha=.6, lw=.6)
        ax.set_xmargin(0)
        ax.legend(frameon=False, fontsize=8.5)
    axes[0].set_ylabel(ylabel)
    fig.suptitle(title, color=INK)
    fig.savefig(RES / fname, dpi=150)
    plt.close(fig)


two_panel("stage4_s11.png", "|S11| (dB)", lambda G: 20 * np.log10(np.abs(G)), (-45, 1), -10,
          "S11 of the matched antenna")
two_panel("stage4_vswr.png", "VSWR", lambda G: (1 + np.abs(G)) / (1 - np.abs(G)), (1, 10), 2,
          "VSWR (dotted line at VSWR = 2, i.e. about -9.5 dB)")
two_panel("stage4_accepted_power.png", "Accepted power 1-|Γ|²", lambda G: 1 - np.abs(G) ** 2, (0, 1.02), 0.9,
          "Accepted power fraction (dotted line at 0.9, i.e. -10 dB)")

fig, axes = plt.subplots(1, 2, figsize=(12, 6.4), tight_layout=True)
for ax, (gt, names) in zip(axes, groups):
    rf.plotting.smith(ax=ax, draw_labels=True, ref_imm=Z0)
    G = nets["Unmatched"][fz]
    ax.plot(G.real, G.imag, color=GRAY, lw=1.5, ls=(0, (1, 1.5)), label="Unmatched")
    ax.plot(nets["Unmatched"][i0].real, nets["Unmatched"][i0].imag, "s", color=GRAY, ms=7, mec="white")
    for n in names:
        G = nets[n][fz]
        ax.plot(G.real, G.imag, color=COL[n], lw=2, ls=DASH[n], label=n)
        ax.plot(nets[n][i0].real, nets[n][i0].imag, "o", color=COL[n], ms=8, mec="white", mew=1.5)
    ax.set_title(gt + "\n2.2-2.6 GHz, markers at 2.4 GHz")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, fontsize=8.5)
fig.savefig(RES / "stage4_smith.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# Finite Q: one hue, darker = more loss
QSHADE = ["#0b0b0b", "#86b6ef", "#3987e5", "#e87ba4", "#1c5cab", "#0d366b"]
QDASH = ["-", "--", "-", ":", "--", "-"]
fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True, tight_layout=True)
for ax, k in zip(axes, (1, 2)):
    name = f"L-net {k}"
    for (lab, _, _), col, ls in zip(Q_CASES, QSHADE, QDASH):
        G = q_curves[name][lab]
        ax.plot(fg, 20 * np.log10(np.abs(G))[fz], color=col, lw=2 if lab == "ideal" else 1.6, ls=ls,
                label=f"{lab}: {q_res[name][lab]['S11_dB']:.1f} dB, Pdel {q_res[name][lab]['delivered']*100:.1f} %")
    ax.axvline(2.4, color=MUTED, lw=.8, ls="--")
    ax.axhline(-10, color=MUTED, lw=.8, ls=":")
    ax.set(title=f"{name}: {designs[name]['desc']}", xlabel="Frequency (GHz)", ylim=(-50, 1))
    ax.grid(alpha=.6, lw=.6)
    ax.set_xmargin(0)
    ax.legend(frameon=False, fontsize=8, title="Q case: S11 and power delivered at 2.4 GHz",
              title_fontsize=8)
axes[0].set_ylabel("|S11| (dB)")
fig.suptitle("L-network with finite component Q", color=INK)
fig.savefig(RES / "stage4_lnet_q.png", dpi=150)
plt.close(fig)

# Tolerance maps: single-hue sequential, darker = better match
fig, axes = plt.subplots(1, 2, figsize=(12, 5), tight_layout=True)
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("blue_seq", ["#0d366b", "#2a78d6", "#9ec5f4", "#f5f8fd"])
for ax, k in zip(axes, (1, 2)):
    name = f"L-net {k}"
    Z = tol_maps[name]
    im = ax.pcolormesh(pct, pct, Z, cmap=cmap, vmin=-40, vmax=0, shading="auto")
    cs = ax.contour(pct, pct, Z, levels=[-20, -15, -10], colors=[INK], linewidths=.8)
    ax.clabel(cs, fmt="%d dB", fontsize=8)
    for tol, mk in ((5, "o"), (10, "s")):
        xs = [c[1] for c in tol_res[name][f"{tol}%"]["cases"]]
        ys = [c[0] for c in tol_res[name][f"{tol}%"]["cases"]]
        ax.plot(xs, ys, mk, ms=6, mfc="none", mec=INK, label=f"±{tol} % corners/edges")
    sol = LN[k - 1]
    ax.set(xlabel=f"Series {sol['series'][0]} error (%)", ylabel=f"Shunt {sol['shunt'][0]} error (%)",
           title=f"{name}: S11 at 2.4 GHz, worst ±5 % {tol_res[name]['5%']['worst_dB']:.1f} dB, "
                 f"±10 % {tol_res[name]['10%']['worst_dB']:.1f} dB")
    ax.set_aspect("equal")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False, fontsize=8)
    fig.colorbar(im, ax=ax, label="|S11| at 2.4 GHz (dB)", shrink=.85)
fig.savefig(RES / "stage4_lnet_tolerance.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True, tight_layout=True)
for ax, key, xl in zip(axes, ("len", "pos"), ("Stub length change (mm)", "Stub position d change (mm)")):
    for n, sw in stub_sweep.items():
        ax.plot(dmm, sw[key], color=COL[n], lw=2, ls=DASH[n], label=n)
    ax.axhline(-10, color=MUTED, lw=.8, ls=":")
    ax.axvline(0, color=MUTED, lw=.8, ls="--")
    ax.set(xlabel=xl, title=f"S11 at 2.4 GHz vs {('length' if key == 'len' else 'position')}", ylim=(-50, 0))
    ax.grid(alpha=.6, lw=.6)
    ax.set_xmargin(0)
    ax.legend(frameon=False, fontsize=8.5)
axes[0].set_ylabel("|S11| at 2.4 GHz (dB)")
fig.suptitle("Single shunt stub: ±1 mm sensitivity (MLine model)", color=INK)
fig.savefig(RES / "stage4_stub_sweep.png", dpi=150)
plt.close(fig)

# ---------------- Comparison table ----------------
table = []
for name, r in results.items():
    bw = r["bw_fine"]
    row = {"Method": name if name == "Unmatched" else ("L-network" if name.startswith("L") else "Shunt stub"),
           "Design": name, "Details": designs[name]["desc"] if name in designs else "patch edge, no matching",
           "S11 @2.4 GHz (dB)": round(r["S11_dB"], 2), "VSWR @2.4": round(r["VSWR"], 3),
           "Accepted power (%)": round(r["accepted"] * 100, 2),
           "Mismatch loss (dB)": round(r["mismatch_loss_dB"], 3),
           "Delivered to antenna (%)": round(r["delivered"] * 100, 2),
           "S11 min (dB)": round(r["S11_min_dB"], 2), "f at S11 min (GHz)": round(r["f_min_Hz"] / 1e9, 4),
           "-10 dB BW (MHz)": round(bw["BW_Hz"] / 1e6, 2) if bw else None,
           "-10 dB BW (%)": round(bw["BW_Hz"] / F0 * 100, 3) if bw else None,
           "BW fL-fH (GHz)": f"{bw['fL']/1e9:.4f}-{bw['fH']/1e9:.4f}" if bw else ""}
    if name.startswith("L-net"):
        row["Sensitivity"] = (f"worst S11 {tol_res[name]['5%']['worst_dB']:.1f} dB @±5 %, "
                              f"{tol_res[name]['10%']['worst_dB']:.1f} dB @±10 %")
        row["Worst S11 sens. (dB)"] = round(tol_res[name]["10%"]["worst_dB"], 2)
    elif name.startswith("Stub"):
        sw = stub_sweep[name]
        row["Sensitivity"] = (f"worst S11 {sw['worst_len_dB']:.1f} dB @l±1 mm, {sw['worst_pos_dB']:.1f} dB @d±1 mm, "
                              f"{sw['worst_both_dB']:.1f} dB both")
        row["Worst S11 sens. (dB)"] = round(sw["worst_both_dB"], 2)
    else:
        row["Sensitivity"] = "n/a"
        row["Worst S11 sens. (dB)"] = None
    table.append(row)
for k in (1, 2):
    name = f"L-net {k}"
    qr = q_res[name]["QL=30, QC=100"]
    table.append({"Method": "L-network", "Design": f"{name} (QL=30, QC=100)",
                  "Details": designs[name]["desc"] + ", lossy parts",
                  "S11 @2.4 GHz (dB)": round(qr["S11_dB"], 2), "VSWR @2.4": round(qr["VSWR"], 3),
                  "Accepted power (%)": round(qr["accepted"] * 100, 2),
                  "Mismatch loss (dB)": round(qr["mismatch_loss_dB"], 3),
                  "Delivered to antenna (%)": round(qr["delivered"] * 100, 2),
                  "S11 min (dB)": None, "f at S11 min (GHz)": None,
                  "-10 dB BW (MHz)": round(qr["BW_fine_Hz"] / 1e6, 2) if qr["BW_fine_Hz"] else None,
                  "-10 dB BW (%)": round(qr["BW_fine_Hz"] / F0 * 100, 3) if qr["BW_fine_Hz"] else None,
                  "BW fL-fH (GHz)": "", "Sensitivity": "see ideal row", "Worst S11 sens. (dB)": None})

cols = list(table[0].keys())
with open(RES / "stage4_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(table)
md_cols = ["Design", "S11 @2.4 GHz (dB)", "VSWR @2.4", "Accepted power (%)", "Mismatch loss (dB)",
           "Delivered to antenna (%)", "-10 dB BW (MHz)", "-10 dB BW (%)", "Sensitivity"]
md = ["| " + " | ".join(md_cols) + " |", "|" + "|".join(["---"] * len(md_cols)) + "|"]
for r in table:
    cell = lambda c: ("—" if r[c] is None else
                      "< −100 (exact)" if c == "S11 @2.4 GHz (dB)" and r[c] < -100 else str(r[c]))
    md.append("| " + " | ".join(cell(c) for c in md_cols) + " |")
md += ["", "Ideal lumped L-networks match exactly at 2.4 GHz; the CSV keeps the raw "
       "numerical-noise value (about -300 dB). "
       "BW computed on a 0.1 MHz cubic-interpolated grid (2.2-2.6 GHz). "
       "Sensitivity: L-network = worst S11 at 2.4 GHz with each component at 0/±tol (all combinations); "
       "stub = worst S11 at 2.4 GHz for ±1 mm on length, position, and both. "
       "Delivered to antenna = accepted power minus loss in the matching network."]
(RES / "stage4_comparison.md").write_text("\n".join(md) + "\n")

# ---------------- Flags, save ----------------
out("")
out("Flags")
out("\n".join("  - " + f for f in FLAGS) if FLAGS else "  none")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (complex, np.complexfloating)):
        return [float(o.real), float(o.imag)]
    if isinstance(o, np.generic):
        return o.item()
    return o


(RES / "stage4_results.json").write_text(json.dumps(clean({
    "line_model": {"w_mm": W_LINE * 1e3, "h_mm": H * 1e3, "eps_r": EPS_R, "tan_d": TAN_D,
                   "eps_eff_2p4": eps_eff0, "lambda_g_2p4_mm": lam_g_ml},
    "results": results, "finite_Q": q_res,
    "tolerance": {k: {t: {"worst_dB": v["worst_dB"], "worst_case": v["worst_case"]} for t, v in d.items()}
                  for k, d in tol_res.items()},
    "stub_sweep": {k: {kk: vv for kk, vv in v.items() if kk not in ("len", "pos")} for k, v in stub_sweep.items()},
    "flags": FLAGS}), indent=2))
(RES / "stage4_log.txt").write_text("\n".join(log_lines) + "\n")
out("Saved results/stage4_{s11,vswr,accepted_power,smith,lnet_q,lnet_tolerance,stub_sweep}.png, "
    "stage4_comparison.csv/.md, stage4_results.json, stage4_log.txt")
