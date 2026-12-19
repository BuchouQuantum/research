#!/usr/bin/env python3
"""Generate publication-grade vector figures for the PRX manuscript from exact formulas
and verified diagnostic outputs. Zero hardcoded external paths; deterministic output.

Usage (from the package root directory):
    python3 -B scripts/generate_figures.py
"""
import argparse
import atexit
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile

_TMP_MPL = None
if not os.environ.get("MPLCONFIGDIR"):
    _TMP_MPL = tempfile.mkdtemp(prefix="mplconfig_")
    os.environ["MPLCONFIGDIR"] = _TMP_MPL
    atexit.register(lambda: shutil.rmtree(_TMP_MPL, ignore_errors=True))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# APS / PRX publication typography and colorblind-safe palette
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
    "mathtext.fontset": "stix",
    "font.size": 8.3,
    "axes.labelsize": 8.8,
    "axes.titlesize": 9.0,
    "legend.fontsize": 6.9,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "axes.linewidth": 0.75,
    "lines.linewidth": 1.45,
    "grid.linewidth": 0.42,
    "grid.alpha": 0.35,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#1B4F72"
CRIMSON = "#B03A2E"
FOREST = "#1E8449"
AMBER = "#C67D10"
TEAL = "#148F77"
PLUM = "#6C3483"
SLATE = "#566573"


def make_fig1(out_dir: Path):
    """Paper Fig. 3 (fig1_phase_diagram.pdf): (a) Tail phase transition at beta_c = 1/2; (b) Hard Fock cutoff scaling hierarchy."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.15, 2.85), gridspec_kw={"wspace": 0.30})

    # Panel (a): Schematic small-noise tail phase transition (Theorem 3; illustrative prefactors)
    inv_v = np.logspace(0.4, 2.55, 300)
    y_gevrey = 0.18 * inv_v / math.log(10.0)
    y_t0 = 1.0 * np.log10(inv_v) + 0.30
    y_t1 = 2.0 * np.log10(inv_v) + 0.15
    y_t2 = 3.0 * np.log10(inv_v) + 0.05

    ax1.fill_between(inv_v, y_t2, y_gevrey, where=(y_gevrey > y_t2), color=NAVY, alpha=0.08)
    ax1.fill_between(inv_v, 0.35, y_t2, color=CRIMSON, alpha=0.06)
    ax1.plot(inv_v, y_gevrey, color=NAVY, lw=1.8, label=r"Gevrey comb ($\beta < 1/2$): $\Theta(1/v)$")
    ax1.plot(inv_v, y_t2, color=CRIMSON, ls="-", lw=1.3, label=r"$\beta \geq 1/2,\ t_*=2$: $3\log_{10}(1/v)$")
    ax1.plot(inv_v, y_t1, color=AMBER, ls="--", lw=1.3, label=r"$\beta \geq 1/2,\ t_*=1$: $2\log_{10}(1/v)$")
    ax1.plot(inv_v, y_t0, color=SLATE, ls=":", lw=1.3, label=r"$\beta \geq 1/2,\ t_*=0$: $\log_{10}(1/v)$")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(2.5, 355)
    ax1.set_ylim(0.5, 55)
    ax1.set_xlabel(r"Inverse compensated noise variance $1/v$")
    ax1.set_ylabel(r"Reliability $-\log_{10}\varepsilon$ (schematic)")
    ax1.set_title(r"(a) Tail transition at $\beta_c = 1/2$ (Thm. 3, schematic)", loc="left", pad=5)
    ax1.grid(True, which="major")
    ax1.text(195, 11.2, r"Exponential" "\n" r"($0<\beta<\frac{1}{2}$)",
             color=NAVY, fontsize=7.0, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.75))
    ax1.text(70, 0.92, r"Polynomial collapse ($\frac{1}{2}\leq\beta\leq 1$)" "\n" r"GKP, cat, binomial",
             color=CRIMSON, fontsize=6.9, ha="center")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               borderpad=0.32, handlelength=1.6)

    # Panel (b): Hard Fock cutoff scaling hierarchy at fixed finite mean energy (Prop. 6 & App. C; illustrative prefactors)
    p = np.logspace(-3.5, -1.0, 300)
    n_unconstrained = 1.0 / (p * np.log(1.0 / p))
    n_quad = 1.2 / (p**2)
    n_dir_s15 = 0.5 / (p**3)
    n_dir_s2 = 0.25 / (p**4)

    ax2.fill_between(p, 1.0, n_quad, color=SLATE, alpha=0.08)
    ax2.plot(p, n_dir_s2, color=CRIMSON, lw=1.7,
             label=r"Direct polar proj., $s=2$: $\Theta(p^{-4})$")
    ax2.plot(p, n_dir_s15, color=AMBER, ls="--", lw=1.45,
             label=r"Direct polar proj., $s=\frac{3}{2}$: $\Theta(p^{-3})$")
    ax2.plot(p, n_quad, color=NAVY, lw=1.85,
             label=r"Pre-filtered $P_L e^{-t(p)N}V$: $\Theta(p^{-2})$")
    ax2.plot(p, n_unconstrained, color=SLATE, ls=":", lw=1.45,
             label=r"Unconstrained $E$: $\Omega([p\log(1/p)]^{-1})$")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.invert_xaxis()
    ax2.set_xlim(1e-1, 3.2e-4)
    ax2.set_ylim(20, 8e15)
    ax2.set_xlabel(r"Pure-loss fraction $p$ (decreasing noise $\rightarrow$)")
    ax2.set_ylabel(r"Required Fock cutoff $N_{\max}$ (schematic)")
    ax2.set_title(r"(b) Hard Fock cutoff at fixed $E$ (Prop. 6, schematic)", loc="left", pad=5)
    ax2.grid(True, which="major")
    ax2.text(2.4e-3, 1.3e3, r"Forbidden at fixed $E$" "\n" r"($\Omega(p^{-2})$ barrier)",
             color=SLATE, fontsize=7.0, ha="center")
    # Place pre-filtering callout cleanly on the right, below legend
    ax2.annotate("", xy=(7.0e-4, 1.2 / (7.0e-4)**2 * 1.4),
                 xytext=(7.0e-4, 0.25 / (7.0e-4)**4 * 0.55),
                 arrowprops=dict(arrowstyle="->", color=FOREST, lw=1.35))
    ax2.text(5.2e-3, 1.1e9, r"Pre-filtering" "\n" r"$p^{-4}\!\to\!p^{-2}$",
             color=FOREST, fontsize=7.0, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#CCCCCC", alpha=0.92))
    ax2.annotate("", xy=(7.5e-4, 3.5e8), xytext=(2.8e-3, 9e8),
                 arrowprops=dict(arrowstyle="->", color=FOREST, lw=0.85, ls="--"))
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               borderpad=0.32, handlelength=1.6)

    fig.savefig(out_dir / "fig1_phase_diagram.pdf")
    plt.close(fig)


def make_fig2(out_dir: Path):
    """Paper Fig. 1 (fig2_single_mode_frontier.pdf): (a) Single-mode pure-loss qubit frontier; (b) Pure-loss vs pure-AGN bounds."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.15, 2.95), gridspec_kw={"wspace": 0.30})

    J_sq = math.pi**2 / 2.0
    U_sq = 2.0 * (1.0 / 3.0 - 2.0 / (math.pi**2))
    a_sq = math.sqrt(math.pi) / 2.0
    E_crit_sq = 49.0 * math.pi / 48.0 - 1.0 / (8.0 * math.pi) - 0.5

    J_a2 = 3361209896015085.0 / 625814780718299.0
    U_a2 = 81314193072122681.0 / 345449758956501048.0
    a_a2 = math.sqrt(2.0 * math.pi / math.sqrt(3.0)) / 2.0
    E_crit_a2 = math.sqrt(3.0) * J_a2 / math.pi + math.pi * U_a2 / (16.0 * math.sqrt(3.0)) - 0.5

    def r2_curve(E_arr, J, U, a):
        C_E = 2.0 * E_arr + 1.0
        r = np.sqrt(2.0 * J / (C_E + np.sqrt(C_E**2 - J * U)))
        R = a - r
        return R**2

    E_a2 = np.logspace(math.log10(E_crit_a2 * 1.0005), 4.0, 400)
    E_sq = np.logspace(math.log10(E_crit_sq * 1.0005), 4.0, 400)
    R2_a2 = r2_curve(E_a2, J_a2, U_a2, a_a2)
    R2_sq = r2_curve(E_sq, J_sq, U_sq, a_sq)

    pi_s3 = math.pi / math.sqrt(3.0)
    ax1.axhspan(pi_s3, 2.473, color=FOREST, alpha=0.11)
    ax1.axhline(2.473, color=CRIMSON, lw=1.55, label=r"Laguerre conv. ($N_0\!=\!45000$): $2.473$")
    ax1.axhline(pi_s3, color=FOREST, lw=1.45, label=r"Unconstrained $A_2$ ($t\!=\!p^2$): $\pi/\sqrt{3}$")
    ax1.axhline(math.pi / 2.0, color=FOREST, ls="--", lw=1.1, label=r"Unconstrained square: $\pi/2$")
    ax1.axhline(math.pi / (2.0 * math.sqrt(3.0)), color=NAVY, ls=":", lw=1.05)

    ax1.plot(E_a2, R2_a2, color=NAVY, lw=1.75, label=r"Fixed-$E$ smooth $A_2$ ($R(E)^2$)")
    ax1.plot(E_sq, R2_sq, color=TEAL, ls="-.", lw=1.4, label=r"Fixed-$E$ smooth square ($R(E)^2$)")

    pts_E = [138.0, 2600.0]
    pts_y = [float(r2_curve(np.array([e]), J_a2, U_a2, a_a2)[0]) for e in pts_E]
    ax1.scatter(pts_E, pts_y, color=NAVY, s=18, zorder=5)
    ax1.annotate(r"$E=138$: $0.6611$", xy=(138, pts_y[0]), xytext=(140, 0.25),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.8), fontsize=6.7, color=NAVY, ha="center")
    ax1.annotate(r"$E=2600$: $0.8467$", xy=(2600, pts_y[1]), xytext=(1900, 0.42),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.8), fontsize=6.7, color=NAVY, ha="center")
    ax1.text(1200, 2.11, r"Ratio $<1.364$", color=FOREST, fontsize=7.4, fontweight="bold", ha="center")
    ax1.text(4.0, 0.96, r"$\pi/(2\sqrt{3})$", color=NAVY, fontsize=6.9)
    ax1.annotate(r"$E_{\mathrm{crit}}^{A_2}\!\approx\!2.49$", xy=(E_crit_a2, 0.03), xytext=(2.4, 0.52),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.75), fontsize=6.5, color=NAVY)

    ax1.set_xscale("log")
    ax1.set_xlim(2.0, 1e4)
    ax1.set_ylim(0.0, 3.65)
    ax1.set_xlabel(r"Mean photon budget $E$")
    ax1.set_ylabel(r"Pure-loss exponent coeff. $J_E = -v\log\varepsilon$")
    ax1.set_title(r"(a) Single-mode qubit frontier ($m=1, K=2$)", loc="left", pad=5)
    ax1.grid(True, which="major")
    ax1.legend(loc="upper left", ncol=1, frameon=True, framealpha=0.95, edgecolor="#CCCCCC",
               fontsize=6.35, borderpad=0.28, labelspacing=0.25, handlelength=1.5)

    # Panel (b): Exact finite-v converses (1/v >= 2 > 1.49) vs. asymptotic leading pure-loss slopes (v -> 0)
    inv_v = np.linspace(2.0, 60.0, 300)
    agn_np = math.log(2.0) * inv_v
    v_arr = 1.0 / inv_v
    p_arr = v_arr / (1.0 + v_arr)
    lag_eps = p_arr * np.exp(-2.473 * inv_v) / (
        2.0 * math.pi**2 * (1500.0**2) * (1.816 * p_arr + 0.980 * (1.0 - p_arr))**2
    )
    lag_neglog = -np.log(lag_eps)
    s_st, a_st = 2.1, 0.61
    delta_st = (3.0 - s_st) / (1.0 + s_st)
    c_strip = (2.0 / (s_st - a_st)) * math.log((s_st - a_st + math.sqrt(1.0 + a_st**2)) / (a_st * delta_st))
    strip_neglog = c_strip * inv_v + np.log(4.0 * (1.0 + v_arr)**2)
    a2_inf = pi_s3 * inv_v
    a2_138 = 0.661074 * inv_v

    ax2.plot(inv_v, strip_neglog, color=SLATE, ls=":", lw=1.35, label=r"Pure-loss strip conv. (exact, App. D, $1/v>1.49$)")
    ax2.plot(inv_v, lag_neglog, color=CRIMSON, lw=1.65, label=r"Pure-loss Laguerre conv. (exact, Prop. 3)")
    ax2.plot(inv_v, a2_inf, color=FOREST, lw=1.55, label=r"Asymptotic $A_2$ slope ($v\!\downarrow\!0$): $(\pi/\sqrt{3})/v$")
    ax2.plot(inv_v, a2_138, color=NAVY, ls="-.", lw=1.35, label=r"Asymptotic $E\!=\!138$ $A_2$ slope: $0.661/v$")
    ax2.plot(inv_v, agn_np, color=PLUM, ls="--", lw=1.65, label=r"Pure AGN NP conv. (exact): $(\log 2)/v$")

    ax2.set_xlim(2.0, 60.0)
    ax2.set_ylim(0.0, 235.0)
    ax2.set_xlabel(r"Inverse variance $1/v$ ($1/v \geq 2$)")
    ax2.set_ylabel(r"Negative log infidelity $-\log\varepsilon$")
    ax2.set_title(r"(b) Exact converses vs. asymptotic slopes ($m=1, K=2$)", loc="left", pad=5)
    ax2.grid(True, which="major")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC",
               fontsize=6.1, borderpad=0.28, labelspacing=0.24, handlelength=1.5)

    fig.savefig(out_dir / "fig2_single_mode_frontier.pdf")
    plt.close(fig)


def make_fig3(out_dir: Path, scripts_dir: Path):
    """Paper Fig. 4 (fig3_gkp_truncation.pdf): (a) Infinite-support equal-energy separation; (b) Finite-Fock nonmonotone crossovers;
    (c) Per-loss-branch decomposition at p=0.002."""
    p_grid = np.array([0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2])
    smooth_lo = np.array([-497.46, -254.22, -172.34, -106.15, -72.57, -55.54, -38.20, -29.33, -20.22, -12.61, -8.60, -6.52, -4.38, -3.29])
    smooth_hi = np.array([-233.31, -115.17, -75.85, -44.47, -28.83, -21.03, -13.26, -9.39, -5.52, -2.43, -1.16, -0.76, -0.37, -0.17])
    gkp_vals = np.array([4.20419e-119, 1.87716e-98, 6.64498e-85, 2.70206e-67, 8.44110e-54,
                         6.19465e-45, 6.95577e-34, 3.14746e-27, 1.45034e-19, 1.59613e-12,
                         1.22328e-8, 1.35035e-6, 1.75224e-4, 2.12174e-3])
    gkp_log = np.log10(gkp_vals)

    df_smooth = np.array([64, 256, 512, 520, 528, 576, 580, 1024, 2048, 4096])
    q_smooth = np.array([1.004, 1.283, 6.800, 0.6087, 1.610, 0.8061, 4.585, 1.273e-3, 2.310e-6, 2.369e-16])
    df_cos = np.array([64, 256, 512, 520, 528, 576, 580, 1024, 2048])
    q_cos = np.array([1.005, 1.421, 20.24, 0.5883, 1.522, 0.6690, 4.422, 7.406e-4, 3.011e-9])

    sys.path.insert(0, str(scripts_dir))
    import scipy.special as sp
    import gkp_comparison as gc
    raw_smooth = gc.fock_coeffs(4096, True, 168, 14)

    def branch_shares(Df, p_loss=0.002):
        v = gc.polar(raw_smooth[:Df])
        lo, hi = 0, Df
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if sp.bdtrc(mid - 1, Df - 1, p_loss) < 1e-42:
                hi = mid
            else:
                lo = mid
        lim = hi
        shares = np.zeros(lim)
        for par in (0, 1):
            B = gc.loss_rows(v, p_loss, par, lim)
            js = np.arange(par, lim, 2)
            _, sig, Vt = np.linalg.svd(B, full_matrices=False)
            ns = gc.nonscalar((Vt.T * sig) @ Vt).reshape(len(js), 2, len(js), 2)
            row_n = 0.5 * np.sum(ns**2, axis=(1, 2, 3))
            for idx, j in enumerate(js):
                shares[j] = row_n[idx]
        tot = float(np.sum(shares))
        return np.arange(lim), 100.0 * shares / tot

    j_idx_2048, pct_2048 = branch_shares(2048, 0.002)
    j_idx_4096, pct_4096 = branch_shares(4096, 0.002)
    # Cross-check against binary64 SVD per-branch diagnostic numbers reported in Sec. VII / Fig. 4
    assert abs(pct_2048[6] - 17.659) < 0.02
    assert abs(pct_4096[1] - 0.00294) < 0.001
    assert abs(pct_4096[10] - 14.162) < 0.02
    assert abs(float(np.sum(pct_4096[6:16])) - 92.607) < 0.02
    j_idx = j_idx_4096

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.20, 2.65), gridspec_kw={"wspace": 0.44})

    # Panel (a): Infinite-support comparison
    ax1.fill_between(p_grid, smooth_lo, smooth_hi, color=NAVY, alpha=0.18,
                     label=r"Smooth comb band")
    ax1.plot(p_grid, smooth_hi, color=NAVY, lw=1.55, label=r"Comb Petz upper bd.")
    ax1.plot(p_grid, gkp_log, color=CRIMSON, marker="o", ms=2.8, lw=1.45,
             label=r"Matched GKP ($\bar n\!=\!130.1$)")
    ax1.annotate("", xy=(0.001, -233.3), xytext=(0.001, -118.4),
                 arrowprops=dict(arrowstyle="<->", color=FOREST, lw=1.15))
    ax1.annotate(r"$>113$" "\n" r"orders", xy=(0.00105, -172), xytext=(0.0095, -155),
                 arrowprops=dict(arrowstyle="->", color=FOREST, lw=0.95),
                 color=FOREST, fontsize=6.9, fontweight="bold", ha="center",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CCCCCC", alpha=0.9))
    ax1.set_xscale("log")
    ax1.invert_xaxis()
    ax1.set_xlim(0.24, 0.00078)
    ax1.set_ylim(-275, 10)
    ax1.set_xlabel(r"Pure-loss fraction $p$")
    ax1.set_ylabel(r"$\log_{10}\varepsilon_{\mathrm{P}}$ (infinite support)")
    ax1.set_title(r"(a) Infinite-support separation", loc="left", pad=5, fontsize=8.3)
    ax1.grid(True, which="major")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               fontsize=6.1, borderpad=0.25, handlelength=1.35)

    # Panel (b): Nonmonotone finite-Fock crossovers at p = 0.002
    ax2.axhline(0.0, color="#333333", ls="--", lw=0.85)
    ax2.axhspan(0.0, 4.0, color=NAVY, alpha=0.06)
    ax2.axhspan(-18.5, 0.0, color=CRIMSON, alpha=0.06)
    ax2.plot(df_smooth, np.log10(q_smooth), color=NAVY, marker="o", ms=3.0, lw=1.4, label="Smooth comb")
    ax2.plot(df_cos, np.log10(q_cos), color=AMBER, marker="s", ms=2.6, ls="--", lw=1.25, label="Cosine comb")
    ax2.text(115, 1.85, "Comb wins", color=NAVY, fontsize=6.7, fontweight="bold")
    ax2.text(90, -11.5, "GKP wins", color=CRIMSON, fontsize=6.7, fontweight="bold")
    ax2.annotate(r"Multiple flips" "\n" r"$D_f\in[512,580]$",
                 xy=(545, 0.35), xytext=(145, -5.2),
                 arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.85),
                 fontsize=6.4, color=SLATE, ha="center")
    ax2.annotate(r"Re-reversal" "\n" r"$D_f\!\to\!\infty$",
                 xy=(4096, -15.6), xytext=(1500, -14.2),
                 arrowprops=dict(arrowstyle="<-", color=FOREST, lw=1.05, ls="--"),
                 fontsize=6.4, color=FOREST, fontweight="bold", ha="center")
    ax2.set_xscale("log")
    ax2.set_xlim(50, 6200)
    ax2.set_ylim(-17.8, 3.3)
    ax2.set_xlabel(r"Fock cutoff $D_f$")
    ax2.set_ylabel(r"$\log_{10}(\varepsilon_{\mathrm{GKP}}/\varepsilon_{\mathrm{comb}})$ ($p\!=\!0.002$)")
    ax2.set_title(r"(b) Finite-Fock crossovers", loc="left", pad=5, fontsize=8.3)
    ax2.grid(True, which="major")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               fontsize=6.1, borderpad=0.25, handlelength=1.35)

    # Panel (c): Per-loss-branch decomposition at p = 0.002
    j_plot = np.arange(21)
    p2048_21 = np.array([pct_2048[j] if j < len(pct_2048) else 0.0 for j in j_plot])
    p4096_21 = np.array([pct_4096[j] if j < len(pct_4096) else 0.0 for j in j_plot])
    w = 0.40
    ax3.bar(j_plot - w / 2, p2048_21, width=w, color=TEAL, alpha=0.82, label=r"$D_f\!=\!2048$ (peak $j\!=\!6$)")
    ax3.bar(j_plot + w / 2, p4096_21, width=w, color=CRIMSON, alpha=0.85, label=r"$D_f\!=\!4096$ (peak $j\!=\!10$)")
    ax3.annotate(r"$j=1$: $0.003\%$" "\n" r"(pert. ctrl: $93.8\%$ left)",
                 xy=(1.2, 0.4), xytext=(3.8, 19.6),
                 arrowprops=dict(arrowstyle="->", color="#222222", lw=0.8),
                 fontsize=5.9, color="#222222", ha="center",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CCCCCC", alpha=0.94))
    ax3.text(15.8, 14.2, r"$j\in[6,15]$:" "\n" r"$92.6\%$ of err.",
             color=CRIMSON, fontsize=6.3, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85))
    ax3.set_xlim(-0.6, 20.6)
    ax3.set_ylim(0.0, 27.5)
    ax3.set_xlabel(r"Lost-photon branch index $j$")
    ax3.set_ylabel(r"Share of Petz error $\varepsilon_{\mathrm{P}}$ (%)")
    ax3.set_title(r"(c) Multi-photon branch driver", loc="left", pad=5, fontsize=8.3)
    ax3.grid(True, axis="y")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               fontsize=5.85, borderpad=0.22)

    fig.savefig(out_dir / "fig3_gkp_truncation.pdf")
    plt.close(fig)


def make_fig4(out_dir: Path):
    """Paper Fig. 2 (fig4_heterogeneous_energy.pdf): (a) Heterogeneous water-filling gain (Theorem 2); (b) Full-rate energy separation (Theorem 4 & Cor 3)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.15, 2.85), gridspec_kw={"wspace": 0.30})

    # Panel (a): Heterogeneous harmonic profile a_j = B/j, K = 2
    ms = np.unique(np.round(np.logspace(math.log10(2), math.log10(512), 80)).astype(int))
    T_over_B = []
    sub_over_B = []
    for m in ms:
        H_m = sum(1.0 / j for j in range(1, m + 1))
        T_over_B.append(H_m - 0.5)
        best = 0.0
        log_fac = 0.0
        for k in range(1, m + 1):
            log_fac += math.log(k)
            val = k * math.exp((-log_fac - math.log(2.0)) / k)
            if val > best:
                best = val
        sub_over_B.append(best)

    ax1.plot(ms, T_over_B, color=NAVY, lw=1.85,
             label=r"Water-filling $T(K)/B = H_m - \frac{1}{2} = \Theta(\log m)$")
    ax1.plot(ms, sub_over_B, color=CRIMSON, ls="--", lw=1.55,
             label=r"Single-subset geom.-mean est. $\leq e$")
    ax1.axhline(math.e, color=SLATE, ls=":", lw=1.0, label=r"Asymptotic single-subset cap $e$")
    ax1.fill_between(ms, sub_over_B, T_over_B, color=NAVY, alpha=0.09)

    ax1.annotate(r"$\Theta(\log m)$ gain via" "\n" r"weak-mode weighted QSS" "\n" r"(no pre-shared entang.)",
                 xy=(140, 4.95), xytext=(2.5, 4.75),
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.0),
                 fontsize=6.8, color=NAVY, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94))

    ax1.set_xscale("log")
    ax1.set_xlim(2, 512)
    ax1.set_ylim(0.0, 6.8)
    ax1.set_xlabel(r"Number of modes $m$ (profile $a_j = B/j,\ K=2$)")
    ax1.set_ylabel(r"Normalized exponent $T/B$")
    ax1.set_title(r"(a) Heterogeneous allocation gain (Theorem 2)", loc="left", pad=5)
    ax1.grid(True, which="major")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC",
               fontsize=6.4, borderpad=0.28)

    # Panel (b): Low-rate energy separation at K = 2 across pure loss vD <= 1/128
    m_arr = np.logspace(0.3, 3.0, 200)
    m_grp = m_arr[m_arr >= 256.0]
    E_fix_ach = np.ones_like(m_arr)
    E_fix_8J0 = 8.0 * np.ones_like(m_grp)
    # Illustrative linear scaling slope representing Theorem 4's Omega_c(m) lower bound
    E_full_lo = 0.25 * m_arr
    E_full_hi = 1300.0 * m_arr * (2.0**(1.0 / m_arr))

    ax2.fill_between(m_arr, E_full_lo, E_full_hi, color=CRIMSON, alpha=0.08)
    ax2.plot(m_arr, E_full_hi, color=NAVY, lw=1.55,
             label=r"Thm. 1 smooth comb: $1300\,mD$")
    ax2.plot(m_arr, E_full_lo, color=CRIMSON, lw=1.75,
             label=r"Full-exp. necessity: $\Omega_c(m)$ (illustrative)")
    ax2.plot(m_grp, E_fix_8J0, color=FOREST, ls="--", lw=1.45,
             label=r"Grouped stab. ($m/J_0\!\geq\!256$): $8J_0$")
    ax2.plot(m_arr, E_fix_ach, color=FOREST, lw=1.75,
             label=r"Single-photon ($K\!\leq\!m$): $\bar E = 1$")

    ax2.annotate("", xy=(420, 0.25 * 420), xytext=(420, 1.0),
                 arrowprops=dict(arrowstyle="<->", color=PLUM, lw=1.25))
    ax2.text(320, 6.2, r"$\Theta(m)$ gap" "\n" r"at $K=2$",
             color=PLUM, fontsize=7.2, fontweight="bold", ha="right",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.8))
    ax2.text(260, 4.2e3, r"Cor. 3 ceiling:" "\n" r"$-\log\varepsilon \leq C(\bar E+1)/p$" "\n" r"(independent of $m,K$)",
             color=CRIMSON, fontsize=6.5, ha="center",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#CCCCCC", alpha=0.94))

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(2, 1000)
    ax2.set_ylim(0.45, 8e7)
    ax2.set_xlabel(r"Number of modes $m$ ($K=2,\ D=2^{1/m}\!\to\!1$)")
    ax2.set_ylabel(r"Total mean photon budget $\bar E$")
    ax2.set_title(r"(b) Low-rate energy separation (Thm. 4, Cor. 3)", loc="left", pad=5)
    ax2.grid(True, which="major")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC",
               fontsize=6.25, borderpad=0.26, labelspacing=0.24)

    fig.savefig(out_dir / "fig4_heterogeneous_energy.pdf")
    plt.close(fig)


def main():
    scripts_dir = Path(__file__).resolve().parent
    default_out = scripts_dir.parent / "paper"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=None, help="Output directory for PDF figures (default: <package>/paper)")
    args = parser.parse_args()
    out_dir = Path(args.out).resolve() if args.out is not None else default_out
    out_dir.mkdir(parents=True, exist_ok=True)
    make_fig1(out_dir)
    make_fig2(out_dir)
    make_fig3(out_dir, scripts_dir)
    make_fig4(out_dir)
    print("Generated 4 PRX vector figures in", out_dir.name)


if __name__ == "__main__":
    main()
