#!/usr/bin/env python3
"""
Step 03: Generate 4 publication-grade vector PDF figures for ANS/Konark.

Reads strictly from data/ outputs produced by 01_fetch_horizons.py and 02_gnomonic_audit.py.

Outputs (in paper/):
  fig1_illumination_and_noon.pdf
  fig2_seasonal_error_curves.pdf
  fig3_annual_error_heatmap.pdf
  fig4_reach_penumbra_azimuth.pdf
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PAPER = ROOT / "paper"
PAPER.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.3,
    "axes.labelsize": 9.3,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

C_HEAT = "#C84B31"
C_SLATE = "#2D4263"
C_TEAL = "#1B7F79"
C_GOLD = "#D98E04"
C_GRAY = "#6C757D"

M_STARTS = [1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335]
M_LABELS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def main():
    app = json.loads((DATA / "app_data.json").read_text(encoding="utf-8"))
    daily = app["daily"]
    doys = np.array([r["doy"] for r in daily])
    sh = np.array([r["sh"] for r in daily])
    nh = np.array([r["nh"] for r in daily])
    ns = np.array([r["ns"] for r in daily])

    # ------------------------------------------------------------------
    # Fig 1: Sunlit Hours (South vs North) & Solar Noon IST Offset
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))
    ax1.axvspan(140, 204, color="#F4A261", alpha=0.25, label="South wall 65-day blackout (May 20–Jul 23)")
    ax1.plot(doys, sh, color=C_HEAT, lw=2.0, label="Due-South wheel (CCW shadow)")
    ax1.plot(doys, nh, color=C_TEAL, lw=1.8, ls="--", label="Due-North wheel (CW shadow)")
    ax1.set_xticks(M_STARTS); ax1.set_xticklabels(M_LABELS)
    ax1.set_xlim(1, 365); ax1.set_ylim(-0.3, 13.8)
    ax1.set_ylabel("Direct sunlit hours per day")
    ax1.set_title("(a) C1: Tropical self-shadowing on Konark's vertical wheels")
    ax1.legend(loc="upper right", frameon=True, fontsize=7.6)
    ax1.grid(axis="y", ls=":", alpha=0.45)

    ax2.axhline(0, color="#444", lw=0.8)
    ax2.axhline(-14.38, color=C_GRAY, lw=1.1, ls=":", label="Longitude offset alone (−14.38 min vs 82.5°E)")
    ax2.plot(doys, ns, color=C_SLATE, lw=2.0, label="Actual solar noon − 12:00 IST")
    ax2.fill_between(doys, ns, 0, color=C_SLATE, alpha=0.12)
    ax2.annotate("Nov 3: 11:29 IST\n(−30.8 min)", xy=(307, -30.8), xytext=(228, -33.2),
                 fontsize=7.8, arrowprops=dict(arrowstyle="->", color=C_HEAT), color=C_HEAT)
    ax2.annotate("Feb 11: 12:00 IST\n(−0.2 min)", xy=(42, -0.2), xytext=(68, -4.5),
                 fontsize=7.8, arrowprops=dict(arrowstyle="->", color=C_TEAL), color=C_TEAL)
    ax2.set_xticks(M_STARTS); ax2.set_xticklabels(M_LABELS)
    ax2.set_xlim(1, 365); ax2.set_ylim(-36, 3)
    ax2.set_ylabel("Konark solar noon minus 12:00 IST (min)")
    ax2.set_title("(b) C3: Konark civil-clock shift (longitude + Equation of Time)")
    ax2.legend(loc="lower left", frameon=True, fontsize=7.6)
    ax2.grid(axis="y", ls=":", alpha=0.45)
    fig.tight_layout()
    fig.savefig(PAPER / "fig1_illumination_and_noon.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Seasonal Error Curves (LAST vs IST, Horizontal vs Polar)
    # ------------------------------------------------------------------
    srows = list(csv.DictReader((DATA / "seasonal_profiles_2026.csv").open(encoding="utf-8")))
    def get_s(season, col):
        xs, ys = [], []
        for r in srows:
            if r["season"] == season and r["south_lit"] == "1" and r[col] != "":
                xs.append(float(r["last_hr"]))
                ys.append(float(r[col]))
        return np.array(xs), np.array(ys)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    for ax in (ax1, ax2):
        ax.axhspan(-3, 3, color="#1B7F79", alpha=0.14, label="Claimed ±3 min bead precision")
        ax.axhline(0, color="#444", lw=0.8)

    x_eq, y_eq = get_s("vernal_equinox", "south_perp_err_last_min")
    x_wi, y_wi = get_s("winter_solstice", "south_perp_err_last_min")
    x_po, y_po = get_s("winter_solstice", "south_polar_err_last_min")

    ax1.plot(x_wi, y_wi, color=C_HEAT, lw=2.1, label="Dec 21 · Guide's horizontal stick (±38.4 min)")
    ax1.plot(x_eq, y_eq, color=C_SLATE, lw=1.9, ls="--", label="Mar 20 · Guide's horizontal stick (±7.2 min)")
    ax1.plot(x_po, y_po, color=C_TEAL, lw=1.8, ls=":", label="Any day · True −19.89° polar gnomon (±7.0 min)")
    ax1.set_xlim(6.0, 18.0); ax1.set_ylim(-45, 45)
    ax1.set_xlabel("Local Apparent Solar Time (hours)")
    ax1.set_ylabel("Dial reading minus solar time (min)")
    ax1.set_title("(a) C2 & C4: Error vs. solar time (horizontal vs. polar tilt)")
    ax1.legend(loc="upper left", frameon=True, fontsize=7.5)
    ax1.grid(ls=":", alpha=0.45)

    x_eqi, y_eqi = get_s("vernal_equinox", "south_perp_err_ist_min")
    x_wii, y_wii = get_s("winter_solstice", "south_perp_err_ist_min")
    x_aui, y_aui = get_s("autumnal_equinox", "south_perp_err_ist_min")
    ax2.plot(x_wii, y_wii, color=C_HEAT, lw=2.1, label="Dec 21 · Horizontal stick vs. IST watch")
    ax2.plot(x_aui, y_aui, color=C_GOLD, lw=1.8, ls="-.", label="Sep 23 · Horizontal stick vs. IST watch")
    ax2.plot(x_eqi, y_eqi, color=C_SLATE, lw=1.9, ls="--", label="Mar 20 · Horizontal stick vs. IST watch")
    ax2.set_xlim(6.0, 18.0); ax2.set_ylim(-55, 65)
    ax2.set_xlabel("Local Apparent Solar Time (hours)")
    ax2.set_ylabel("Dial reading minus IST watch (min)")
    ax2.set_title("(b) C3: Total error against an uncorrected IST watch")
    ax2.legend(loc="upper left", frameon=True, fontsize=7.5)
    ax2.grid(ls=":", alpha=0.45)
    fig.tight_layout()
    fig.savefig(PAPER / "fig2_seasonal_error_curves.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: 365-Day x IST-Hour Error Heatmap (South Wall, Horizontal Stick)
    # ------------------------------------------------------------------
    hm = app["heatmap"]
    M_last = np.array([[np.nan if v is None else float(v) for v in row] for row in hm["perp_last"]]).T
    M_ist = np.array([[np.nan if v is None else float(v) for v in row] for row in hm["perp_ist"]]).T

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1), sharey=True)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#EFECE6")
    norm = TwoSlopeNorm(vmin=-50, vcenter=0, vmax=50)

    for ax, mat, title in [
        (ax1, M_last, "(a) Horizontal stick error vs. Local Solar Time (min)"),
        (ax2, M_ist, "(b) Horizontal stick error vs. IST Watch (min)"),
    ]:
        im = ax.imshow(mat, aspect="auto", origin="lower", cmap=cmap, norm=norm, extent=[1, 365, 6.0, 18.0])
        ax.set_xticks(M_STARTS); ax.set_xticklabels(M_LABELS)
        ax.set_yticks([6, 8, 10, 12, 14, 16, 18])
        ax.set_yticklabels(["06:00", "08:00", "10:00", "12:00", "14:00", "16:00", "18:00"])
        ax.set_title(title)
        ax.text(172, 12.0, "South wall\nself-shadow\n(no sun)", ha="center", va="center", fontsize=8.0, color="#666666", fontweight="bold")
    ax1.set_ylabel("Clock time (IST)")
    cbar = fig.colorbar(im, ax=[ax1, ax2], orientation="horizontal", fraction=0.055, pad=0.14, aspect=42)
    cbar.set_label("Dial reading error in minutes (blue = slow, red = fast; grey = wheel in self-shadow)")
    fig.savefig(PAPER / "fig3_annual_error_heatmap.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Shadow Reach / Penumbra Blur & Wall Azimuth Sensitivity
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))
    st = np.array([np.nan if r["st"] == "" else float(r["st"]) for r in daily])
    pn = np.array([np.nan if r["pn"] == "" else float(r["pn"]) for r in daily])

    ax1.plot(doys, st, color=C_HEAT, lw=2.0, label="Min stick length to reach rim (m, left)")
    ax1.axhline(0.305, color=C_SLATE, lw=1.4, ls="--", label="Carved stone axle (~0.30 m / 1 ft)")
    ax1.set_xticks(M_STARTS); ax1.set_xticklabels(M_LABELS)
    ax1.set_xlim(1, 365); ax1.set_ylim(0, 1.65)
    ax1.set_ylabel("Stick length at solar noon (m)", color=C_HEAT)
    ax1.set_title("(a) C5: Rim shadow reach & solar-disc penumbra blur")
    ax1.grid(axis="y", ls=":", alpha=0.45)

    ax1b = ax1.twinx()
    ax1b.spines["top"].set_visible(False)
    ax1b.plot(doys, pn, color=C_TEAL, lw=1.6, ls="-.", label="Rim penumbra width (cm, right)")
    ax1b.axhline(1.945, color=C_GOLD, lw=1.2, ls=":", label="1 rim bead width (1.94 cm = 3 min)")
    ax1b.set_ylim(0, 2.35)
    ax1b.set_ylabel("Penumbra / bead width (cm)", color=C_TEAL)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="lower center", frameon=True, fontsize=7.2)

    az = app["azimuth"]
    ax_deg = np.array([float(r["wall_az_offset_deg"]) for r in az])
    rms_l = np.array([float(r["core_rms_err_last_min"]) for r in az])
    rms_i = np.array([float(r["core_rms_err_ist_min"]) for r in az])
    ax2.plot(ax_deg, rms_i, color=C_HEAT, lw=2.0, marker="s", ms=5, label="Core-hour RMS vs. IST watch (min)")
    ax2.plot(ax_deg, rms_l, color=C_SLATE, lw=2.0, marker="o", ms=5, label="Core-hour RMS vs. Local Solar Time (min)")
    ax2.axhline(3.0, color=C_TEAL, lw=1.2, ls="--", label="Claimed 3-min bead precision")
    ax2.set_xlabel("South wall azimuth deviation from true East–West (°)")
    ax2.set_ylabel("08:00–16:00 RMS error (min)")
    ax2.set_ylim(0, 30)
    ax2.set_title("(b) C6: Sensitivity to temple plinth orientation (±5°)")
    ax2.legend(loc="center right", frameon=True, fontsize=7.6)
    ax2.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    fig.savefig(PAPER / "fig4_reach_penumbra_azimuth.pdf")
    plt.close(fig)
    print("All 4 vector PDF figures generated in", PAPER)


if __name__ == "__main__":
    main()
