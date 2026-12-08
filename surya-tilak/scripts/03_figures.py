#!/usr/bin/env python3
"""
Step 03: Generate 4 publication-grade vector PDF figures for ANS/SuryaTilak.

Outputs (in paper/):
  fig1_gavi_precession_and_twins.pdf
  fig2_modhera_obliquity_drift.pdf
  fig3_kolhapur_skyline_cutoff.pdf
  fig4_padma_vertical_and_arasavalli.pdf
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PAPER = ROOT / "paper"
PAPER.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 7.8,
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


def main():
    app = json.loads((DATA / "app_data.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # Fig 1: Gavi Gangadhareshwara Precession Trap (1000-2500 CE) & Twin Date Tracks
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    gp = app["gavi_precession"]
    yrs = np.array([r["year"] for r in gp])
    sh_deg = np.array([r["shift_vs_1550_deg"] for r in gp])
    sh_sun = np.array([r["shift_vs_1550_sun_diams"] for r in gp])

    ax1.axhline(0, color=C_GRAY, lw=0.9, ls="--")
    ax1.axhspan(-0.5, 0.5, color="#1B7F79", alpha=0.14, label="±0.5 solar diameter (~±0.27°)")
    ax1.plot(yrs, sh_sun, color=C_HEAT, lw=2.1, marker="o", ms=4.5, label="Makar Sankranti sunset shift vs. 1550 CE")
    for yr_t, lbl, dx, dy in [
        (1550, "1550 CE\nJan 08 (0.0x Sun)", -110, 1.3),
        (2026, "2026 CE\nJan 14 (+2.08x Sun)", -150, 1.5),
        (2500, "2500 CE\nJan 21 (+4.94x Sun)", -260, -1.1),
    ]:
        row = [r for r in gp if r["year"] == yr_t][0]
        ax1.annotate(lbl, xy=(yr_t, row["shift_vs_1550_sun_diams"]), xytext=(yr_t + dx, row["shift_vs_1550_sun_diams"] + dy),
                     fontsize=7.8, arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.9),
                     bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCC", alpha=0.92))
    ax1.set_xlim(960, 2560); ax1.set_ylim(-2.5, 6.2)
    ax1.set_xlabel("Year (CE, proleptic Gregorian)")
    ax1.set_ylabel("Sunset azimuth shift (solar diameters, 0.533°)")
    ax1.set_title("(a) S2: Sidereal Makar Sankranti drifts off fixed stone")
    ax1.legend(loc="upper left", frameon=True)
    ax1.grid(ls=":", alpha=0.45)

    # Panel B: Gavi Jan 14 vs Nov 29 exact sky track
    tr = app["tracks_2026"]["gavi"]
    p1 = tr["primary"]["pts"]; p2 = tr["twin"]["pts"]
    ax2.plot([p["az"] for p in p1], [p["el"] for p in p1], color=C_HEAT, lw=2.1, label="Primary: 14 Jan 2026 (Makar Sankranti)")
    ax2.plot([p["az"] for p in p2], [p["el"] for p in p2], color=C_TEAL, lw=1.9, ls="--", label="Symmetric Twin: 29 Nov 2026")
    ax2.axhline(5.0, color=C_GRAY, lw=0.9, ls=":", label="Reference el = 5° (diff = 0.28°)")
    ax2.set_xlabel("Solar azimuth (° clockwise from North)")
    ax2.set_ylabel("Solar elevation (°)")
    ax2.set_ylim(0, 16); ax2.set_xlim(243, 250)
    ax2.set_title("(b) S1: Twin-date sky overlap at Gavi Gangadhareshwara")
    ax2.legend(loc="upper right", frameon=True)
    ax2.grid(ls=":", alpha=0.45)
    fig.tight_layout()
    fig.savefig(PAPER / "fig1_gavi_precession_and_twins.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Modhera Sun Temple Obliquity & Tropic of Cancer Drift (1026-3000 CE)
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.8))
    mo = app["modhera_obliquity"]
    my = np.array([r["year"] for r in mo])
    ob = np.array([r["obliquity_deg"] for r in mo])
    km = np.array([r["tropic_km_south_of_modhera"] for r in mo])

    ax1.axhline(23.5835, color=C_HEAT, lw=1.6, ls="--", label="Modhera latitude (23.5835°N)")
    ax1.axhspan(23.5835 - 0.2665, 23.5835 + 0.2665, color="#F4A261", alpha=0.18, label="Solar-limb zenith graze (±0.266°)")
    ax1.plot(my, ob, color=C_SLATE, lw=2.2, marker="o", ms=4.5, label="Earth's mean obliquity ε(t) = Tropic of Cancer")
    ax1.set_xlim(980, 3050); ax1.set_ylim(23.25, 23.66)
    ax1.set_xlabel("Year (CE)"); ax1.set_ylabel("Latitude / Obliquity (°N)")
    ax1.set_title("(a) S3: Tropic of Cancer drifting south of Modhera")
    ax1.legend(loc="lower left", frameon=True, fontsize=7.5)
    ax1.grid(ls=":", alpha=0.45)

    ax2.axhspan(0, 0.2665 * 111.195, color="#1B7F79", alpha=0.13, label="Solar disc still crosses zenith (< 29.6 km)")
    ax2.plot(my, km, color=C_HEAT, lw=2.2, marker="s", ms=4.5, label="Distance of Tropic of Cancer south of Modhera")
    for yr_t, dx, dy in [(1026, 120, 4.0), (2026, -340, 5.2), (3000, -450, -5.5)]:
        r = [x for x in mo if x["year"] == yr_t][0]
        ax2.annotate(f"{yr_t} CE\n{r['tropic_km_south_of_modhera']:.1f} km", xy=(yr_t, r["tropic_km_south_of_modhera"]),
                     xytext=(yr_t + dx, r["tropic_km_south_of_modhera"] + dy), fontsize=8.0,
                     arrowprops=dict(arrowstyle="->", color=C_SLATE))
    ax2.set_xlim(980, 3050); ax2.set_ylim(0, 35)
    ax2.set_xlabel("Year (CE)"); ax2.set_ylabel("Distance south of Modhera (km)")
    ax2.set_title("(b) From 2.0 km (1026 CE) to 16.4 km (2026) to 30.5 km (3000)")
    ax2.legend(loc="upper left", frameon=True, fontsize=7.6)
    ax2.grid(ls=":", alpha=0.45)
    fig.tight_layout()
    fig.savefig(PAPER / "fig2_modhera_obliquity_drift.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Kolhapur Kiranotsav 3-Day Opposite Sweep & Skyline Cutoff
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))
    k3 = app["kolhapur_3day"]
    jf = [r for r in k3 if r["cycle"] == "Jan-Feb"]
    nv = [r for r in k3 if r["cycle"] == "Nov"]
    ax1.plot([1, 2, 3], [r["az_el5_deg"] for r in jf], color=C_HEAT, lw=2.2, marker="o", ms=6, label="Jan 31 → Feb 1 → Feb 2 (sweeps NORTH)")
    ax1.plot([1, 2, 3], [r["az_el5_deg"] for r in nv], color=C_TEAL, lw=2.2, ls="--", marker="s", ms=6, label="Nov 9 → Nov 10 → Nov 11 (sweeps SOUTH)")
    ax1.set_xticks([1, 2, 3]); ax1.set_xticklabels(["Day 1\n(Feet)", "Day 2\n(Waist)", "Day 3\n(Face)"])
    ax1.set_ylabel("Sunset azimuth at el = 5° (°)")
    ax1.set_ylim(249.6, 251.4)
    ax1.set_title("(a) S4: Opposite lateral azimuth sweep across Kiranotsav")
    ax1.legend(loc="upper center", frameon=True, fontsize=7.6)
    ax1.grid(ls=":", alpha=0.45)

    sk = app["kolhapur_skyline"]
    ang = np.array([r["horizon_angle_deg"] for r in sk])
    lost = np.array([r["minutes_lost_before_sunset"] for r in sk])
    h150 = np.array([r["equiv_bldg_height_at_150m_m"] for r in sk])
    ax2.plot(ang, lost, color=C_HEAT, lw=2.2, marker="o", ms=5, label="Sunset minutes lost (Feb 1, left)")
    ax2.axvline(5.0, color=C_SLATE, lw=1.2, ls=":", label="5° horizon = 13.1 m bldg at 150 m (22.0 min lost)")
    ax2.set_xlabel("Western skyline obstruction angle θ_h (°)")
    ax2.set_ylabel("Minutes clipped before true sunset", color=C_HEAT)
    ax2.set_xlim(0, 10.2); ax2.set_ylim(0, 48)
    ax2.set_title("(b) S4: How western buildings truncate Kiranotsav")
    ax2b = ax2.twinx()
    ax2b.spines["top"].set_visible(False)
    ax2b.plot(ang, h150, color=C_TEAL, lw=1.6, ls="--", label="Building height at 150 m west (m, right)")
    ax2b.set_ylabel("Equiv. building height at 150 m (m)", color=C_TEAL)
    ax2b.set_ylim(0, 29)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2b.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, fontsize=7.2)
    ax2.grid(ls=":", alpha=0.45)
    fig.tight_layout()
    fig.savefig(PAPER / "fig3_kolhapur_skyline_cutoff.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Padmanabhaswamy Vertical Descent vs Latitudes & Arasavalli Sunrise Axis
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))
    pd = app["padma_descent"]
    # Plot trajectories of setting sun from el=10 deg to el=0 deg (centered at az(0)=270)
    el_grid = np.linspace(0, 10, 50)
    for row, col, ls in [
        (pd[0], C_TEAL, "-"),
        (pd[2], C_GOLD, "--"),
        (pd[4], C_SLATE, "-."),
        (pd[5], C_HEAT, ":"),
    ]:
        drift = el_grid * row["lateral_drift_m_per_vert_m"]
        ax1.plot(drift, el_grid, color=col, lw=2.1, ls=ls,
                 label=f"{row['site'].split(' (')[0]} ({row['lat_deg']:.1f}°N · {row['equinox_descent_angle_deg']}°)")
    ax1.axvspan(-0.8, 0.8, color="#1B7F79", alpha=0.14, label="Narrow gopuram central window (±0.8°)")
    ax1.set_xlim(-1.0, 6.2); ax1.set_ylim(0, 10.2)
    ax1.set_xlabel("Horizontal southward azimuth drift during descent (°)")
    ax1.set_ylabel("Solar altitude above western horizon (°)")
    ax1.set_title("(a) S6: Why Padmanabhaswamy's 5-window drop needs low latitude")
    ax1.legend(loc="lower right", frameon=True, fontsize=7.3)
    ax1.grid(ls=":", alpha=0.45)

    # Panel B: Arasavalli sunrise tracks (Mar 10 vs Oct 2 vs True East 90 deg)
    ta = app["tracks_2026"]["arasavalli"]
    ap1 = ta["primary"]["pts"]; ap2 = ta["twin"]["pts"]
    ax2.axvline(90.0, color=C_GRAY, lw=1.3, ls=":", label="True East (90.0° · Equinox)")
    ax2.plot([p["az"] for p in ap1], [p["el"] for p in ap1], color=C_HEAT, lw=2.1, label="10 Mar 2026 (el=2° az 95.1°)")
    ax2.plot([p["az"] for p in ap2], [p["el"] for p in ap2], color=C_TEAL, lw=1.9, ls="--", label="02 Oct 2026 (el=2° az 94.4°)")
    ax2.axhline(2.0, color=C_GOLD, lw=1.0, ls="-.", label="Coastal horizon reference (el = 2°)")
    ax2.set_xlim(89.0, 101.0); ax2.set_ylim(0, 16)
    ax2.set_xlabel("Solar azimuth (° clockwise from North)")
    ax2.set_ylabel("Solar elevation (°)")
    ax2.set_title("(b) S5: Arasavalli recovers a ~94.7° (4.7° S-of-E) axis")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.5)
    ax2.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    fig.savefig(PAPER / "fig4_padma_vertical_and_arasavalli.pdf")
    plt.close(fig)
    print("All 4 vector PDF figures generated in", PAPER)


if __name__ == "__main__":
    main()
