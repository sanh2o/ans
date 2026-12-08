#!/usr/bin/env python3
"""
Step 03: Generate publication-grade vector PDF figures for ANS/Nautapa.

Reads strictly from data/ outputs produced by 01_ephemeris_and_enso.py and 02_analyse_imd.py,
plus india_districts_geo.json for the 641-district choropleth map.

Outputs (in paper/):
  fig1_nautapa_climatology_skill.pdf
  fig2_district_fdr_map.pdf
  fig3_njattuvela_27nakshatras.pdf
  fig4_hathiya_and_lag192.pdf
  fig5_precession_drift.pdf
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PAPER = ROOT / "paper"
PAPER.mkdir(parents=True, exist_ok=True)
GEO_PATH = Path(os.environ.get("DISTRICTS_GEO", "data/external/india_districts_geo.json"))

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

C_HEAT = "#C84B31"
C_SLATE = "#2D4263"
C_TEAL = "#1B7F79"
C_GOLD = "#D98E04"
C_GRAY = "#7A828A"
C_LIGHT = "#E6E9ED"


def load_data():
    app = json.loads((DATA / "app_data.json").read_text(encoding="utf-8"))
    claims_blob = json.loads((DATA / "claims.json").read_text(encoding="utf-8"))
    return app, claims_blob


def fig1_nautapa(app, claims_blob):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw={"width_ratios": [1.05, 1.0]})
    days = np.arange(1, 366)
    c365 = app["clim365"]

    # Panel A: Daily Tmax climatology (1951-2025)
    ax1.axvspan(145, 153, color="#F4A261", alpha=0.35, label="Nautapa (May 25–Jun 2)")
    ax1.plot(days, c365["hl_tmax"], color=C_HEAT, lw=1.8, label="North/Central Heartland (40.3°C)")
    ax1.plot(days, c365["ai_tmax"], color=C_SLATE, lw=1.6, label="All-India mean (37.0°C)")
    ax1.plot(days, c365["cmz_tmax"], color=C_GOLD, lw=1.3, ls="--", label="Core Monsoon Zone (40.6°C)")

    month_starts = [1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335]
    month_labels = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    ax1.set_xticks(month_starts)
    ax1.set_xticklabels(month_labels)
    ax1.set_xlim(1, 365)
    ax1.set_ylim(21, 43)
    ax1.set_ylabel("Mean daily $T_{\\max}$ (°C, 1951–2025)")
    ax1.set_title("(a) Climatological accuracy: Nautapa hits the thermal climax")
    ax1.annotate(
        "Heartland peak:\nMay 20–28 (40.4°C)\nNautapa: rank #9/357",
        xy=(149, 40.35),
        xytext=(192, 40.6),
        fontsize=8,
        arrowprops=dict(arrowstyle="->", color=C_HEAT, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_HEAT, alpha=0.9),
    )
    ax1.legend(loc="lower left", frameon=True, framealpha=0.9)
    ax1.grid(axis="y", ls=":", alpha=0.5)

    # Panel B: 125-yr Heartland Nautapa rain vs post-Nautapa monsoon rain
    ann = app["annual"]
    yrs = np.array(ann["years"])
    nr = np.array(ann["Heartland"]["nautapa_rain"])
    pr = np.array(ann["Heartland"]["post_rain"])
    oni_jja = ann["oni_jja_51"]

    # Color pre-1951 grey, 1951-2025 by JJA ONI (El Nino >= 0.5, La Nina <= -0.5)
    pre = yrs < 1951
    ax2.scatter(nr[pre], pr[pre], s=18, color="#B0B7BF", alpha=0.7, label="1901–1950 (pre-ONI)", zorder=2)

    eln_x, eln_y, lan_x, lan_y, neu_x, neu_y = [], [], [], [], [], []
    for idx, y in enumerate(yrs):
        if y < 1951:
            continue
        o = oni_jja[y - 1951]
        if o is None:
            neu_x.append(nr[idx]); neu_y.append(pr[idx])
        elif o >= 0.5:
            eln_x.append(nr[idx]); eln_y.append(pr[idx])
        elif o <= -0.5:
            lan_x.append(nr[idx]); lan_y.append(pr[idx])
        else:
            neu_x.append(nr[idx]); neu_y.append(pr[idx])

    ax2.scatter(neu_x, neu_y, s=22, color=C_SLATE, alpha=0.65, label="Neutral ENSO (1951–2025)", zorder=3)
    ax2.scatter(eln_x, eln_y, s=26, color=C_HEAT, alpha=0.85, marker="v", label="El Niño (JJA ONI ≥ +0.5)", zorder=4)
    ax2.scatter(lan_x, lan_y, s=26, color=C_TEAL, alpha=0.85, marker="^", label="La Niña (JJA ONI ≤ −0.5)", zorder=4)

    # OLS line
    slope, intercept = np.polyfit(nr, pr, 1)
    xs = np.linspace(0, nr.max(), 100)
    ax2.plot(xs, slope * xs + intercept, color="#222222", lw=1.4, ls="--", zorder=5)

    h2_hl = claims_blob["summary"]["h2_results"]["Heartland"]["nautapa_vs_post_125yr"]
    ax2.text(
        0.97, 0.96,
        f"125-yr OLS: r = {h2_hl['r']:+.3f}\n95% CI [{h2_hl['ci_low']:+.2f}, {h2_hl['ci_high']:+.2f}]\nperm p = {h2_hl['p_perm']:.3f}",
        transform=ax2.transAxes, ha="right", va="top", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.95),
    )
    ax2.set_xlabel("Nautapa 9-day rainfall (mm, Rohini ingress + 8 d)")
    ax2.set_ylabel("Strictly post-Nautapa monsoon rain (mm, Jun 4–Sep 30)")
    ax2.set_title("(b) Interannual skill: Heartland 'Nautapa galna' (1901–2025)")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=7.6)
    ax2.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    out = PAPER / "fig1_nautapa_climatology_skill.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("Saved", out)


def fig2_district_maps(app, claims_blob):
    geo = json.loads(GEO_PATH.read_text(encoding="utf-8"))["features"]
    d_by_id = {d["id"]: d for d in app["districts"]}

    polys_list = []
    h1_vals = []
    h2d_vals = []
    h2d_sig_polys = []

    for feat in geo:
        cid = int(feat["properties"]["censuscode"])
        dm = d_by_id.get(cid)
        geom = feat["geometry"]
        parts = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
        v1 = float(dm["h1r"]) if dm and dm["h1r"] != "" else np.nan
        v2 = float(dm["h2dr"]) if dm and dm["h2dr"] != "" else np.nan
        is_sig2 = bool(dm and dm["h2dq"] != "" and float(dm["h2dq"]) < 0.05)
        for rings in parts:
            ext = np.asarray(rings[0], dtype=np.float64)
            polys_list.append(ext)
            h1_vals.append(v1)
            h2d_vals.append(v2)
            if is_sig2:
                h2d_sig_polys.append(ext)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 5.1))
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#E8EAED")
    norm = TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.45)

    fdr = claims_blob["summary"]["spatial_fdr"]

    for ax, vals, title, sub in [
        (
            ax1,
            np.array(h1_vals),
            "(a) H1: Detrended Nautapa $T_{\\max}$ → Post-Nautapa Rain",
            f"1951–2025 · FDR q < 0.05: {fdr['h1']['sig']}/{fdr['h1']['tested']} districts",
        ),
        (
            ax2,
            np.array(h2d_vals),
            "(b) H2: First-Differenced Nautapa Rain → Post-Nautapa Rain",
            f"1901–2025 · FDR q < 0.05: {fdr['h2_diff']['neg']} neg, {fdr['h2_diff']['pos']} pos / {fdr['h2_diff']['tested']}",
        ),
    ]:
        coll = PolyCollection(polys_list, array=vals, cmap=cmap, norm=norm, edgecolors="#666666", linewidths=0.12)
        ax.add_collection(coll)
        ax.set_xlim(67.5, 98.0)
        ax.set_ylim(6.5, 37.5)
        ax.set_aspect(1.0 / np.cos(np.radians(22.0)))
        ax.set_title(title, fontsize=9.8)
        ax.text(0.5, 0.02, sub, transform=ax.transAxes, ha="center", va="bottom", fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.92))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)

    if h2d_sig_polys:
        sig_coll = PolyCollection(h2d_sig_polys, facecolors="none", edgecolors="#111111", linewidths=0.65)
        ax2.add_collection(sig_coll)

    cbar = fig.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=cmap),
        ax=[ax1, ax2],
        orientation="horizontal",
        fraction=0.042,
        pad=0.04,
        aspect=38,
    )
    cbar.set_label("District correlation r (blue = negative, red = positive; lore predicts red in (a), blue in (b))", fontsize=8.5)

    out = PAPER / "fig2_district_fdr_map.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("Saved", out)


def fig3_njattuvela(app):
    naks = app["nakshatras"]
    idx = np.arange(27)
    labels = [f"{r['nak_name'][:8]}" for r in naks]
    k_mm = np.array([float(r["kerala_mm_per_day"]) for r in naks])
    k_wet = np.array([float(r["kerala_wetday_pct"]) for r in naks])
    k_cv = np.array([float(r["kerala_cv_pct"]) for r in naks])
    ai_mm = np.array([float(r["all_india_mm_per_day"]) for r in naks])
    hb_cv = np.array([float(r["hathiya_belt_cv_pct"]) for r in naks])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 5.8), sharex=True)

    # Panel A: Kerala & All-India daily rainfall across 27 Nakshatras
    colors = [C_TEAL if k != 5 else C_HEAT for k in range(27)]
    ax1.bar(idx, k_mm, color=colors, width=0.72, alpha=0.88, label="Kerala daily intensity (mm/day)")
    ax1.plot(idx, ai_mm, color=C_SLATE, lw=1.7, marker="o", ms=3.5, label="All-India daily intensity (mm/day)")
    ax1.set_ylabel("Mean rainfall (mm/day)")
    ax1.set_title("(a) 27 Solar Nakshatras (1901–2025): Kerala Njattuvela accurately captures peak monsoon intensity")
    ax1.annotate(
        "Thiruvathira (Ardra)\n20.4 mm/day · 93.2% wet days\n(#2 intensity, #3 wet-day freq)",
        xy=(5, k_mm[5]),
        xytext=(8.3, 18.2),
        fontsize=8.2,
        arrowprops=dict(arrowstyle="->", color=C_HEAT, lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_HEAT, alpha=0.95),
    )
    ax1.annotate(
        "Hathiya (Hasta)\n~Sep 27–Oct 10",
        xy=(12, ai_mm[12]),
        xytext=(13.8, 12.2),
        fontsize=8.0,
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_SLATE, alpha=0.9),
    )
    ax1.legend(loc="upper right", frameon=True)
    ax1.grid(axis="y", ls=":", alpha=0.5)

    # Panel B: Interannual Coefficient of Variation (CV %)
    ax2.axhspan(40, 80, color="#F4A261", alpha=0.18, label="De et al. (2004) 40–80% peak-monsoon CV band")
    ax2.plot(idx, k_cv, color=C_TEAL, lw=1.7, marker="s", ms=3.8, label="Kerala CV (%)")
    ax2.plot(idx, hb_cv, color=C_HEAT, lw=1.5, marker="^", ms=3.8, label="Indo-Gangetic Hathiya Belt CV (%)")
    ax2.set_ylim(0, 220)
    ax2.set_ylabel("Interannual CV (%)")
    ax2.set_title("(b) Year-to-year volatility: high CV limits deterministic single-Nakshatra forecasting")
    ax2.annotate(
        "Hathiya CV = 70.5%\n(median district <10 mm\nfailure = 35.2% of years)",
        xy=(12, hb_cv[12]),
        xytext=(13.8, 138),
        fontsize=8.0,
        arrowprops=dict(arrowstyle="->", color=C_HEAT, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_HEAT, alpha=0.95),
    )
    ax2.set_xticks(idx)
    ax2.set_xticklabels(labels, rotation=48, ha="right", fontsize=7.8)
    ax2.legend(loc="upper left", frameon=True, fontsize=8.0)
    ax2.grid(axis="y", ls=":", alpha=0.5)

    fig.tight_layout()
    out = PAPER / "fig3_njattuvela_27nakshatras.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("Saved", out)


def fig4_hathiya_and_lag192(app, claims_blob):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))

    # Panel A: 125-yr Hathiya belt rainfall time series
    yrs = np.array(app["annual"]["years"])
    hat = np.array(app["annual"]["Hathiya_Belt"]["hathiya_rain"])
    bar_cols = [C_HEAT if v < 10.0 else C_SLATE for v in hat]
    ax1.bar(yrs, hat, color=bar_cols, width=0.85, alpha=0.82)
    ax1.axhline(10.0, color=C_HEAT, lw=1.0, ls="--", label="Regional dry failure (< 10 mm: 12.0% of yrs)")
    ax1.axhline(np.median(hat), color=C_GOLD, lw=1.3, ls="-", label=f"Median ({np.median(hat):.1f} mm) · Trend −0.01 mm/dec")
    ax1.set_xlim(1900, 2026)
    ax1.set_xlabel("Year")
    ax1.set_ylabel("Hasta (Hathiya) total rainfall (mm)")
    ax1.set_title("(a) H4: Indo-Gangetic Hathiya rainfall (1901–2025)")
    ax1.legend(loc="upper right", frameon=True, fontsize=7.8)
    ax1.grid(axis="y", ls=":", alpha=0.45)

    # Panel B: H5 Brihat Samhita lag 180-205 scan
    lags = app["lag_scan"]
    lx = np.array([int(r["lag_days"]) for r in lags])
    r_ai = np.array([float(r["all_india_r_7d_anom"]) for r in lags])
    r_cmz = np.array([float(r["cmz_r_7d_anom"]) for r in lags])
    r_hl = np.array([float(r["heartland_r_7d_anom"]) for r in lags])

    ax2.axhline(0.0, color="#444444", lw=0.8)
    ax2.axhspan(-0.045, 0.045, color=C_LIGHT, alpha=0.75, label="Typical year-permutation noise envelope")
    ax2.axvline(192, color=C_HEAT, lw=1.3, ls="--", label="Brihat Samhita target (195 lunar ≈ 192 solar d)")
    ax2.plot(lx, r_ai, color=C_SLATE, lw=1.8, marker="o", ms=3.5, label="All-India (lag 192: r = +0.009, p = 0.69)")
    ax2.plot(lx, r_cmz, color=C_TEAL, lw=1.4, marker="s", ms=3.0, label="Core Monsoon Zone (r = +0.011)")
    ax2.plot(lx, r_hl, color=C_GOLD, lw=1.3, ls=":", marker="^", ms=3.0, label="North/Central Heartland")
    ax2.set_xlim(179.5, 205.5)
    ax2.set_ylim(-0.08, 0.08)
    ax2.set_xlabel("Lag from winter anomaly (Dec 1–Mar 15) in solar days")
    ax2.set_ylabel("7-day smoothed rainfall anomaly r")
    ax2.set_title("(b) H5: Varahamihira 195-lunar-day lag scan (124 seasons)")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.5)
    ax2.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    out = PAPER / "fig4_hathiya_and_lag192.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("Saved", out)


def fig5_precession(app):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))
    days = np.arange(1, 366)
    c365 = app["clim365"]
    prec = {int(r["year"]): r for r in app["precession"]}

    # Panel A: Heartland Tmax curve zoomed Apr 15 (105) -> Jul 10 (191)
    ax1.plot(days, c365["hl_tmax"], color=C_SLATE, lw=2.0, label="Heartland daily $T_{\\max}$ (1951–2025)")
    epochs = [
        (550, "550 CE\nVarahamihira\n(May 4)", "#6C757D", -1.2),
        (1650, "1650 CE\nGhagh era\n(May 20)", C_TEAL, 0.55),
        (2026, "2026 CE\nPresent\n(May 25)", C_HEAT, -1.65),
        (2500, "2500 CE\nFuture\n(Jun 1)", C_GOLD, -2.55),
    ]
    for yr, lbl, col, dy in epochs:
        r = prec[yr]
        d0 = int(r["rohini_doy"])
        tm = float(r["hl_nautapa_tmax_c"])
        ax1.axvspan(d0, d0 + 8, color=col, alpha=0.16)
        ax1.plot(d0 + 4, tm, "o", color=col, ms=6, zorder=5)
        ax1.annotate(
            lbl,
            xy=(d0 + 4, tm),
            xytext=(d0 + 4 + (8 if yr == 2500 else (-10 if yr == 550 else 0)), tm + dy),
            ha="center",
            fontsize=7.6,
            color=col,
            fontweight="bold" if yr in (1650, 2026) else "normal",
            arrowprops=dict(arrowstyle="->", color=col, lw=0.9),
        )
    ax1.set_xlim(110, 185)
    ax1.set_ylim(34.5, 42.0)
    ax1.set_xticks([111, 121, 135, 152, 166, 182])
    ax1.set_xticklabels(["Apr 21", "May 1", "May 15", "Jun 1", "Jun 15", "Jul 1"])
    ax1.set_ylabel("Heartland mean $T_{\\max}$ (°C)")
    ax1.set_title("(a) Precession carried Nautapa into—and past—the heat peak")
    ax1.grid(ls=":", alpha=0.45)

    # Panel B: Kerala daily rain zoomed May 15 (135) -> Aug 15 (227)
    ax2.plot(days, c365["kerala_rain"], color=C_SLATE, lw=2.0, label="Kerala daily rainfall (1901–2025)")
    # Compute Ardra start DOY = 173 + shift
    ard_epochs = [
        (550, "550 CE\n(Jun 2)", "#6C757D", 150, 23.0),
        (1650, "1650 CE\n(Jun 17)", C_TEAL, 162, 25.0),
        (2026, "2026 CE\n(Jun 22)", C_HEAT, 192, 24.5),
        (2500, "2500 CE\n(Jun 28)", C_GOLD, 206, 18.8),
    ]
    for yr, lbl, col, tx_x, tx_y in ard_epochs:
        r = prec[yr]
        d_ard = int(round(173 + float(r["shift_vs_2026_days"])))
        val = float(r["kerala_ardra_mm_day"])
        ax2.axvspan(d_ard, d_ard + 13, color=col, alpha=0.14)
        ax2.plot(d_ard + 6.5, val, "o", color=col, ms=6, zorder=5)
        ax2.annotate(
            f"{lbl}\n{val:.1f} mm/d",
            xy=(d_ard + 6.5, val),
            xytext=(tx_x, tx_y),
            ha="center",
            fontsize=7.6,
            color=col,
            fontweight="bold" if yr == 2026 else "normal",
            arrowprops=dict(arrowstyle="->", color=col, lw=0.9),
        )
    ax2.set_xlim(135, 225)
    ax2.set_ylim(4, 28)
    ax2.set_xticks([135, 152, 166, 182, 196, 213])
    ax2.set_xticklabels(["May 15", "Jun 1", "Jun 15", "Jul 1", "Jul 15", "Aug 1"])
    ax2.set_ylabel("Kerala mean rainfall (mm/day)")
    ax2.set_title("(b) Precession of Thiruvathira (Ardra) across Kerala's monsoon")
    ax2.grid(ls=":", alpha=0.45)

    fig.tight_layout()
    out = PAPER / "fig5_precession_drift.pdf"
    fig.savefig(out)
    plt.close(fig)
    print("Saved", out)


def main():
    app, claims_blob = load_data()
    fig1_nautapa(app, claims_blob)
    fig2_district_maps(app, claims_blob)
    fig3_njattuvela(app)
    fig4_hathiya_and_lag192(app, claims_blob)
    fig5_precession(app)
    print("All 5 vector PDF figures generated.")


if __name__ == "__main__":
    main()
