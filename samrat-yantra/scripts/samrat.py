#!/usr/bin/env python3
"""Samrat Yantra (Jaipur) shadow model, 2026.  Standard library only.

v2 (5 Dec 2026): adds Kaye (1918) dimensions and a sensitivity block.

Tests popular claims: shadow speed ~1 mm/s, "accurate to 2 seconds",
penumbra "30 mm" / "6-7 seconds", and the sundial-to-IST conversion.

Inputs : ../data/horizons-jaipur-2026.txt (NASA/JPL Horizons, DE441, airless)
Outputs: ../data/samrat-2026.csv, ../data/penumbra-profile.csv,
         ../data/samrat-summary.json
Run    : python3 scripts/samrat.py   (from the Rajasthan folder)
"""
import csv, json, math, os, datetime as dt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")

# --- Site and instrument (ICOMOS evaluation 2010, WHC nomination 1338) ---
LAT, LON = 26.9247, 75.8244          # deg N, deg E (site reference)
IST_MERIDIAN = 82.5                  # deg E
HYPOTENUSE = 50.1                    # m, gnomon edge
HEIGHT_TOTAL = 22.6                  # m, incl. 3.5 m below ground
BELOW_GROUND = 3.5                   # m
R_QUADRANT = 15.15                   # m, quadrant scale radius
SCALE_STEP_S = 2.0                   # s, finest graduation
LIMB_U = 0.60                        # linear limb-darkening coeff., visible band (assumption)
FT = 0.3048
# Kaye (1918), p. 36 table, Jaipur large Samrat: heights AC" and AC, base BC, hypotenuse AB, radius, quadrant width, angle
KAYE = dict(AC2_ft=89 + 9/12, AC_ft=75 + 3/12, BC_ft=146 + 11/12, AB_ft=174.0, R_ft=49 + 10/12, GE_ft=9 + 3.25/12, angle_deg=26 + 53/60)

def sun_usno(jd):
    """USNO low-precision Sun: returns (decl deg, EoT minutes, distance AU)."""
    d = jd - 2451545.0
    g = math.radians((357.529 + 0.98560028 * d) % 360)
    q = (280.459 + 0.98564736 * d) % 360
    L = math.radians((q + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g)) % 360)
    R = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2 * g)
    e = math.radians(23.439 - 0.00000036 * d)
    ra = math.degrees(math.atan2(math.cos(e) * math.sin(L), math.cos(L))) % 360
    dec = math.degrees(math.asin(math.sin(e) * math.sin(L)))
    eot = ((q - ra + 180) % 360 - 180) * 4.0          # minutes, apparent - mean
    return dec, eot, R

def occulted_fraction(x, u, n=4000):
    """Fraction of a limb-darkened disc (radius 1) visible beyond a straight
    edge at position x (-1 = disc fully hidden, +1 = fully visible)."""
    if x <= -1: return 0.0
    if x >= 1: return 1.0
    def strip(y):                     # intensity integrated along a chord at y
        h = math.sqrt(max(0.0, 1 - y * y)); s = 0.0; m = 200
        for k in range(m):
            z = -h + (k + 0.5) * 2 * h / m
            mu = math.sqrt(max(0.0, 1 - y * y - z * z))
            s += (1 - u * (1 - mu)) * 2 * h / m
        return s
    tot = vis = 0.0
    for k in range(n):
        y = -1 + (k + 0.5) * 2 / n
        w = strip(y) * 2 / n
        tot += w
        if y < x: vis += w
    return vis / tot

def crossing(level, u):
    lo, hi = -1.0, 1.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if occulted_fraction(mid, u, 800) < level: lo = mid
        else: hi = mid
    return (lo + hi) / 2

def main():
    # Horizons: date, RA, Dec, angular diameter (arcsec), local apparent hour angle (h) at 06:30 UT = 12:00 IST
    hz = {}
    with open(os.path.join(DATA, "horizons-jaipur-2026.txt")) as f:
        on = False
        for line in f:
            if line.startswith("$$SOE"): on = True; continue
            if line.startswith("$$EOE"): break
            if on and line.strip():
                p = line.split()
                date = dt.datetime.strptime(p[0], "%Y-%b-%d").date()
                ra, dec, diam, ha = (float(t) for t in p[-4:])   # last four columns; flag columns vary
                hz[date] = dict(dec=dec, diam=diam, ha=ha)

    # Edge-profile widths (fractions of the disc diameter) for uniform and limb-darkened discs
    widths = {}
    for name, u in (("uniform", 0.0), ("limb_darkened", LIMB_U)):
        w10 = (crossing(0.9, u) - crossing(0.1, u)) / 2
        w25 = (crossing(0.75, u) - crossing(0.25, u)) / 2
        dx = 0.01
        slope = (occulted_fraction(dx, u, 4000) - occulted_fraction(-dx, u, 4000)) / (2 * dx)  # per disc radius
        widths[name] = dict(w10_90=round(w10, 4), w25_75=round(w25, 4), centre_slope_per_radius=round(slope, 4))
    prof = [(x / 50, occulted_fraction(x / 50, 0.0, 800), occulted_fraction(x / 50, LIMB_U, 800))
            for x in range(-50, 51)]
    with open(os.path.join(DATA, "penumbra-profile.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["edge_position_disc_radii", "visible_uniform", "visible_limb_darkened"])
        for r in prof: w.writerow([f"{r[0]:.2f}", f"{r[1]:.4f}", f"{r[2]:.4f}"])

    rows = []; diffs_ha = []; diffs_diam = []
    day0 = dt.date(2026, 1, 1)
    for i in range(365):
        date = day0 + dt.timedelta(days=i)
        jd = 2451545.0 + (dt.datetime(date.year, date.month, date.day, 6, 30) - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400
        dec, eot, R = sun_usno(jd)
        diam_deg = 2 * 0.2666 / R                     # apparent diameter
        # Local apparent solar time at 12:00 IST
        lat_min = 12 * 60 - (IST_MERIDIAN - LON) * 4 + eot
        ha_model_h = (lat_min - 720) / 60
        h = hz.get(date)
        if h: lat_min = 720 + h["ha"] * 60          # use Horizons hour angle for the published table
        if h:
            diffs_ha.append((ha_model_h - h["ha"]) * 3600)
            diffs_diam.append(diam_deg * 3600 - h["diam"])
            dec_use, diam_use = h["dec"], h["diam"] / 3600
        else:
            dec_use, diam_use = dec, diam_deg
        full_s = diam_use / math.cos(math.radians(dec_use)) / 15 * 3600   # seconds of time
        full_mm = R_QUADRANT * math.radians(diam_use) / math.cos(math.radians(dec_use)) * 1000
        hour, remainder = divmod(round(lat_min * 60) % 86400, 3600)
        minute, second = divmod(remainder, 60)
        rows.append(dict(
            date=date.isoformat(), declination_deg=round(dec_use, 4), sun_diameter_arcsec=round(diam_use * 3600, 2),
            penumbra_full_s=round(full_s, 1), penumbra_full_mm=round(full_mm, 1),
            visible_edge_10_90_s=round(full_s * widths["limb_darkened"]["w10_90"], 1),
            visible_edge_25_75_s=round(full_s * widths["limb_darkened"]["w25_75"], 1),
            dial_minus_IST_min=round(lat_min - 720, 2),
            dial_reading_at_IST_noon=f"{hour:02d}:{minute:02d}:{second:02d}"))
    with open(os.path.join(DATA, "samrat-2026.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    omega = 2 * math.pi / 86400
    rise = HYPOTENUSE * math.sin(math.radians(LAT))
    base = HYPOTENUSE * math.cos(math.radians(LAT))
    pf = [r["penumbra_full_s"] for r in rows]; pmm = [r["penumbra_full_mm"] for r in rows]
    off = [r["dial_minus_IST_min"] for r in rows]
    rms = lambda a: math.sqrt(sum(x * x for x in a) / len(a))
    summary = {
        "geometry_check": {"hypotenuse_m": HYPOTENUSE, "rise_from_slope_m": round(rise, 2),
                           "published_total_height_m": HEIGHT_TOTAL, "base_length_m": round(base, 2),
                           "height_above_ground_m": round(HEIGHT_TOTAL - BELOW_GROUND, 1)},
        "shadow_speed_mm_per_s": round(R_QUADRANT * omega * 1000, 3),
        "shadow_speed_cm_per_min": round(R_QUADRANT * omega * 6000, 2),
        "scale_step_mm": round(R_QUADRANT * omega * 1000 * SCALE_STEP_S, 2),
        "penumbra_full_s_range": [min(pf), max(pf)], "penumbra_full_mm_range": [min(pmm), max(pmm)],
        "penumbra_full_in_scale_steps": [round(min(pf) / SCALE_STEP_S), round(max(pf) / SCALE_STEP_S)],
        "edge_widths_fraction_of_full": widths,
        "visible_edge_10_90_s_range": [min(r["visible_edge_10_90_s"] for r in rows), max(r["visible_edge_10_90_s"] for r in rows)],
        "visible_edge_25_75_s_range": [min(r["visible_edge_25_75_s"] for r in rows), max(r["visible_edge_25_75_s"] for r in rows)],
        "brightness_change_per_2s_mark_at_centre_pct": [round(100 * widths["limb_darkened"]["centre_slope_per_radius"] * 2 * SCALE_STEP_S / x, 2) for x in (max(pf), min(pf))],
        "radius_where_full_penumbra_is_30mm_m": round(0.030 / math.radians(min(pf) * 15 / 3600), 2),
        "claimed_6_7_marks_equals_s": [6 * SCALE_STEP_S, 7 * SCALE_STEP_S],
        "dial_minus_IST_min_range": [min(off), max(off)],
        "dial_minus_IST_dates": {"most_behind": rows[off.index(min(off))]["date"], "least_behind": rows[off.index(max(off))]["date"]},
        "longitude_offset_min": round((IST_MERIDIAN - LON) * 4, 2),
        "validation_vs_horizons": {"n_days": len(diffs_ha), "hour_angle_rms_s": round(rms(diffs_ha), 2),
                                   "hour_angle_max_abs_s": round(max(abs(x) for x in diffs_ha), 2),
                                   "sun_diameter_rms_arcsec": round(rms(diffs_diam), 2)},
        "assumptions": {"limb_darkening_u": LIMB_U, "site_lat_lon": [LAT, LON],
                        "note": "Penumbra widths use Horizons declination and diameter; clock conversion uses Horizons hour angle. The USNO equation of time supplies the cross-check."},
    }
    # ---- Sensitivity ----
    sens = {}
    full_mean = sum(pf) / len(pf)
    sens["limb_darkening_u"] = {}
    for u in (0.0, 0.4, 0.5, 0.6, 0.7, 0.8):
        w10 = (crossing(0.9, u) - crossing(0.1, u)) / 2
        w25 = (crossing(0.75, u) - crossing(0.25, u)) / 2
        sl = (occulted_fraction(0.01, u, 4000) - occulted_fraction(-0.01, u, 4000)) / 0.02
        sens["limb_darkening_u"][str(u)] = dict(edge_10_90_s=round(full_mean * w10, 1), edge_25_75_s=round(full_mean * w25, 1),
                                                pct_per_2s_mark_at_centre=round(100 * sl * 2 * SCALE_STEP_S / full_mean, 2))
    sens["quadrant_radius_m"] = {f"{r:.3f}": dict(speed_mm_s=round(r * omega * 1000, 3), full_penumbra_mm=[round(r * math.radians(min(pf) * 15 / 3600) * 1000, 1), round(r * math.radians(max(pf) * 15 / 3600) * 1000, 1)])
                                 for r in (R_QUADRANT, KAYE["R_ft"] * FT)}
    sens["longitude_plus_minus_10_arcsec_effect_s"] = round(10 / 3600 * 4 * 60, 2)
    # Sharma (via Perlus): perceived penumbra "as wide as 3 cm or more" -> which part of the brightness ramp is that?
    half_s = 0.015 / (R_QUADRANT * omega)          # +-15 mm in seconds
    x = half_s / (full_mean / 2)                    # in disc radii
    lo, hi = occulted_fraction(-x, LIMB_U, 4000), occulted_fraction(x, LIMB_U, 4000)
    sens["sharma_3cm_check"] = dict(half_width_s=round(half_s, 1), brightness_band_pct=[round(100 * lo, 1), round(100 * hi, 1)])
    # Kaye vs ICOMOS geometry
    k = KAYE
    sens["kaye_vs_icomos"] = dict(
        kaye_AC2_m=round(k["AC2_ft"] * FT, 2), kaye_AC_m=round(k["AC_ft"] * FT, 2), kaye_BC_m=round(k["BC_ft"] * FT, 2),
        kaye_AB_m=round(k["AB_ft"] * FT, 2), kaye_R_m=round(k["R_ft"] * FT, 3), kaye_GE_m=round(k["GE_ft"] * FT, 2),
        kaye_AC_BC_angle_deg=round(math.degrees(math.atan(k["AC_ft"] / k["BC_ft"])), 2),
        kaye_hypot_from_AC_BC_m=round(math.hypot(k["AC_ft"], k["BC_ft"]) * FT, 2),
        icomos_height_m=HEIGHT_TOTAL, icomos_hypotenuse_m=HYPOTENUSE, icomos_radius_m=R_QUADRANT)
    summary["sensitivity"] = sens
    with open(os.path.join(DATA, "samrat-summary.json"), "w") as f: json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
