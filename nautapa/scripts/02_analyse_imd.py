#!/usr/bin/env python3
"""
Step 02: 125-Year IMD Empirical Audit of Traditional Indian Monsoon Lore (H1-H6).

Reads:
  $HYDRODATA_DIR/imd_rain/rain_1901.bin .. rain_2025.bin   (0.25 deg daily rain)
  $HYDRODATA_DIR/imd_temp/tmax_1951.bin .. tmax_2025.bin   (1.0 deg daily Tmax)
  $HYDRODATA_DIR/imd_temp/tmin_1951.bin .. tmin_2025.bin   (1.0 deg daily Tmin)
  $DISTRICTS_DIR/results/districts_meta.json
  $DISTRICTS_DIR/web/data/india_districts_geo.json
  data/nakshatra_ingress_1901_2026.csv
  data/precession_epochs.csv
  data/oni_annual.csv

Outputs:
  data/annual_series.csv              1901-2025 annual metrics (All-India, CMZ, Heartland, Kerala, Hathiya Belt, ONI)
  data/nakshatra_climatology.csv      27 solar Nakshatras (1901-2025) for All-India, Kerala, CMZ, Heartland, Hathiya Belt
  data/district_results.csv           All 641 districts: H1/H2 correlations, p/q-values, H4 Hathiya stats & trends
  data/lag192_scan.csv                H5 Brihat Samhita lag 180-205 day scan & seasonal correlation
  data/precession_alignment.csv       H6 Precession-shifted Nautapa Tmax & Ardra rainfall (550-2500 CE)
  data/claims.json                    SHA-256 traceable Claim Ledger for every number in paper & app
  data/app_data.json                  Compact payload for offline interactive web app
"""
from __future__ import annotations

import calendar
import csv
import json
import os
import math
from pathlib import Path
from typing import Any

import numpy as np
from matplotlib.path import Path as MplPath
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
HYDRO = Path(os.environ.get("HYDRODATA_DIR", "data/external/hydrodata"))
TERA_MW = Path(os.environ.get("DISTRICTS_DIR", "data/external/districts"))

RAIN_LATS = 6.5 + np.arange(129) * 0.25
RAIN_LONS = 66.5 + np.arange(135) * 0.25
TEMP_LATS = 7.5 + np.arange(31) * 1.0
TEMP_LONS = 67.5 + np.arange(31) * 1.0

RAIN_YEARS = list(range(1901, 2026))  # 125 years
TEMP_YEARS = list(range(1951, 2026))  # 75 years
SEED = 20261208
N_BOOT = 10000
N_PERM = 10000

HEARTLAND_STATES = {
    "Uttar Pradesh",
    "Madhya Pradesh",
    "Rajasthan",
    "Bihar",
    "Haryana",
    "NCT of Delhi",
    "Chhattisgarh",
    "Jharkhand",
}
HATHIYA_STATES = {
    "Uttar Pradesh",
    "Bihar",
    "Jharkhand",
    "Madhya Pradesh",
    "West Bengal",
}

STATE_TO_REGION = {
    "Jammu & Kashmir": "Himalayan/North",
    "Himachal Pradesh": "Himalayan/North",
    "Uttarakhand": "Himalayan/North",
    "Sikkim": "Himalayan/North",
    "Arunanchal Pradesh": "Himalayan/North",
    "Punjab": "Indo-Gangetic Plain",
    "Haryana": "Indo-Gangetic Plain",
    "Chandigarh": "Indo-Gangetic Plain",
    "NCT of Delhi": "Indo-Gangetic Plain",
    "Uttar Pradesh": "Indo-Gangetic Plain",
    "Bihar": "Indo-Gangetic Plain",
    "West Bengal": "Indo-Gangetic Plain",
    "Rajasthan": "Arid/Semi-Arid West",
    "Gujarat": "Arid/Semi-Arid West",
    "Daman & Diu": "Arid/Semi-Arid West",
    "Dadara & Nagar Havelli": "Arid/Semi-Arid West",
    "Madhya Pradesh": "Central Highlands",
    "Chhattisgarh": "Central Highlands",
    "Jharkhand": "Central Highlands",
    "Maharashtra": "Peninsular/Deccan",
    "Goa": "Peninsular/Deccan",
    "Andhra Pradesh": "Peninsular/Deccan",
    "Karnataka": "Peninsular/Deccan",
    "Kerala": "Peninsular/Deccan",
    "Tamil Nadu": "Peninsular/Deccan",
    "Puducherry": "Peninsular/Deccan",
    "Lakshadweep": "Peninsular/Deccan",
    "Odisha": "East/Northeast & Islands",
    "Assam": "East/Northeast & Islands",
    "Meghalaya": "East/Northeast & Islands",
    "Manipur": "East/Northeast & Islands",
    "Mizoram": "East/Northeast & Islands",
    "Nagaland": "East/Northeast & Islands",
    "Tripura": "East/Northeast & Islands",
    "Andaman & Nicobar Island": "East/Northeast & Islands",
}


# ---------------------------------------------------------------------------
# Statistical Helpers
# ---------------------------------------------------------------------------

def pearson_boot_perm(
    x: np.ndarray, y: np.ndarray, rng: np.random.Generator, n_boot: int = N_BOOT, n_perm: int = N_PERM
) -> dict[str, Any]:
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[mask].astype(np.float64), y[mask].astype(np.float64)
    n = len(xv)
    if n < 6 or np.std(xv) == 0 or np.std(yv) == 0:
        return {"n": int(n), "r": None, "p_asym": None, "p_perm": None, "ci_low": None, "ci_high": None, "rho": None, "p_rho": None}
    r_obs = float(np.corrcoef(xv, yv)[0, 1])
    _, p_asym = stats.pearsonr(xv, yv)
    rho_obs, p_rho = stats.spearmanr(xv, yv)

    # Vectorized bootstrap in chunks
    idx = rng.integers(0, n, size=(n_boot, n))
    xb = xv[idx]
    yb = yv[idx]
    xb_c = xb - xb.mean(axis=1, keepdims=True)
    yb_c = yb - yb.mean(axis=1, keepdims=True)
    denom = np.sqrt((xb_c ** 2).sum(axis=1) * (yb_c ** 2).sum(axis=1))
    rb = np.where(denom > 0, (xb_c * yb_c).sum(axis=1) / denom, np.nan)
    ci_low, ci_high = np.nanpercentile(rb, [2.5, 97.5])

    # Vectorized permutation null (two-sided)
    xc = xv - xv.mean()
    yc = yv - yv.mean()
    norm_xy = math.sqrt(float(np.sum(xc ** 2) * np.sum(yc ** 2)))
    perm_ge = 0
    batch = 2000
    for start in range(0, n_perm, batch):
        b = min(batch, n_perm - start)
        keys = rng.random((b, n))
        order = np.argsort(keys, axis=1)
        yp = yc[order]
        rp = (yp @ xc) / norm_xy
        perm_ge += int(np.sum(np.abs(rp) >= abs(r_obs) - 1e-12))
    p_perm = (perm_ge + 1) / (n_perm + 1)

    return {
        "n": int(n),
        "r": round(r_obs, 4),
        "p_asym": round(float(p_asym), 6),
        "p_perm": round(float(p_perm), 6),
        "ci_low": round(float(ci_low), 4),
        "ci_high": round(float(ci_high), 4),
        "rho": round(float(rho_obs), 4),
        "p_rho": round(float(p_rho), 6),
    }


def partial_corr(
    x: np.ndarray, y: np.ndarray, covs: list[np.ndarray], rng: np.random.Generator
) -> dict[str, Any]:
    mask = np.isfinite(x) & np.isfinite(y)
    for c in covs:
        mask &= np.isfinite(c)
    xv = x[mask].astype(np.float64)
    yv = y[mask].astype(np.float64)
    Z = np.column_stack([np.ones(len(xv))] + [c[mask].astype(np.float64) for c in covs])
    bx, _, _, _ = np.linalg.lstsq(Z, xv, rcond=None)
    by, _, _, _ = np.linalg.lstsq(Z, yv, rcond=None)
    rx = xv - Z @ bx
    ry = yv - Z @ by
    res = pearson_boot_perm(rx, ry, rng)
    # Adjust df for asymptotic p
    n = len(xv)
    k = len(covs)
    r = res["r"]
    if r is not None and n - k - 2 > 0 and abs(r) < 1.0:
        t_stat = r * math.sqrt((n - k - 2) / (1.0 - r * r))
        res["p_partial_t"] = round(float(2.0 * stats.t.sf(abs(t_stat), df=n - k - 2)), 6)
    return res


def loocv_rmse_linear(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[mask].astype(np.float64), y[mask].astype(np.float64)
    n = len(xv)
    err_clim = []
    err_lin = []
    for i in range(n):
        tr = np.arange(n) != i
        mu = yv[tr].mean()
        err_clim.append(yv[i] - mu)
        slope, intercept = np.polyfit(xv[tr], yv[tr], 1)
        err_lin.append(yv[i] - (slope * xv[i] + intercept))
    rmse_clim = float(np.sqrt(np.mean(np.square(err_clim))))
    rmse_lin = float(np.sqrt(np.mean(np.square(err_lin))))
    skill = 1.0 - (rmse_lin / rmse_clim)
    return {
        "n": int(n),
        "rmse_clim": round(rmse_clim, 2),
        "rmse_model": round(rmse_lin, 2),
        "rmse_skill_pct": round(100.0 * skill, 2),
    }


def mann_kendall_theil_sen(years: np.ndarray, values: np.ndarray) -> dict[str, Any]:
    mask = np.isfinite(values)
    x = values[mask].astype(np.float64)
    t = years[mask].astype(np.float64)
    n = len(x)
    if n < 10:
        return {"n": int(n), "z": None, "p": None, "slope_decade": None}
    diff = x[None, :] - x[:, None]
    iu = np.triu_indices(n, k=1)
    s_val = float(np.sum(np.sign(diff[iu])))
    _, counts = np.unique(x, return_counts=True)
    ties = counts[counts > 1]
    tie_term = float(np.sum(ties * (ties - 1) * (2 * ties + 5)))
    var_s = (n * (n - 1) * (2 * n + 5) - tie_term) / 18.0
    if var_s <= 0:
        z = 0.0
    elif s_val > 0:
        z = (s_val - 1.0) / math.sqrt(var_s)
    elif s_val < 0:
        z = (s_val + 1.0) / math.sqrt(var_s)
    else:
        z = 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    dt = t[None, :] - t[:, None]
    slope_dec = float(np.median(diff[iu] / dt[iu]) * 10.0)
    return {"n": int(n), "z": round(z, 3), "p": round(p, 6), "slope_decade": round(slope_dec, 3)}


def benjamini_hochberg(pvals: list[float | None]) -> list[float | None]:
    valid = [i for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    out: list[float | None] = [None] * len(pvals)
    m = len(valid)
    if m == 0:
        return out
    order = sorted(valid, key=lambda i: float(pvals[i]))  # type: ignore[arg-type]
    raw_q = [m * float(pvals[i]) / (rank + 1) for rank, i in enumerate(order)]  # type: ignore[arg-type]
    run_min = 1.0
    for rank in range(m - 1, -1, -1):
        run_min = min(run_min, raw_q[rank])
        out[order[rank]] = round(min(1.0, max(0.0, run_min)), 6)
    return out


# ---------------------------------------------------------------------------
# Grid-to-District Polygon Mapping (Pure NumPy + matplotlib.path.Path)
# ---------------------------------------------------------------------------

def feature_contains_points(geom: dict[str, Any], pts_lonlat: np.ndarray) -> np.ndarray:
    """Return boolean mask of length len(pts_lonlat) for GeoJSON Polygon/MultiPolygon."""
    gtype = geom["type"]
    polys = [geom["coordinates"]] if gtype == "Polygon" else geom["coordinates"]
    inside = np.zeros(len(pts_lonlat), dtype=bool)
    for rings in polys:
        ext = np.asarray(rings[0], dtype=np.float64)
        minx, miny = ext[:, 0].min(), ext[:, 1].min()
        maxx, maxy = ext[:, 0].max(), ext[:, 1].max()
        cand = (
            (pts_lonlat[:, 0] >= minx)
            & (pts_lonlat[:, 0] <= maxx)
            & (pts_lonlat[:, 1] >= miny)
            & (pts_lonlat[:, 1] <= maxy)
        )
        if not np.any(cand):
            continue
        sub = MplPath(ext).contains_points(pts_lonlat[cand])
        if len(rings) > 1 and np.any(sub):
            for hole in rings[1:]:
                h_in = MplPath(np.asarray(hole, dtype=np.float64)).contains_points(pts_lonlat[cand])
                sub &= ~h_in
        idx = np.nonzero(cand)[0]
        inside[idx[sub]] = True
    return inside


def build_mappings() -> tuple[
    list[dict[str, Any]],
    np.ndarray,
    np.ndarray,
    sparse.csr_matrix,
    sparse.csr_matrix,
    dict[str, np.ndarray],
    dict[str, np.ndarray],
]:
    print("Building grid-to-district and regional weight matrices...")
    meta = json.loads((TERA_MW / "results/districts_meta.json").read_text())["districts"]
    geo = json.loads((TERA_MW / "web/data/india_districts_geo.json").read_text())["features"]
    assert len(meta) == len(geo) == 641

    # Valid rain mask: require >=90% non-missing days in sample years AND >=120/125 nonzero annual totals
    # (filters out 65 sparse-gauge border cells where IMD zero-filled missing early decades).
    rain_valid = np.ones((129, 135), dtype=bool)
    nz_years = np.zeros((129, 135), dtype=np.int32)
    for y in RAIN_YEARS:
        arr = np.fromfile(HYDRO / "imd_rain" / f"rain_{y}.bin", dtype="<f4").reshape(-1, 129, 135)
        if y in (1901, 1951, 1980, 2000, 2025):
            rain_valid &= (arr >= 0.0).mean(axis=0) >= 0.90
        nz_years += (np.where(arr >= 0.0, arr, 0.0).sum(axis=0) > 1.0)
    rain_valid &= (nz_years >= 120)

    # Valid temp mask
    temp_valid_yrs = np.zeros((31, 31), dtype=np.int32)
    for y in TEMP_YEARS:
        tx = np.fromfile(HYDRO / "imd_temp" / f"tmax_{y}.bin", dtype="<f4").reshape(-1, 31, 31)
        tn = np.fromfile(HYDRO / "imd_temp" / f"tmin_{y}.bin", dtype="<f4").reshape(-1, 31, 31)
        vt = ((tx < 90.0) & (tx > -50.0) & (tn < 90.0) & (tn > -50.0) & (tx >= tn)).sum(axis=0)
        temp_valid_yrs += vt >= 330
    temp_valid_70 = temp_valid_yrs >= 70
    temp_valid_30 = temp_valid_yrs >= 30

    r_lon_g, r_lat_g = np.meshgrid(RAIN_LONS, RAIN_LATS)
    r_valid_idx = np.nonzero(rain_valid.ravel())[0]
    r_pts_lonlat = np.column_stack([r_lon_g.ravel()[r_valid_idx], r_lat_g.ravel()[r_valid_idx]])

    t_lon_g, t_lat_g = np.meshgrid(TEMP_LONS, TEMP_LATS)
    t_valid_70_idx = np.nonzero(temp_valid_70.ravel())[0]
    t_pts_70 = np.column_stack([t_lon_g.ravel()[t_valid_70_idx], t_lat_g.ravel()[t_valid_70_idx]])
    t_valid_30_idx = np.nonzero(temp_valid_30.ravel())[0]
    t_pts_30 = np.column_stack([t_lon_g.ravel()[t_valid_30_idx], t_lat_g.ravel()[t_valid_30_idx]])

    n_dist = len(meta)
    r_rows, r_cols, r_vals = [], [], []
    t_rows, t_cols, t_vals = [], [], []

    for d_idx, (dm, feat) in enumerate(zip(meta, geo)):
        geom = feat["geometry"]
        clat, clon = float(dm["centroid_lat"]), float(dm["centroid_lon"])

        in_r = feature_contains_points(geom, r_pts_lonlat)
        if np.any(in_r):
            cids = r_valid_idx[in_r]
        else:
            dists = np.hypot(r_pts_lonlat[:, 0] - clon, r_pts_lonlat[:, 1] - clat)
            best = int(np.argmin(dists))
            cids = np.array([r_valid_idx[best]]) if dists[best] <= 0.75 else np.array([], dtype=int)
        if len(cids) > 0:
            w = 1.0 / len(cids)
            for cid in cids:
                r_rows.append(d_idx)
                r_cols.append(int(cid))
                r_vals.append(w)

        in_t = feature_contains_points(geom, t_pts_70)
        if np.any(in_t):
            tcids = t_valid_70_idx[in_t]
        else:
            d70 = np.hypot(t_pts_70[:, 0] - clon, t_pts_70[:, 1] - clat)
            b70 = int(np.argmin(d70))
            if d70[b70] <= 1.5:
                tcids = np.array([t_valid_70_idx[b70]])
            else:
                d30 = np.hypot(t_pts_30[:, 0] - clon, t_pts_30[:, 1] - clat)
                b30 = int(np.argmin(d30))
                tcids = np.array([t_valid_30_idx[b30]]) if d30[b30] <= 2.0 else np.array([], dtype=int)
        if len(tcids) > 0:
            w = 1.0 / len(tcids)
            for cid in tcids:
                t_rows.append(d_idx)
                t_cols.append(int(cid))
                t_vals.append(w)

    W_rain = sparse.csr_matrix((r_vals, (r_rows, r_cols)), shape=(n_dist, 129 * 135), dtype=np.float64)
    W_temp = sparse.csr_matrix((t_vals, (t_rows, t_cols)), shape=(n_dist, 31 * 31), dtype=np.float64)

    # Regional cosine-latitude weights on grid cells
    r_cos = np.cos(np.radians(r_lat_g)).ravel()
    t_cos = np.cos(np.radians(t_lat_g)).ravel()

    def norm_w(mask_2d: np.ndarray, cos_w: np.ndarray) -> np.ndarray:
        w = np.where(mask_2d.ravel(), cos_w, 0.0)
        s = w.sum()
        return w / s if s > 0 else w

    # Grid-level masks for All-India and CMZ (18-28 N, 73-82 E)
    r_cmz = rain_valid & (r_lat_g >= 18.0) & (r_lat_g <= 28.0) & (r_lon_g >= 73.0) & (r_lon_g <= 82.0)
    t_cmz = temp_valid_70 & (t_lat_g >= 18.0) & (t_lat_g <= 28.0) & (t_lon_g >= 73.0) & (t_lon_g <= 82.0)

    # District-based area weights for state/region aggregates
    d_areas = np.array([float(dm["area_km2"]) for dm in meta], dtype=np.float64)
    has_rain = np.asarray(W_rain.sum(axis=1)).ravel() > 0.5
    has_temp = np.asarray(W_temp.sum(axis=1)).ravel() > 0.5

    def dist_group_grid_w(pred_fn, W_mat: sparse.csr_matrix, has_mask: np.ndarray) -> np.ndarray:
        sel = np.array([pred_fn(dm) for dm in meta], dtype=bool) & has_mask
        dw = np.where(sel, d_areas, 0.0)
        dw = dw / dw.sum()
        return np.asarray(dw @ W_mat).ravel()

    rain_reg_w = {
        "All-India": norm_w(rain_valid, r_cos),
        "CMZ": norm_w(r_cmz, r_cos),
        "Heartland": dist_group_grid_w(lambda d: d["state"] in HEARTLAND_STATES, W_rain, has_rain),
        "Kerala": dist_group_grid_w(lambda d: d["state"] == "Kerala", W_rain, has_rain),
        "Hathiya_Belt": dist_group_grid_w(lambda d: d["state"] in HATHIYA_STATES, W_rain, has_rain),
    }
    temp_reg_w = {
        "All-India": norm_w(temp_valid_70, t_cos),
        "CMZ": norm_w(t_cmz, t_cos),
        "Heartland": dist_group_grid_w(lambda d: d["state"] in HEARTLAND_STATES, W_temp, has_temp),
        "Kerala": dist_group_grid_w(lambda d: d["state"] == "Kerala", W_temp, has_temp),
        "Hathiya_Belt": dist_group_grid_w(lambda d: d["state"] in HATHIYA_STATES, W_temp, has_temp),
    }
    for reg in sorted(set(STATE_TO_REGION.values())):
        rain_reg_w[f"Reg:{reg}"] = dist_group_grid_w(lambda d, r=reg: STATE_TO_REGION.get(d["state"]) == r, W_rain, has_rain)
        temp_reg_w[f"Reg:{reg}"] = dist_group_grid_w(lambda d, r=reg: STATE_TO_REGION.get(d["state"]) == r, W_temp, has_temp)

    print(f"Mapped {int(has_rain.sum())}/641 districts to rain, {int(has_temp.sum())}/641 to temp.")
    return meta, rain_valid, temp_valid_70, W_rain, W_temp, rain_reg_w, temp_reg_w


# ---------------------------------------------------------------------------
# Load Ephemeris & ONI
# ---------------------------------------------------------------------------

def load_nakshatras() -> tuple[dict[tuple[int, int], int], dict[tuple[int, int], int], list[tuple[str, str]]]:
    lah: dict[tuple[int, int], int] = {}
    ss: dict[tuple[int, int], int] = {}
    names: list[tuple[str, str]] = [("", "")] * 27
    with (DATA / "nakshatra_ingress_1901_2026.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            y = int(row["year"])
            k = int(row["nak_idx"])
            lah[(y, k)] = int(row["lahiri_doy"])
            ss[(y, k)] = int(row["ss_doy"])
            names[k] = (row["nak_name"], row["malayalam_name"])
    return lah, ss, names


def load_oni() -> dict[int, dict[str, float]]:
    oni: dict[int, dict[str, float]] = {}
    with (DATA / "oni_annual.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            y = int(row["year"])
            oni[y] = {k: float(v) for k, v in row.items() if k != "year" and v != ""}
    return oni


def doy_idx(year: int, month: int, day: int) -> int:
    """0-based day index within year."""
    d0 = sum(calendar.monthrange(year, m)[1] for m in range(1, month)) + (day - 1)
    return d0


def to_365(arr: np.ndarray, is_leap: bool) -> np.ndarray:
    """Drop Feb 29 (index 59) on leap years so array has uniform 365 days."""
    if not is_leap:
        return arr[:365]
    return np.concatenate([arr[:59], arr[60:366]], axis=0)


# ---------------------------------------------------------------------------
# Main Audit Pipeline
# ---------------------------------------------------------------------------

def main() -> None:
    rng = np.random.default_rng(SEED)
    meta, rain_valid, temp_valid_70, W_rain, W_temp, rain_reg_w, temp_reg_w = build_mappings()
    lah_doy, ss_doy, nak_names = load_nakshatras()
    oni = load_oni()

    n_years = len(RAIN_YEARS)
    n_tyears = len(TEMP_YEARS)
    n_dist = len(meta)
    reg_keys = list(rain_reg_w.keys())
    R_mat = np.vstack([rain_reg_w[k] for k in reg_keys])  # (K, 129*135)
    T_mat = np.vstack([temp_reg_w[k] for k in reg_keys])  # (K, 31*31)
    reg_idx = {k: i for i, k in enumerate(reg_keys)}

    # Storage arrays
    reg_daily_rain_365 = np.zeros((n_years, 365, len(reg_keys)), dtype=np.float64)
    reg_nautapa_rain = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_nautapa_rain_ss = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_nautapa_wetdays = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_rohini_rain = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_jjas_rain = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_post_nautapa_rain = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_post_nautapa_rain_ss = np.zeros((n_years, len(reg_keys)), dtype=np.float64)
    reg_post_ardra_rain = np.zeros((n_years, len(reg_keys)), dtype=np.float64)

    # 27 Nakshatra totals & wet-day fractions per year for 5 primary regions
    CORE_REGS = ["All-India", "CMZ", "Heartland", "Kerala", "Hathiya_Belt"]
    core_indices = [reg_idx[k] for k in CORE_REGS]
    nak_rain_mm = np.zeros((n_years, 27, len(CORE_REGS)), dtype=np.float64)
    nak_days_len = np.zeros((n_years, 27), dtype=np.float64)
    nak_wet_frac = np.zeros((n_years, 27, len(CORE_REGS)), dtype=np.float64)

    # District-level annual arrays (125 x 641)
    dist_nautapa_rain = np.zeros((n_years, n_dist), dtype=np.float64)
    dist_jjas_rain = np.zeros((n_years, n_dist), dtype=np.float64)
    dist_post_nautapa = np.zeros((n_years, n_dist), dtype=np.float64)
    dist_hathiya_rain = np.zeros((n_years, n_dist), dtype=np.float64)
    dist_ardra_rain = np.zeros((n_years, n_dist), dtype=np.float64)

    print("Scanning 125 years of IMD 0.25 deg daily rainfall (1901-2025)...")
    for yi, y in enumerate(RAIN_YEARS):
        is_leap = calendar.isleap(y)
        nd = 366 if is_leap else 365
        raw = np.fromfile(HYDRO / "imd_rain" / f"rain_{y}.bin", dtype="<f4").reshape(nd, 129 * 135)
        raw = np.where(raw >= 0.0, raw, 0.0)

        # Regional daily rain: (nd, K)
        reg_day = raw @ R_mat.T
        reg_daily_rain_365[yi] = to_365(reg_day, is_leap)

        # District daily rain: (nd, 641)
        dist_day = (W_rain @ raw.T).T

        # Exact Lahiri Rohini (k=3) & Mrigashira (k=4)
        roh0 = lah_doy[(y, 3)] - 1
        mrig0 = lah_doy[(y, 4)] - 1
        naut_end = min(nd, roh0 + 9)

        # Surya Siddhanta Rohini
        roh0_ss = ss_doy[(y, 3)] - 1
        naut_end_ss = min(nd, roh0_ss + 9)

        jun1 = doy_idx(y, 6, 1)
        sep30_end = doy_idx(y, 9, 30) + 1
        post0 = max(jun1, naut_end)
        post0_ss = max(jun1, naut_end_ss)

        # Ardra (k=5) -> Punarvasu (k=6)
        ard0 = lah_doy[(y, 5)] - 1
        pun0 = lah_doy[(y, 6)] - 1
        # Hasta (k=12) -> Chitra (k=13)
        has0 = lah_doy[(y, 12)] - 1
        chi0 = lah_doy[(y, 13)] - 1

        reg_nautapa_rain[yi] = reg_day[roh0:naut_end].sum(axis=0)
        reg_nautapa_rain_ss[yi] = reg_day[roh0_ss:naut_end_ss].sum(axis=0)
        reg_nautapa_wetdays[yi] = (reg_day[roh0:naut_end] >= 2.5).sum(axis=0)
        reg_rohini_rain[yi] = reg_day[roh0:mrig0].sum(axis=0)
        reg_jjas_rain[yi] = reg_day[jun1:sep30_end].sum(axis=0)
        reg_post_nautapa_rain[yi] = reg_day[post0:sep30_end].sum(axis=0)
        reg_post_nautapa_rain_ss[yi] = reg_day[post0_ss:sep30_end].sum(axis=0)
        reg_post_ardra_rain[yi] = reg_day[pun0:sep30_end].sum(axis=0)

        dist_nautapa_rain[yi] = dist_day[roh0:naut_end].sum(axis=0)
        dist_jjas_rain[yi] = dist_day[jun1:sep30_end].sum(axis=0)
        dist_post_nautapa[yi] = dist_day[post0:sep30_end].sum(axis=0)
        dist_hathiya_rain[yi] = dist_day[has0:chi0].sum(axis=0)
        dist_ardra_rain[yi] = dist_day[ard0:pun0].sum(axis=0)

        # All 27 Nakshatras for CORE_REGS
        core_day = reg_day[:, core_indices]
        for k in range(27):
            s = lah_doy[(y, k)] - 1
            e = lah_doy[(y, (k + 1) % 27)] - 1
            if e > s:
                sl = core_day[s:e]
            else:
                # Wrap across year boundary (Purva Ashadha in late Dec -> early Jan)
                sl = np.vstack([core_day[s:nd], core_day[0:e]])
            nak_days_len[yi, k] = len(sl)
            nak_rain_mm[yi, k] = sl.sum(axis=0)
            nak_wet_frac[yi, k] = (sl >= 2.5).mean(axis=0)

    # Now scan 75 years of IMD 1.0 deg daily temperature (1951-2025)
    print("Scanning 75 years of IMD 1.0 deg daily temperature (1951-2025)...")
    reg_daily_tmax_365 = np.zeros((n_tyears, 365, len(reg_keys)), dtype=np.float64)
    reg_nautapa_tmax = np.zeros((n_tyears, len(reg_keys)), dtype=np.float64)
    reg_nautapa_tmax_ss = np.zeros((n_tyears, len(reg_keys)), dtype=np.float64)
    reg_nautapa_tmin = np.zeros((n_tyears, len(reg_keys)), dtype=np.float64)
    dist_nautapa_tmax = np.zeros((n_tyears, n_dist), dtype=np.float64)
    dist_tmax_365_sum = np.zeros((365, n_dist), dtype=np.float64)
    dist_tmax_365_cnt = np.zeros((365, n_dist), dtype=np.float64)

    for ti, y in enumerate(TEMP_YEARS):
        is_leap = calendar.isleap(y)
        nd = 366 if is_leap else 365
        tx = np.fromfile(HYDRO / "imd_temp" / f"tmax_{y}.bin", dtype="<f4").reshape(nd, 31 * 31)
        tn = np.fromfile(HYDRO / "imd_temp" / f"tmin_{y}.bin", dtype="<f4").reshape(nd, 31 * 31)
        valid = (tx < 90.0) & (tx > -50.0) & (tn < 90.0) & (tn > -50.0) & (tx >= tn)

        # Safe weighted average handling occasional missing days/cells
        tx_clean = np.where(valid, tx, 0.0)
        tn_clean = np.where(valid, tn, 0.0)
        v_f = valid.astype(np.float64)

        denom_r = v_f @ T_mat.T
        reg_tx = np.where(denom_r > 0.5, (tx_clean @ T_mat.T) / np.where(denom_r > 0, denom_r, 1.0), np.nan)
        reg_tn = np.where(denom_r > 0.5, (tn_clean @ T_mat.T) / np.where(denom_r > 0, denom_r, 1.0), np.nan)
        reg_daily_tmax_365[ti] = to_365(reg_tx, is_leap)

        denom_d = (W_temp @ v_f.T).T
        dist_tx = np.where(denom_d > 0.5, ((W_temp @ tx_clean.T).T) / np.where(denom_d > 0, denom_d, 1.0), np.nan)
        d365 = to_365(dist_tx, is_leap)
        fin = np.isfinite(d365)
        dist_tmax_365_sum += np.where(fin, d365, 0.0)
        dist_tmax_365_cnt += fin.astype(np.float64)

        roh0 = lah_doy[(y, 3)] - 1
        naut_end = min(nd, roh0 + 9)
        roh0_ss = ss_doy[(y, 3)] - 1
        naut_end_ss = min(nd, roh0_ss + 9)

        reg_nautapa_tmax[ti] = np.nanmean(reg_tx[roh0:naut_end], axis=0)
        reg_nautapa_tmax_ss[ti] = np.nanmean(reg_tx[roh0_ss:naut_end_ss], axis=0)
        reg_nautapa_tmin[ti] = np.nanmean(reg_tn[roh0:naut_end], axis=0)
        dist_nautapa_tmax[ti] = np.nanmean(dist_tx[roh0:naut_end], axis=0)

    # Align 1951-2025 indices into 1901-2025 rain arrays
    t_slice = slice(1951 - 1901, 2026 - 1901)  # 50:125
    years_all = np.array(RAIN_YEARS, dtype=np.float64)
    years_temp = np.array(TEMP_YEARS, dtype=np.float64)
    oni_amj_75 = np.array([oni.get(y, {}).get("AMJ", np.nan) for y in TEMP_YEARS], dtype=np.float64)
    oni_jja_75 = np.array([oni.get(y, {}).get("JJA", np.nan) for y in TEMP_YEARS], dtype=np.float64)

    # -----------------------------------------------------------------------
    # Export annual_series.csv
    # -----------------------------------------------------------------------
    with (DATA / "annual_series.csv").open("w", newline="", encoding="utf-8") as fh:
        cols = [
            "year", "rohini_doy", "nautapa_start_mmdd",
            "ai_nautapa_rain", "ai_jjas_rain", "ai_post_nautapa_rain", "ai_nautapa_tmax",
            "cmz_nautapa_rain", "cmz_jjas_rain", "cmz_post_nautapa_rain", "cmz_nautapa_tmax",
            "hl_nautapa_rain", "hl_jjas_rain", "hl_post_nautapa_rain", "hl_nautapa_tmax",
            "kerala_ardra_rain", "kerala_jjas_rain", "kerala_post_ardra_rain",
            "hathiya_belt_hasta_rain", "hathiya_belt_magha_rain", "hathiya_belt_jjas_rain",
            "oni_amj", "oni_jja",
        ]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for yi, y in enumerate(RAIN_YEARS):
            rdoy = lah_doy[(y, 3)]
            # convert non-leap-safe date string
            d_obj = __import__("datetime").date(y, 1, 1) + __import__("datetime").timedelta(days=rdoy - 1)
            ti = y - 1951 if y >= 1951 else None
            row = {
                "year": y,
                "rohini_doy": rdoy,
                "nautapa_start_mmdd": d_obj.strftime("%m-%d"),
                "ai_nautapa_rain": round(float(reg_nautapa_rain[yi, reg_idx["All-India"]]), 2),
                "ai_jjas_rain": round(float(reg_jjas_rain[yi, reg_idx["All-India"]]), 2),
                "ai_post_nautapa_rain": round(float(reg_post_nautapa_rain[yi, reg_idx["All-India"]]), 2),
                "ai_nautapa_tmax": "" if ti is None else round(float(reg_nautapa_tmax[ti, reg_idx["All-India"]]), 3),
                "cmz_nautapa_rain": round(float(reg_nautapa_rain[yi, reg_idx["CMZ"]]), 2),
                "cmz_jjas_rain": round(float(reg_jjas_rain[yi, reg_idx["CMZ"]]), 2),
                "cmz_post_nautapa_rain": round(float(reg_post_nautapa_rain[yi, reg_idx["CMZ"]]), 2),
                "cmz_nautapa_tmax": "" if ti is None else round(float(reg_nautapa_tmax[ti, reg_idx["CMZ"]]), 3),
                "hl_nautapa_rain": round(float(reg_nautapa_rain[yi, reg_idx["Heartland"]]), 2),
                "hl_jjas_rain": round(float(reg_jjas_rain[yi, reg_idx["Heartland"]]), 2),
                "hl_post_nautapa_rain": round(float(reg_post_nautapa_rain[yi, reg_idx["Heartland"]]), 2),
                "hl_nautapa_tmax": "" if ti is None else round(float(reg_nautapa_tmax[ti, reg_idx["Heartland"]]), 3),
                "kerala_ardra_rain": round(float(nak_rain_mm[yi, 5, CORE_REGS.index("Kerala")]), 2),
                "kerala_jjas_rain": round(float(reg_jjas_rain[yi, reg_idx["Kerala"]]), 2),
                "kerala_post_ardra_rain": round(float(reg_post_ardra_rain[yi, reg_idx["Kerala"]]), 2),
                "hathiya_belt_hasta_rain": round(float(nak_rain_mm[yi, 12, CORE_REGS.index("Hathiya_Belt")]), 2),
                "hathiya_belt_magha_rain": round(float(nak_rain_mm[yi, 9, CORE_REGS.index("Hathiya_Belt")]), 2),
                "hathiya_belt_jjas_rain": round(float(reg_jjas_rain[yi, reg_idx["Hathiya_Belt"]]), 2),
                "oni_amj": "" if y not in oni or "AMJ" not in oni[y] else f"{oni[y]['AMJ']:.2f}",
                "oni_jja": "" if y not in oni or "JJA" not in oni[y] else f"{oni[y]['JJA']:.2f}",
            }
            w.writerow(row)

    # -----------------------------------------------------------------------
    # H1 — Nautapa Heat Climatology & Interannual Skill
    # -----------------------------------------------------------------------
    print("Computing H1 (Nautapa Heat Climatology & Skill)...")
    clim_tmax_365 = np.nanmean(reg_daily_tmax_365, axis=0)  # (365, K)
    clim_rain_365 = np.mean(reg_daily_rain_365, axis=0)     # (365, K)
    clim_wet_365 = np.mean(reg_daily_rain_365 >= 2.5, axis=0)

    def nine_day_peak_rank(daily_365: np.ndarray, target_start_0: int = 144) -> dict[str, Any]:
        # Compute all 357 non-wrapping 9-day windows (DOY 1..357)
        win9 = np.convolve(daily_365, np.ones(9) / 9.0, mode="valid")
        order = np.argsort(-win9)
        rank = int(np.nonzero(order == target_start_0)[0][0]) + 1
        best_start = int(order[0])
        d_best = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=best_start)
        d_targ = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=target_start_0)
        return {
            "nautapa_window_start": d_targ.strftime("%b %d"),
            "nautapa_mean_tmax": round(float(win9[target_start_0]), 2),
            "peak_window_start": d_best.strftime("%b %d"),
            "peak_mean_tmax": round(float(win9[best_start]), 2),
            "rank_of_357": rank,
            "percentile": round(100.0 * (1.0 - (rank - 1) / len(win9)), 1),
            "diff_from_peak_c": round(float(win9[target_start_0] - win9[best_start]), 2),
        }

    h1_peak = {k: nine_day_peak_rank(clim_tmax_365[:, reg_idx[k]], 144) for k in CORE_REGS}

    h1_skill: dict[str, Any] = {}
    for k in CORE_REGS:
        ki = reg_idx[k]
        tx = reg_nautapa_tmax[:, ki]
        post = reg_post_nautapa_rain[t_slice, ki]
        jjas = reg_jjas_rain[t_slice, ki]
        tx_ss = reg_nautapa_tmax_ss[:, ki]
        post_ss = reg_post_nautapa_rain_ss[t_slice, ki]
        h1_skill[k] = {
            "raw_post_nautapa": pearson_boot_perm(tx, post, rng),
            "raw_jjas": pearson_boot_perm(tx, jjas, rng),
            "detrended_post": partial_corr(tx, post, [years_temp], rng),
            "detrended_oni_amj_post": partial_corr(tx, post, [years_temp, oni_amj_75], rng),
            "detrended_oni_jja_post": partial_corr(tx, post, [years_temp, oni_jja_75], rng),
            "ss_ayanamsa_post": pearson_boot_perm(tx_ss, post_ss, rng),
            "loocv_tmax": loocv_rmse_linear(tx, post),
            "loocv_oni_amj": loocv_rmse_linear(oni_amj_75, post),
            "loocv_oni_jja": loocv_rmse_linear(oni_jja_75, post),
            "tmax_trend_1951_2025": mann_kendall_theil_sen(years_temp, tx),
        }

    # -----------------------------------------------------------------------
    # H2 — Nautapa Galna (Rain During Nautapa Predicts Drought, 1901-2025)
    # -----------------------------------------------------------------------
    print("Computing H2 (Nautapa Galna 125-year test)...")
    h2_results: dict[str, Any] = {}
    for k in CORE_REGS:
        ki = reg_idx[k]
        nr = reg_nautapa_rain[:, ki]
        rr = reg_rohini_rain[:, ki]
        post = reg_post_nautapa_rain[:, ki]
        jjas = reg_jjas_rain[:, ki]
        lpa = float(np.mean(jjas))
        q1, q2 = np.percentile(nr, [33.333, 66.667])
        dry_mask = nr <= q1
        wet_mask = nr >= q2
        diff_obs = float(post[wet_mask].mean() - post[dry_mask].mean())
        # Bootstrap tertile difference
        b_diffs = []
        w_vals, d_vals = post[wet_mask], post[dry_mask]
        for _ in range(N_BOOT):
            b_diffs.append(float(rng.choice(w_vals, len(w_vals)).mean() - rng.choice(d_vals, len(d_vals)).mean()))
        d_ci = np.percentile(b_diffs, [2.5, 97.5])

        drought_wet = float((jjas[wet_mask] < 0.90 * lpa).mean() * 100.0)
        drought_dry = float((jjas[dry_mask] < 0.90 * lpa).mean() * 100.0)

        h2_results[k] = {
            "nautapa_vs_post_125yr": pearson_boot_perm(nr, post, rng),
            "nautapa_vs_jjas_125yr": pearson_boot_perm(nr, jjas, rng),
            "rohini14d_vs_post_125yr": pearson_boot_perm(rr, post, rng),
            "ss_ayanamsa_post_125yr": pearson_boot_perm(reg_nautapa_rain_ss[:, ki], reg_post_nautapa_rain_ss[:, ki], rng),
            "post_1951_oni_amj_ctrl": partial_corr(nr[t_slice], post[t_slice], [years_temp, oni_amj_75], rng),
            "loocv_rain_125yr": loocv_rmse_linear(nr, post),
            "lpa_jjas_mm": round(lpa, 1),
            "dry_tertile_thresh_mm": round(float(q1), 2),
            "wet_tertile_thresh_mm": round(float(q2), 2),
            "wet_tertile_post_mean_mm": round(float(post[wet_mask].mean()), 1),
            "dry_tertile_post_mean_mm": round(float(post[dry_mask].mean()), 1),
            "wet_minus_dry_mm": round(diff_obs, 1),
            "wet_minus_dry_ci_low": round(float(d_ci[0]), 1),
            "wet_minus_dry_ci_high": round(float(d_ci[1]), 1),
            "drought_pct_wet_nautapa": round(drought_wet, 1),
            "drought_pct_dry_nautapa": round(drought_dry, 1),
            "n_wet_tertile": int(wet_mask.sum()),
            "n_dry_tertile": int(dry_mask.sum()),
        }

    # -----------------------------------------------------------------------
    # H3 — Kerala Njattuvela & All-India 27-Nakshatra Climatology
    # -----------------------------------------------------------------------
    print("Computing H3 (27-Nakshatra Njattuvela climatology & CV)...")
    nak_rows = []
    for k in range(27):
        s_name, m_name = nak_names[k]
        mean_doy = float(np.mean([lah_doy[(y, k)] for y in RAIN_YEARS]))
        d_rep = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=int(round(mean_doy)) - 1)
        mean_len = float(np.mean(nak_days_len[:, k]))
        row: dict[str, Any] = {
            "nak_idx": k,
            "nak_name": s_name,
            "malayalam_name": m_name,
            "typical_start_2025": d_rep.strftime("%b %d"),
            "mean_start_doy": round(mean_doy, 1),
            "mean_len_days": round(mean_len, 2),
        }
        for ci, rname in enumerate(CORE_REGS):
            vals = nak_rain_mm[:, k, ci]
            mu = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            cv = (100.0 * sd / mu) if mu > 0.01 else np.nan
            med = float(np.median(vals))
            wet_p = float(np.mean(nak_wet_frac[:, k, ci]) * 100.0)
            dry_fail = float(np.mean(vals < 10.0) * 100.0)
            slug = rname.lower().replace("-", "_")
            row[f"{slug}_mean_mm"] = round(mu, 1)
            row[f"{slug}_median_mm"] = round(med, 1)
            row[f"{slug}_mm_per_day"] = round(mu / mean_len, 2)
            row[f"{slug}_cv_pct"] = round(cv, 1) if np.isfinite(cv) else ""
            row[f"{slug}_wetday_pct"] = round(wet_p, 1)
            row[f"{slug}_dry10mm_pct"] = round(dry_fail, 1)
        nak_rows.append(row)

    with (DATA / "nakshatra_climatology.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(nak_rows[0].keys()))
        w.writeheader()
        w.writerows(nak_rows)

    kerala_ci = CORE_REGS.index("Kerala")
    kerala_ardra_vs_post = pearson_boot_perm(
        nak_rain_mm[:, 5, kerala_ci], reg_post_ardra_rain[:, reg_idx["Kerala"]], rng
    )
    kerala_peak_sorted = sorted(nak_rows, key=lambda r: -r["kerala_mm_per_day"])
    kerala_ardra_rank_rain = [r["nak_idx"] for r in kerala_peak_sorted].index(5) + 1
    kerala_wet_sorted = sorted(nak_rows, key=lambda r: -r["kerala_wetday_pct"])
    kerala_ardra_rank_wet = [r["nak_idx"] for r in kerala_wet_sorted].index(5) + 1

    # -----------------------------------------------------------------------
    # H4 — Hathiya (Hasta) & Ghagh-Bhadli Proverbs
    # -----------------------------------------------------------------------
    print("Computing H4 (Hathiya climatology, trend & Ghagh Magha->Hathiya check)...")
    hb_ci = CORE_REGS.index("Hathiya_Belt")
    hathiya_series = nak_rain_mm[:, 12, hb_ci]
    magha_series = nak_rain_mm[:, 9, hb_ci]
    purva_series = nak_rain_mm[:, 10, hb_ci]
    h4_res = {
        "hathiya_mean_mm": round(float(np.mean(hathiya_series)), 1),
        "hathiya_median_mm": round(float(np.median(hathiya_series)), 1),
        "hathiya_cv_pct": round(float(100.0 * np.std(hathiya_series, ddof=1) / np.mean(hathiya_series)), 1),
        "hathiya_dry10mm_pct": round(float(np.mean(hathiya_series < 10.0) * 100.0), 1),
        "hathiya_trend_1901_2025": mann_kendall_theil_sen(years_all, hathiya_series),
        "magha_vs_hathiya": pearson_boot_perm(magha_series, hathiya_series, rng),
        "purva_vs_hathiya": pearson_boot_perm(purva_series, hathiya_series, rng),
    }

    # -----------------------------------------------------------------------
    # H5 — Varahamihira Brihat Samhita 195-Lunar-Day (~192 Solar-Day) Lag Rule
    # -----------------------------------------------------------------------
    print("Computing H5 (Brihat Samhita 192-day lag scan across 124 winter-monsoon pairs)...")
    # Concatenate consecutive 365-day years so lag indexing is exact across Dec -> Jun
    ai_k = reg_idx["All-India"]
    cmz_k = reg_idx["CMZ"]
    hl_k = reg_idx["Heartland"]

    # Build 124 paired winter (Dec 1 [334] of yr-1 .. Mar 15 [73] of yr = 105 days) -> monsoon (+lag days)
    # Using daily anomalies (minus 125-yr DOY climatology) so seasonal cycle doesn't create spurious correlation!
    anom_365 = reg_daily_rain_365 - clim_rain_365[None, :, :]  # (125, 365, K)
    # Also 7-day rolling mean anomalies
    anom_7d = np.empty_like(anom_365)
    kernel = np.ones(7) / 7.0
    for yi in range(n_years):
        for ki in (ai_k, cmz_k, hl_k):
            anom_7d[yi, :, ki] = np.convolve(anom_365[yi, :, ki], kernel, mode="same")

    lag_rows = []
    # Pre-extract flattened winter->monsoon anomaly vectors per lag
    for lag in range(180, 206):
        row_l: dict[str, Any] = {"lag_days": lag}
        for label, ki in [("all_india", ai_k), ("cmz", cmz_k), ("heartland", hl_k)]:
            # Year-by-year 7-day anomaly covariance across Dec 1 (yr-1) .. Mar 15 (yr)
            w_list, m_list = [], []
            w_raw_sum, m_raw_sum = [], []
            for yi in range(1, n_years):
                # Continuous 730-day block: year yi-1 followed by year yi
                seq_a = np.concatenate([anom_7d[yi - 1, :, ki], anom_7d[yi, :, ki]])
                seq_r = np.concatenate([reg_daily_rain_365[yi - 1, :, ki], reg_daily_rain_365[yi, :, ki]])
                # Dec 1 of yi-1 is index 334; Mar 15 of yi is index 365 + 73 = 438 (105 days)
                w_idx = np.arange(334, 439)
                m_idx = w_idx + lag
                w_list.append(seq_a[w_idx])
                m_list.append(seq_a[m_idx])
                w_raw_sum.append(seq_r[w_idx].sum())
                m_raw_sum.append(seq_r[m_idx].sum())
            W_mat_yr = np.vstack(w_list)  # (124, 105)
            M_mat_yr = np.vstack(m_list)  # (124, 105)
            # Pooled 7d anomaly r across 124*105 day-pairs, tested by YEAR permutation (preserves autocorrelation!)
            r_7d = float(np.corrcoef(W_mat_yr.ravel(), M_mat_yr.ravel())[0, 1])
            # Year-level permutation null (2000 draws for scan, 10000 for lag=192)
            n_p = N_PERM if lag == 192 else 1000
            W_flat_c = W_mat_yr - W_mat_yr.mean()
            M_flat_c = M_mat_yr - M_mat_yr.mean()
            denom = math.sqrt(float(np.sum(W_flat_c ** 2) * np.sum(M_flat_c ** 2)))
            ge = 0
            for _ in range(n_p):
                perm = rng.permutation(len(W_mat_yr))
                rp = float(np.sum(W_flat_c * M_flat_c[perm]) / denom)
                if abs(rp) >= abs(r_7d) - 1e-12:
                    ge += 1
            p_yrperm = (ge + 1) / (n_p + 1)
            row_l[f"{label}_r_7d_anom"] = round(r_7d, 4)
            row_l[f"{label}_p_yrperm"] = round(p_yrperm, 5)
            if lag == 192:
                # Seasonal total DJFM vs JJAS
                sres = pearson_boot_perm(np.array(w_raw_sum), np.array(m_raw_sum), rng)
                row_l[f"{label}_seasonal_r"] = sres["r"]
                row_l[f"{label}_seasonal_p"] = sres["p_perm"]
                row_l[f"{label}_seasonal_ci_low"] = sres["ci_low"]
                row_l[f"{label}_seasonal_ci_high"] = sres["ci_high"]
            else:
                row_l[f"{label}_seasonal_r"] = ""
                row_l[f"{label}_seasonal_p"] = ""
                row_l[f"{label}_seasonal_ci_low"] = ""
                row_l[f"{label}_seasonal_ci_high"] = ""
        lag_rows.append(row_l)

    with (DATA / "lag192_scan.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(lag_rows[0].keys()))
        w.writeheader()
        w.writerows(lag_rows)

    lag192_row = [r for r in lag_rows if r["lag_days"] == 192][0]

    # -----------------------------------------------------------------------
    # H6 — Sidereal Precession vs. Tropical Monsoon Alignment (550 - 2500 CE)
    # -----------------------------------------------------------------------
    print("Computing H6 (Precession alignment in IMD daily climatology)...")
    prec_rows = []
    with (DATA / "precession_epochs.csv").open(encoding="utf-8") as fh:
        for ep in csv.DictReader(fh):
            yr = int(ep["year"])
            shift = float(ep["rohini_shift_vs_2026_days"])
            # Anchor on 2026 non-leap DOY (Rohini=145, Ardra=173, Hasta=270) + tropical precession shift
            roh_idx = int(round(144 + shift))
            ard_idx = int(round(172 + shift))
            has_idx = int(round(269 + shift))

            d_roh = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=roh_idx)
            d_ard = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=ard_idx)
            d_has = __import__("datetime").date(2025, 1, 1) + __import__("datetime").timedelta(days=has_idx)

            ai_tmax9 = float(np.mean(clim_tmax_365[roh_idx : roh_idx + 9, ai_k]))
            cmz_tmax9 = float(np.mean(clim_tmax_365[roh_idx : roh_idx + 9, cmz_k]))
            hl_tmax9 = float(np.mean(clim_tmax_365[roh_idx : roh_idx + 9, hl_k]))
            ker_ard_mm_day = float(np.mean(clim_rain_365[ard_idx : ard_idx + 14, reg_idx["Kerala"]]))
            ker_ard_wet = float(np.mean(clim_wet_365[ard_idx : ard_idx + 14, reg_idx["Kerala"]]) * 100.0)
            hb_has_mm_day = float(np.mean(clim_rain_365[has_idx : has_idx + 14, reg_idx["Hathiya_Belt"]]))

            prec_rows.append(
                {
                    "year": yr,
                    "era_label": ep["era_label"],
                    "ayanamsa_deg": float(ep["ayanamsa_lahiri_deg"]),
                    "shift_vs_2026_days": round(shift, 2),
                    "rohini_tropical_mmdd": d_roh.strftime("%b %d"),
                    "rohini_doy": roh_idx + 1,
                    "ai_nautapa_tmax_c": round(ai_tmax9, 2),
                    "cmz_nautapa_tmax_c": round(cmz_tmax9, 2),
                    "hl_nautapa_tmax_c": round(hl_tmax9, 2),
                    "ardra_tropical_mmdd": d_ard.strftime("%b %d"),
                    "kerala_ardra_mm_day": round(ker_ard_mm_day, 2),
                    "kerala_ardra_wet_pct": round(ker_ard_wet, 1),
                    "hasta_tropical_mmdd": d_has.strftime("%b %d"),
                    "hathiya_belt_mm_day": round(hb_has_mm_day, 2),
                }
            )
    with (DATA / "precession_alignment.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prec_rows[0].keys()))
        w.writeheader()
        w.writerows(prec_rows)

    # -----------------------------------------------------------------------
    # 641-District Spatial Audit (BH-FDR corrected)
    # -----------------------------------------------------------------------
    print("Running 641-district BH-FDR spatial audit (H1, H2, H4)...")
    dist_rows = []
    p_h1_list: list[float | None] = []
    p_h2_list: list[float | None] = []
    p_h2d_list: list[float | None] = []
    p_h4_list: list[float | None] = []

    dist_clim_tmax_365 = np.where(dist_tmax_365_cnt > 10, dist_tmax_365_sum / np.where(dist_tmax_365_cnt > 0, dist_tmax_365_cnt, 1.0), np.nan)

    for d_idx, dm in enumerate(meta):
        # H2: 125-yr Nautapa rain vs post-Nautapa rain (levels + year-to-year first differences)
        nr = dist_nautapa_rain[:, d_idx]
        post = dist_post_nautapa[:, d_idx]
        jjas = dist_jjas_rain[:, d_idx]
        has_r = float(np.sum(jjas)) > 0.1 and int(np.sum(jjas > 1.0)) >= 115
        if has_r and np.std(nr) > 0 and np.std(post) > 0:
            r_h2, p_h2 = stats.pearsonr(nr, post)
            rho_h2, _ = stats.spearmanr(nr, post)
            dnr, dpost = np.diff(nr), np.diff(post)
            r_h2d, p_h2d = stats.pearsonr(dnr, dpost) if (np.std(dnr) > 0 and np.std(dpost) > 0) else (None, None)
        else:
            r_h2, p_h2, rho_h2, r_h2d, p_h2d = None, None, None, None, None
        p_h2_list.append(float(p_h2) if p_h2 is not None and math.isfinite(p_h2) else None)
        p_h2d_list.append(float(p_h2d) if p_h2d is not None and math.isfinite(p_h2d) else None)

        # H1: 75-yr detrended Nautapa Tmax vs post-Nautapa rain
        tx = dist_nautapa_tmax[:, d_idx]
        post75 = post[t_slice]
        m75 = np.isfinite(tx) & np.isfinite(post75)
        if has_r and m75.sum() >= 30 and np.std(tx[m75]) > 0 and np.std(post75[m75]) > 0:
            r_h1_raw, _ = stats.pearsonr(tx[m75], post75[m75])
            # Linearly detrend both
            Z = np.column_stack([np.ones(m75.sum()), years_temp[m75]])
            rx = tx[m75] - Z @ np.linalg.lstsq(Z, tx[m75], rcond=None)[0]
            ry = post75[m75] - Z @ np.linalg.lstsq(Z, post75[m75], rcond=None)[0]
            r_h1_det, p_h1_det = stats.pearsonr(rx, ry)
            naut_tmax_mean = float(np.nanmean(tx))
            # Check thermal peak rank
            c365 = dist_clim_tmax_365[:, d_idx]
            if np.all(np.isfinite(c365)):
                w9 = np.convolve(c365, np.ones(9) / 9.0, mode="valid")
                tmax_rank = int(np.nonzero(np.argsort(-w9) == 144)[0][0]) + 1
            else:
                tmax_rank = None
        else:
            r_h1_raw, r_h1_det, p_h1_det, naut_tmax_mean, tmax_rank = None, None, None, None, None
        p_h1_list.append(float(p_h1_det) if p_h1_det is not None and math.isfinite(p_h1_det) else None)

        # H4: Hathiya stats & trend
        hat = dist_hathiya_rain[:, d_idx]
        if has_r and np.mean(hat) > 0.01:
            hat_mean = float(np.mean(hat))
            hat_cv = float(100.0 * np.std(hat, ddof=1) / hat_mean)
            hat_dry = float(np.mean(hat < 10.0) * 100.0)
            mk_hat = mann_kendall_theil_sen(years_all, hat)
            p_h4_list.append(mk_hat["p"])
        else:
            hat_mean, hat_cv, hat_dry, mk_hat = None, None, None, {"p": None, "slope_decade": None}
            p_h4_list.append(None)

        dist_rows.append(
            {
                "censuscode": int(dm["censuscode"]),
                "district": dm["district"],
                "state": dm["state"],
                "macro_region": STATE_TO_REGION.get(dm["state"], "Other"),
                "lat": round(float(dm["centroid_lat"]), 3),
                "lon": round(float(dm["centroid_lon"]), 3),
                "jjas_mean_mm": round(float(np.mean(jjas)), 1) if has_r else "",
                "nautapa_rain_mean_mm": round(float(np.mean(nr)), 1) if has_r else "",
                "nautapa_tmax_mean_c": round(naut_tmax_mean, 2) if naut_tmax_mean is not None else "",
                "nautapa_tmax_rank_357": tmax_rank if tmax_rank is not None else "",
                "h1_r_raw": round(float(r_h1_raw), 4) if r_h1_raw is not None else "",
                "h1_r_det": round(float(r_h1_det), 4) if r_h1_det is not None else "",
                "h1_p_det": round(float(p_h1_det), 6) if p_h1_det is not None else "",
                "h1_q_det": "",
                "h2_r_125yr": round(float(r_h2), 4) if r_h2 is not None else "",
                "h2_rho_125yr": round(float(rho_h2), 4) if rho_h2 is not None else "",
                "h2_p_125yr": round(float(p_h2), 6) if p_h2 is not None else "",
                "h2_q_125yr": "",
                "h2_r_diff": round(float(r_h2d), 4) if r_h2d is not None else "",
                "h2_p_diff": round(float(p_h2d), 6) if p_h2d is not None else "",
                "h2_q_diff": "",
                "h4_hathiya_mean_mm": round(hat_mean, 1) if hat_mean is not None else "",
                "h4_hathiya_cv_pct": round(hat_cv, 1) if hat_cv is not None else "",
                "h4_hathiya_dry10_pct": round(hat_dry, 1) if hat_dry is not None else "",
                "h4_slope_mm_dec": mk_hat["slope_decade"] if mk_hat["slope_decade"] is not None else "",
                "h4_p_mk": mk_hat["p"] if mk_hat["p"] is not None else "",
                "h4_q_mk": "",
            }
        )

    q_h1 = benjamini_hochberg(p_h1_list)
    q_h2 = benjamini_hochberg(p_h2_list)
    q_h2d = benjamini_hochberg(p_h2d_list)
    q_h4 = benjamini_hochberg(p_h4_list)
    for d_idx, dr in enumerate(dist_rows):
        dr["h1_q_det"] = q_h1[d_idx] if q_h1[d_idx] is not None else ""
        dr["h2_q_125yr"] = q_h2[d_idx] if q_h2[d_idx] is not None else ""
        dr["h2_q_diff"] = q_h2d[d_idx] if q_h2d[d_idx] is not None else ""
        dr["h4_q_mk"] = q_h4[d_idx] if q_h4[d_idx] is not None else ""

    with (DATA / "district_results.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dist_rows[0].keys()))
        w.writeheader()
        w.writerows(dist_rows)

    # Spatial FDR summary counts
    h1_tested = sum(1 for r in dist_rows if r["h1_q_det"] != "")
    h1_fdr_sig = sum(1 for r in dist_rows if r["h1_q_det"] != "" and float(r["h1_q_det"]) < 0.05)
    h1_fdr_pos = sum(1 for r in dist_rows if r["h1_q_det"] != "" and float(r["h1_q_det"]) < 0.05 and float(r["h1_r_det"]) > 0)
    h1_fdr_neg = sum(1 for r in dist_rows if r["h1_q_det"] != "" and float(r["h1_q_det"]) < 0.05 and float(r["h1_r_det"]) < 0)

    h2_tested = sum(1 for r in dist_rows if r["h2_q_125yr"] != "")
    h2_fdr_sig = sum(1 for r in dist_rows if r["h2_q_125yr"] != "" and float(r["h2_q_125yr"]) < 0.05)
    h2_fdr_neg = sum(1 for r in dist_rows if r["h2_q_125yr"] != "" and float(r["h2_q_125yr"]) < 0.05 and float(r["h2_r_125yr"]) < 0)
    h2_fdr_pos = sum(1 for r in dist_rows if r["h2_q_125yr"] != "" and float(r["h2_q_125yr"]) < 0.05 and float(r["h2_r_125yr"]) > 0)

    h2d_fdr_sig = sum(1 for r in dist_rows if r["h2_q_diff"] != "" and float(r["h2_q_diff"]) < 0.05)
    h2d_fdr_neg = sum(1 for r in dist_rows if r["h2_q_diff"] != "" and float(r["h2_q_diff"]) < 0.05 and float(r["h2_r_diff"]) < 0)
    h2d_fdr_pos = sum(1 for r in dist_rows if r["h2_q_diff"] != "" and float(r["h2_q_diff"]) < 0.05 and float(r["h2_r_diff"]) > 0)

    h4_tested = sum(1 for r in dist_rows if r["h4_q_mk"] != "")
    h4_fdr_sig = sum(1 for r in dist_rows if r["h4_q_mk"] != "" and float(r["h4_q_mk"]) < 0.05)
    h4_fdr_pos = sum(1 for r in dist_rows if r["h4_q_mk"] != "" and float(r["h4_q_mk"]) < 0.05 and float(r["h4_slope_mm_dec"]) > 0)
    h4_fdr_neg = sum(1 for r in dist_rows if r["h4_q_mk"] != "" and float(r["h4_q_mk"]) < 0.05 and float(r["h4_slope_mm_dec"]) < 0)

    # -----------------------------------------------------------------------
    # Assemble Claim Ledger (data/claims.json)
    # -----------------------------------------------------------------------
    p550 = [r for r in prec_rows if r["year"] == 550][0]
    p1650 = [r for r in prec_rows if r["year"] == 1650][0]
    p2026 = [r for r in prec_rows if r["year"] == 2026][0]
    p2500 = [r for r in prec_rows if r["year"] == 2500][0]
    ardra_row = nak_rows[5]
    hasta_row = nak_rows[12]

    claims = [
        {
            "claim_id": "H1-CLIM-001",
            "group": "H1",
            "title": "Nautapa genuinely captures India's annual thermal peak",
            "statement_plain": (
                f"Across 1951-2025, the 9-day Nautapa window (May 25-Jun 2) averages "
                f"{h1_peak['All-India']['nautapa_mean_tmax']} C all-India Tmax (Heartland: "
                f"{h1_peak['Heartland']['nautapa_mean_tmax']} C), ranking #{h1_peak['All-India']['rank_of_357']} "
                f"of 357 overlapping 9-day blocks all-India and #{h1_peak['Heartland']['rank_of_357']} in the North/Central Heartland."
            ),
            "value": h1_peak["All-India"]["nautapa_mean_tmax"],
            "unit": "deg C",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": None,
            "n": 75,
            "null_model": "Rank among all 357 overlapping 9-day calendar windows",
            "category": "climatology",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Traditional lore accurately pinpoints the subcontinent's hottest seasonal phase right before monsoon onset.",
            "caveats": "Based on IMD 1.0 deg gridded Tmax (1951-2025); local station maxima can exceed 1 deg grid averages by 1-3 C.",
        },
        {
            "claim_id": "H1-SKILL-002",
            "group": "H1",
            "title": "All-India Nautapa heat vs. post-Nautapa monsoon (detrended)",
            "statement_plain": (
                f"After removing secular warming trends (1951-2025), all-India Nautapa Tmax correlates with strictly "
                f"post-Nautapa monsoon rainfall at r = {h1_skill['All-India']['detrended_post']['r']} "
                f"(95% CI [{h1_skill['All-India']['detrended_post']['ci_low']}, {h1_skill['All-India']['detrended_post']['ci_high']}], "
                f"perm p = {h1_skill['All-India']['detrended_post']['p_perm']}); controlling for AMJ ONI gives "
                f"r = {h1_skill['All-India']['detrended_oni_amj_post']['r']} (p = {h1_skill['All-India']['detrended_oni_amj_post']['p_perm']})."
            ),
            "value": h1_skill["All-India"]["detrended_post"]["r"],
            "unit": "Pearson r",
            "ci_low": h1_skill["All-India"]["detrended_post"]["ci_low"],
            "ci_high": h1_skill["All-India"]["detrended_post"]["ci_high"],
            "p_value": h1_skill["All-India"]["detrended_post"]["p_perm"],
            "q_value": None,
            "n": 75,
            "null_model": "10,000-draw year permutation after linear detrending",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "While seasonal pre-monsoon land heating is physically necessary for the monsoon, year-to-year variations in those 9 days do not reliably predict seasonal rainfall anomalies.",
            "caveats": "Raw undetrended r is also reported; secular late-May warming can confound undetrended correlations.",
        },
        {
            "claim_id": "H1-HEARTLAND-003",
            "group": "H1",
            "title": "North/Central Heartland Nautapa heat vs. post-Nautapa monsoon",
            "statement_plain": (
                f"In the North/Central Heartland where Nautapa lore originates, detrended Nautapa Tmax correlates with "
                f"post-Nautapa rainfall at r = {h1_skill['Heartland']['detrended_post']['r']} "
                f"(95% CI [{h1_skill['Heartland']['detrended_post']['ci_low']}, {h1_skill['Heartland']['detrended_post']['ci_high']}], "
                f"perm p = {h1_skill['Heartland']['detrended_post']['p_perm']}); LOOCV RMSE skill over climatology is "
                f"{h1_skill['Heartland']['loocv_tmax']['rmse_skill_pct']}%."
            ),
            "value": h1_skill["Heartland"]["detrended_post"]["r"],
            "unit": "Pearson r",
            "ci_low": h1_skill["Heartland"]["detrended_post"]["ci_low"],
            "ci_high": h1_skill["Heartland"]["detrended_post"]["ci_high"],
            "p_value": h1_skill["Heartland"]["detrended_post"]["p_perm"],
            "q_value": None,
            "n": 75,
            "null_model": "10,000-draw year permutation after linear detrending",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Tested specifically in the eight Hindi-belt/central states where Nautapa is observed.",
            "caveats": "IMD 1.0 deg grid averages over district interiors.",
        },
        {
            "claim_id": "H1-FDR-004",
            "group": "H1",
            "title": "641-district FDR screen of Nautapa heat skill",
            "statement_plain": (
                f"Across {h1_tested} covered districts, {h1_fdr_sig} pass Benjamini-Hochberg FDR q < 0.05 "
                f"({h1_fdr_pos} positive, {h1_fdr_neg} negative) for detrended Nautapa Tmax predicting post-Nautapa rainfall."
            ),
            "value": h1_fdr_sig,
            "unit": "districts (q<0.05)",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": 0.05,
            "n": h1_tested,
            "null_model": "Benjamini-Hochberg FDR across 641 districts",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/district_results.csv",
            "steelman": "District-level testing checks whether localized signals exist that cancel in an all-India average.",
            "caveats": "Adjacent districts share spatial correlation in IMD 1.0 deg temperature cells.",
        },
        {
            "claim_id": "H2-GALNA-005",
            "group": "H2",
            "title": "All-India 'Nautapa galna' (wet Nautapa vs. post-Nautapa monsoon, 125 yrs)",
            "statement_plain": (
                f"Over 1901-2025 (n = 125), all-India Nautapa rainfall correlates with strictly post-Nautapa monsoon "
                f"rainfall at r = {h2_results['All-India']['nautapa_vs_post_125yr']['r']} "
                f"(95% CI [{h2_results['All-India']['nautapa_vs_post_125yr']['ci_low']}, {h2_results['All-India']['nautapa_vs_post_125yr']['ci_high']}], "
                f"perm p = {h2_results['All-India']['nautapa_vs_post_125yr']['p_perm']}). Wet-tertile Nautapa years "
                f"average {h2_results['All-India']['wet_minus_dry_mm']:+.1f} mm vs. dry-tertile years "
                f"(drought rate {h2_results['All-India']['drought_pct_wet_nautapa']}% vs. {h2_results['All-India']['drought_pct_dry_nautapa']}%)."
            ),
            "value": h2_results["All-India"]["nautapa_vs_post_125yr"]["r"],
            "unit": "Pearson r",
            "ci_low": h2_results["All-India"]["nautapa_vs_post_125yr"]["ci_low"],
            "ci_high": h2_results["All-India"]["nautapa_vs_post_125yr"]["ci_high"],
            "p_value": h2_results["All-India"]["nautapa_vs_post_125yr"]["p_perm"],
            "q_value": None,
            "n": 125,
            "null_model": "10,000-draw year permutation",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Early pre-monsoon showers in late May can reflect an early Kerala onset rather than a failed monsoon.",
            "caveats": "Strictly post-Nautapa (Jun 4-Sep 30) removes any 2-day overlap with Jun 1-2.",
        },
        {
            "claim_id": "H2-HEARTLAND-006",
            "group": "H2",
            "title": "Heartland 'Nautapa galna' (125 yrs)",
            "statement_plain": (
                f"In the North/Central Heartland (1901-2025), Nautapa rainfall correlates with strictly post-Nautapa "
                f"monsoon rainfall at r = {h2_results['Heartland']['nautapa_vs_post_125yr']['r']} "
                f"(95% CI [{h2_results['Heartland']['nautapa_vs_post_125yr']['ci_low']}, {h2_results['Heartland']['nautapa_vs_post_125yr']['ci_high']}], "
                f"perm p = {h2_results['Heartland']['nautapa_vs_post_125yr']['p_perm']}); wet-minus-dry tertile difference "
                f"is {h2_results['Heartland']['wet_minus_dry_mm']:+.1f} mm (95% CI [{h2_results['Heartland']['wet_minus_dry_ci_low']}, {h2_results['Heartland']['wet_minus_dry_ci_high']}])."
            ),
            "value": h2_results["Heartland"]["nautapa_vs_post_125yr"]["r"],
            "unit": "Pearson r",
            "ci_low": h2_results["Heartland"]["nautapa_vs_post_125yr"]["ci_low"],
            "ci_high": h2_results["Heartland"]["nautapa_vs_post_125yr"]["ci_high"],
            "p_value": h2_results["Heartland"]["nautapa_vs_post_125yr"]["p_perm"],
            "q_value": None,
            "n": 125,
            "null_model": "10,000-draw year permutation",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Tested directly in the Hindi-belt region where 'Rohini gale to Sawan sukhe' is recited.",
            "caveats": "Surya Siddhanta sensitivity check gives r = " + str(h2_results["Heartland"]["ss_ayanamsa_post_125yr"]["r"]) + ".",
        },
        {
            "claim_id": "H2-FDR-007",
            "group": "H2",
            "title": "641-district FDR screen of 'Nautapa galna'",
            "statement_plain": (
                f"Across {h2_tested} continuous-record districts over 1901-2025 (excluding 65 sparse-gauge border cells "
                f"with zero-filled early decades), {h2_fdr_sig} pass BH-FDR q < 0.05 in raw levels "
                f"({h2_fdr_neg} negative as lore predicts, {h2_fdr_pos} positive); under year-to-year first differences "
                f"(removing multi-decadal drift), {h2d_fdr_sig} districts pass q < 0.05 ({h2d_fdr_neg} negative, {h2d_fdr_pos} positive)."
            ),
            "value": h2_fdr_sig,
            "unit": "districts (q<0.05)",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": 0.05,
            "n": h2_tested,
            "null_model": "Benjamini-Hochberg FDR across 641 districts",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/district_results.csv",
            "steelman": "Tests whether any subregion of India exhibits a reproducible negative Nautapa-rain relationship.",
            "caveats": "Exploratory spatial screening across 641 correlated districts.",
        },
        {
            "claim_id": "H3-NJATTUVELA-008",
            "group": "H3",
            "title": "Thiruvathira (Ardra) Njattuvela genuinely marks Kerala's monsoon peak",
            "statement_plain": (
                f"Across 1901-2025, Kerala receives a mean of {ardra_row['kerala_mm_per_day']} mm/day "
                f"({ardra_row['kerala_mean_mm']} mm total, {ardra_row['kerala_wetday_pct']}% wet days >= 2.5 mm) during "
                f"Thiruvathira (Ardra) Njattuvela (~{ardra_row['typical_start_2025']}), ranking #{kerala_ardra_rank_rain}/27 "
                f"in daily intensity and #{kerala_ardra_rank_wet}/27 in wet-day frequency, with CV = {ardra_row['kerala_cv_pct']}%."
            ),
            "value": ardra_row["kerala_mm_per_day"],
            "unit": "mm/day",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": None,
            "n": 125,
            "null_model": "Rank across all 27 solar Nakshatras",
            "category": "climatology",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/nakshatra_climatology.csv",
            "steelman": "Kerala's Njattuvela calendar accurately encodes the seasonal peak of southwest monsoon moisture for planting pepper and paddy.",
            "caveats": "Interannual CV remains substantial even during peak monsoon (extending De et al. 2004).",
        },
        {
            "claim_id": "H3-SKILL-009",
            "group": "H3",
            "title": "Thiruvathira rainfall vs. rest-of-season Kerala monsoon",
            "statement_plain": (
                f"In Kerala (1901-2025), rainfall during Thiruvathira (Ardra) correlates with subsequent "
                f"post-Ardra monsoon rainfall (early Jul-Sep 30) at r = {kerala_ardra_vs_post['r']} "
                f"(95% CI [{kerala_ardra_vs_post['ci_low']}, {kerala_ardra_vs_post['ci_high']}], perm p = {kerala_ardra_vs_post['p_perm']})."
            ),
            "value": kerala_ardra_vs_post["r"],
            "unit": "Pearson r",
            "ci_low": kerala_ardra_vs_post["ci_low"],
            "ci_high": kerala_ardra_vs_post["ci_high"],
            "p_value": kerala_ardra_vs_post["p_perm"],
            "q_value": None,
            "n": 125,
            "null_model": "10,000-draw year permutation",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Njattuvela succeeds as a climatological planting calendar rather than a seasonal anomaly predictor.",
            "caveats": "State-mean Kerala rainfall averages coastal and highland Western Ghats gradients.",
        },
        {
            "claim_id": "H4-HATHIYA-010",
            "group": "H4",
            "title": "Hathiya (Hasta) rainfall volatility and failure rate in the Indo-Gangetic belt",
            "statement_plain": (
                f"In the Hathiya belt (UP, Bihar, Jharkhand, MP, WB) over 1901-2025, Hasta Nakshatra (~{hasta_row['typical_start_2025']}) "
                f"averages {h4_res['hathiya_mean_mm']} mm (median {h4_res['hathiya_median_mm']} mm) with extreme volatility "
                f"(CV = {h4_res['hathiya_cv_pct']}%) and fails (< 10 mm regional mean) in {h4_res['hathiya_dry10mm_pct']}% of years. "
                f"The 1901-2025 Theil-Sen trend is {h4_res['hathiya_trend_1901_2025']['slope_decade']:+.2f} mm/decade "
                f"(MK p = {h4_res['hathiya_trend_1901_2025']['p']})."
            ),
            "value": h4_res["hathiya_cv_pct"],
            "unit": "CV %",
            "ci_low": None,
            "ci_high": None,
            "p_value": h4_res["hathiya_trend_1901_2025"]["p"],
            "q_value": None,
            "n": 125,
            "null_model": "Mann-Kendall trend test over 125 years",
            "category": "climatology",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/nakshatra_climatology.csv",
            "steelman": "Ghagh's intense anxiety over Hathiya reflects genuine agricultural risk: withdrawal-phase rainfall is crucial yet highly erratic.",
            "caveats": "Regional average smooths district-level dry failures (district dry-failure rates are higher; see district_results.csv).",
        },
        {
            "claim_id": "H4-MAGHA-011",
            "group": "H4",
            "title": "Ghagh cross-nakshatra link: Magha vs. Hathiya rainfall",
            "statement_plain": (
                f"In the Hathiya belt (1901-2025), Magha Nakshatra rainfall correlates with later Hathiya (Hasta) "
                f"rainfall at r = {h4_res['magha_vs_hathiya']['r']} (95% CI [{h4_res['magha_vs_hathiya']['ci_low']}, "
                f"{h4_res['magha_vs_hathiya']['ci_high']}], perm p = {h4_res['magha_vs_hathiya']['p_perm']})."
            ),
            "value": h4_res["magha_vs_hathiya"]["r"],
            "unit": "Pearson r",
            "ci_low": h4_res["magha_vs_hathiya"]["ci_low"],
            "ci_high": h4_res["magha_vs_hathiya"]["ci_high"],
            "p_value": h4_res["magha_vs_hathiya"]["p_perm"],
            "q_value": None,
            "n": 125,
            "null_model": "10,000-draw year permutation",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Intraseasonal monsoon active/break oscillations decorrelate over 4-6 weeks, explaining weak mid-to-late-season persistence.",
            "caveats": "Tests rainfall volume rather than wind-direction proverbs not recorded in IMD rain grids.",
        },
        {
            "claim_id": "H5-LAG192-012",
            "group": "H5",
            "title": "Varahamihira Brihat Samhita 195-lunar-day (~192-day) lag rule",
            "statement_plain": (
                f"Across 124 matched winter-to-monsoon seasons (1901/02-2024/25), 7-day smoothed all-India rainfall anomalies "
                f"lagged by 192 solar days correlate at r = {lag192_row['all_india_r_7d_anom']} "
                f"(year-permutation p = {lag192_row['all_india_p_yrperm']}; CMZ r = {lag192_row['cmz_r_7d_anom']}, "
                f"p = {lag192_row['cmz_p_yrperm']}). Total winter (Dec 1-Mar 15) vs. matched monsoon rainfall gives "
                f"all-India r = {lag192_row['all_india_seasonal_r']} (p = {lag192_row['all_india_seasonal_p']})."
            ),
            "value": lag192_row["all_india_r_7d_anom"],
            "unit": "Pearson r",
            "ci_low": lag192_row["all_india_seasonal_ci_low"],
            "ci_high": lag192_row["all_india_seasonal_ci_high"],
            "p_value": lag192_row["all_india_p_yrperm"],
            "q_value": None,
            "n": 124,
            "null_model": "10,000-draw year-block permutation preserving within-season autocorrelation",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/lag192_scan.csv",
            "steelman": "Varahamihira's Garbha-Lakshana also mentions clouds, halos, winds, and thunder, not just gauge precipitation; rainfall alone tests only the precipitation observable.",
            "caveats": "Full 180-205 day lag scan reported in data/lag192_scan.csv.",
        },
        {
            "claim_id": "H6-PREC-013",
            "group": "H6",
            "title": "Sidereal precession has shifted Rohini (Nautapa) by ~21 days since Varahamihira (550 CE)",
            "statement_plain": (
                f"Because Nakshatras are sidereal while monsoon insolation is tropical, Lahiri Rohini ingress has drifted "
                f"from {p550['rohini_tropical_mmdd']} in 550 CE ({p550['shift_vs_2026_days']:+.1f} d vs. 2026) and "
                f"{p1650['rohini_tropical_mmdd']} in 1650 CE ({p1650['shift_vs_2026_days']:+.1f} d) to "
                f"{p2026['rohini_tropical_mmdd']} in 2026, and will reach {p2500['rohini_tropical_mmdd']} in 2500 CE "
                f"({p2500['shift_vs_2026_days']:+.1f} d). In 550 CE, Rohini sat 3 weeks earlier in the warming ramp "
                f"(Heartland Tmax {p550['hl_nautapa_tmax_c']} C vs. {p2026['hl_nautapa_tmax_c']} C today); by 2500 CE, "
                f"it drifts past the thermal peak into early monsoon cooling ({p2500['hl_nautapa_tmax_c']} C)."
            ),
            "value": round(abs(float(p550["shift_vs_2026_days"])), 2),
            "unit": "days (550-2026 CE)",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": None,
            "n": 12,
            "null_model": "Exact Swiss Ephemeris Lahiri sidereal vs. tropical vernal equinox",
            "category": "astronomy",
            "script": "scripts/01_ephemeris_and_enso.py",
            "data_file": "data/precession_alignment.csv",
            "steelman": "Precession actually carried Rohini INTO the late-May Heartland thermal maximum during the 17th-21st centuries — explaining why modern Nautapa feels so accurately timed today, even though it cannot stay locked to peak heat over millennia.",
            "caveats": "Evaluated against modern 1951-2025 IMD climatology; paleoclimate monsoon seasonality in 550 CE also varied slightly.",
        },
        {
            "claim_id": "H1-ONI-BENCH-014",
            "group": "H1",
            "title": "ENSO (ONI) benchmark vs. Nautapa predictors (1951-2025)",
            "statement_plain": (
                f"Over 1951-2025, contemporaneous JJA Oceanic Nino Index (ENSO) gives all-India post-Nautapa LOOCV "
                f"RMSE skill of {h1_skill['All-India']['loocv_oni_jja']['rmse_skill_pct']}% "
                f"(pre-monsoon AMJ ONI: {h1_skill['All-India']['loocv_oni_amj']['rmse_skill_pct']}%), compared with "
                f"{h1_skill['All-India']['loocv_tmax']['rmse_skill_pct']}% for Nautapa Tmax and "
                f"{h2_results['All-India']['loocv_rain_125yr']['rmse_skill_pct']}% for Nautapa rainfall (125 yrs)."
            ),
            "value": h1_skill["All-India"]["loocv_oni_jja"]["rmse_skill_pct"],
            "unit": "% RMSE skill",
            "ci_low": None,
            "ci_high": None,
            "p_value": None,
            "q_value": None,
            "n": 75,
            "null_model": "Leave-one-year-out CV against expanding/sample climatology mean",
            "category": "forecast_skill",
            "script": "scripts/02_analyse_imd.py",
            "data_file": "data/annual_series.csv",
            "steelman": "Provides an objective physical benchmark showing what genuine interannual skill looks like on the exact same dataset.",
            "caveats": "JJA ONI is contemporaneous with the monsoon; AMJ ONI is partially pre-monsoon (includes June).",
        },
    ]

    summary_payload = {
        "h1_peak": h1_peak,
        "h1_skill": h1_skill,
        "h2_results": h2_results,
        "h3_kerala": {
            "ardra_rank_rain": kerala_ardra_rank_rain,
            "ardra_rank_wet": kerala_ardra_rank_wet,
            "ardra_vs_post": kerala_ardra_vs_post,
        },
        "h4_hathiya": h4_res,
        "h5_lag192": lag192_row,
        "spatial_fdr": {
            "h1": {"tested": h1_tested, "sig": h1_fdr_sig, "pos": h1_fdr_pos, "neg": h1_fdr_neg},
            "h2": {"tested": h2_tested, "sig": h2_fdr_sig, "pos": h2_fdr_pos, "neg": h2_fdr_neg},
            "h2_diff": {"tested": h2_tested, "sig": h2d_fdr_sig, "pos": h2d_fdr_pos, "neg": h2d_fdr_neg},
            "h4": {"tested": h4_tested, "sig": h4_fdr_sig, "pos": h4_fdr_pos, "neg": h4_fdr_neg},
        },
    }

    (DATA / "claims.json").write_text(
        json.dumps({"claims": claims, "summary": summary_payload}, indent=2) + "\n", encoding="utf-8"
    )

    # Compact app payload (annual arrays + 27 nakshatras + precession + 365d climatology + district summaries)
    app_data = {
        "meta": {
            "rain_years": [1901, 2025],
            "temp_years": [1951, 2025],
            "n_districts": n_dist,
            "seed": SEED,
        },
        "summary": summary_payload,
        "claims": claims,
        "annual": {
            "years": RAIN_YEARS,
            "All-India": {
                "nautapa_rain": [round(float(x), 1) for x in reg_nautapa_rain[:, reg_idx["All-India"]]],
                "post_rain": [round(float(x), 1) for x in reg_post_nautapa_rain[:, reg_idx["All-India"]]],
                "jjas_rain": [round(float(x), 1) for x in reg_jjas_rain[:, reg_idx["All-India"]]],
                "nautapa_tmax_51": [round(float(x), 2) for x in reg_nautapa_tmax[:, reg_idx["All-India"]]],
            },
            "CMZ": {
                "nautapa_rain": [round(float(x), 1) for x in reg_nautapa_rain[:, reg_idx["CMZ"]]],
                "post_rain": [round(float(x), 1) for x in reg_post_nautapa_rain[:, reg_idx["CMZ"]]],
                "jjas_rain": [round(float(x), 1) for x in reg_jjas_rain[:, reg_idx["CMZ"]]],
                "nautapa_tmax_51": [round(float(x), 2) for x in reg_nautapa_tmax[:, reg_idx["CMZ"]]],
            },
            "Heartland": {
                "nautapa_rain": [round(float(x), 1) for x in reg_nautapa_rain[:, reg_idx["Heartland"]]],
                "post_rain": [round(float(x), 1) for x in reg_post_nautapa_rain[:, reg_idx["Heartland"]]],
                "jjas_rain": [round(float(x), 1) for x in reg_jjas_rain[:, reg_idx["Heartland"]]],
                "nautapa_tmax_51": [round(float(x), 2) for x in reg_nautapa_tmax[:, reg_idx["Heartland"]]],
            },
            "Kerala": {
                "nautapa_rain": [round(float(x), 1) for x in reg_nautapa_rain[:, reg_idx["Kerala"]]],
                "post_rain": [round(float(x), 1) for x in reg_post_nautapa_rain[:, reg_idx["Kerala"]]],
                "jjas_rain": [round(float(x), 1) for x in reg_jjas_rain[:, reg_idx["Kerala"]]],
                "ardra_rain": [round(float(x), 1) for x in nak_rain_mm[:, 5, kerala_ci]],
                "post_ardra_rain": [round(float(x), 1) for x in reg_post_ardra_rain[:, reg_idx["Kerala"]]],
                "nautapa_tmax_51": [round(float(x), 2) for x in reg_nautapa_tmax[:, reg_idx["Kerala"]]],
            },
            "Hathiya_Belt": {
                "nautapa_rain": [round(float(x), 1) for x in reg_nautapa_rain[:, reg_idx["Hathiya_Belt"]]],
                "post_rain": [round(float(x), 1) for x in reg_post_nautapa_rain[:, reg_idx["Hathiya_Belt"]]],
                "jjas_rain": [round(float(x), 1) for x in reg_jjas_rain[:, reg_idx["Hathiya_Belt"]]],
                "hathiya_rain": [round(float(x), 1) for x in hathiya_series],
                "magha_rain": [round(float(x), 1) for x in magha_series],
                "nautapa_tmax_51": [round(float(x), 2) for x in reg_nautapa_tmax[:, reg_idx["Hathiya_Belt"]]],
            },
            "oni_jja_51": [None if not math.isfinite(x) else round(float(x), 2) for x in oni_jja_75],
            "oni_amj_51": [None if not math.isfinite(x) else round(float(x), 2) for x in oni_amj_75],
        },
        "clim365": {
            "ai_tmax": [round(float(x), 2) for x in clim_tmax_365[:, ai_k]],
            "hl_tmax": [round(float(x), 2) for x in clim_tmax_365[:, hl_k]],
            "cmz_tmax": [round(float(x), 2) for x in clim_tmax_365[:, cmz_k]],
            "ai_rain": [round(float(x), 2) for x in clim_rain_365[:, ai_k]],
            "kerala_rain": [round(float(x), 2) for x in clim_rain_365[:, reg_idx["Kerala"]]],
            "kerala_wet": [round(float(x * 100.0), 1) for x in clim_wet_365[:, reg_idx["Kerala"]]],
            "hb_rain": [round(float(x), 2) for x in clim_rain_365[:, reg_idx["Hathiya_Belt"]]],
        },
        "nakshatras": nak_rows,
        "lag_scan": lag_rows,
        "precession": prec_rows,
        "districts": [
            {
                "id": r["censuscode"],
                "d": r["district"],
                "s": r["state"],
                "r": r["macro_region"],
                "lat": r["lat"],
                "lon": r["lon"],
                "jjas": r["jjas_mean_mm"],
                "nr": r["nautapa_rain_mean_mm"],
                "tx": r["nautapa_tmax_mean_c"],
                "rk": r["nautapa_tmax_rank_357"],
                "h1r": r["h1_r_det"],
                "h1q": r["h1_q_det"],
                "h2r": r["h2_r_125yr"],
                "h2q": r["h2_q_125yr"],
                "h2dr": r["h2_r_diff"],
                "h2dq": r["h2_q_diff"],
                "h4m": r["h4_hathiya_mean_mm"],
                "h4cv": r["h4_hathiya_cv_pct"],
                "h4d": r["h4_hathiya_dry10_pct"],
                "h4sl": r["h4_slope_mm_dec"],
                "h4q": r["h4_q_mk"],
            }
            for r in dist_rows
        ],
    }
    (DATA / "app_data.json").write_text(json.dumps(app_data, separators=(",", ":")), encoding="utf-8")

    # Print executive summary to stdout
    print("\n=== ANS/NAUTAPA AUDIT SUMMARY ===")
    for c in claims:
        print(f"[{c['claim_id']}] {c['title']}\n   -> {c['statement_plain']}")
    print("Done! All outputs written to", DATA)


if __name__ == "__main__":
    main()
