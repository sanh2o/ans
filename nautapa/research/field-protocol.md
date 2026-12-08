# Prospective Field & Verification Protocol — Nautapa & Njattuvela 2027

Like the prospective protocols in `ANS` (Thanjavur 21 Dec 2026) and `ANS/Sumerpur`, this document sets out a transparent, pre-committed public check that any reader, student, or weather observer in India can run during the **2027 monsoon cycle** — before the 2027 outcomes are known.

---

## 1. Exact Astronomical Windows for 2027 (Lahiri Ayanamsa, IST)

Computed from Swiss Ephemeris (`SIDM_LAHIRI`, UTC+05:30):
- **Rohini Ingress (Nautapa Day 1):** **25 May 2027** → 9-day Nautapa window: **25 May – 2 June 2027**.
- **Strictly Post-Nautapa Monsoon Verification Window:** **3 June – 30 September 2027** (zero day overlap with Nautapa).
- **Thiruvathira (Ardra) Njattuvela:** **22 June – 5 July 2027** (Kerala planting window).
- **Hathiya (Hasta) Nakshatra:** **27 September – 10 October 2027** (Indo-Gangetic harvest / rabi moisture window).

---

## 2. What to Record During Nautapa 2027 (25 May – 2 June 2027)

1. **Official Gauge Record (No Cherry-Picking):**
   - Pick your district *before* 25 May 2027 and log its daily IMD district rainfall (from `mausam.imd.gov.in` Daily District Rainfall bulletins) and nearest IMD synoptic station daily $T_{\max}$ for all 9 days (`25 May – 2 June`).
   - Record both: (a) 9-day total rainfall (mm) and count of rainy days ($\ge 2.5$ mm), and (b) 9-day mean $T_{\max}$ (°C) and anomaly relative to the 1951–2025 district mean in `data/district_results.csv`.
2. **Pre-Commit the Lore Prediction vs. the Climatology / ENSO Baseline:**
   - **Traditional Nautapa rule:** Predicts below-normal June–September rainfall if your district experiences a wet/cool Nautapa (*Nautapa galna*), or above-normal rainfall if Nautapa burns hot and dry.
   - **Baseline reference:** Predicts the district's 1901–2025 long-period average (`jjas_mean_mm` in `data/district_results.csv`), adjusted for NOAA CPC's May 2027 ENSO outlook (El Niño lowers All-India monsoon odds; La Niña raises them).
3. **Avoid Post-Hoc Redefinition:**
   - Do not shift the Nautapa dates after seeing when a heatwave or thunderstorm occurs; lock the window strictly to Lahiri Rohini ingress (25 May – 2 June 2027).

---

## 3. Scoring Criteria (After 30 September 2027)

1. **Single-year caution:** A single season (2027) cannot confirm or refute a probabilistic rule — even a random coin agrees with the monsoon 50% of the time, and a "normal monsoon" occurs in ~70–75% of all years regardless.
2. **How to update the 125-year record cleanly:** Once IMD releases `rain_2027.bin` and `tmax_2027.bin`, append 2026 and 2027 to `$HYDRODATA_DIR/`, re-run `scripts/01_ephemeris_and_enso.py` and `scripts/02_analyse_imd.py`, and inspect whether adding new seasons shifts the 95% bootstrap confidence intervals of `H1`–`H5` meaningfully away from zero.
3. **What would change our conclusions:** Discovering a statistically significant negative first-differenced correlation ($q < 0.05$) across a contiguous North/Central Indian sub-region using station-level synoptic wind/humidity variables (not present in daily rain grids) would genuinely refine the scope of `H2` and `H5`.
