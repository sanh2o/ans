# Pre-Registered Analysis Plan — ANS/Nautapa

**Project:** `ANS/Nautapa` — *Nautapa, Nakshatras, and the Monsoon: A 125-Year Empirical Audit of Traditional Indian Rainfall Lore*  
**Status:** Pre-registered before running IMD correlation analyses (`2026-12-08`).  
**Epistemic charter:** Follows the non-partisan, layered audit standard of `PanchangAudit` and `ANS/Sumerpur`. Never use "debunk", "myth", "superstition", or "pseudoscience" as verdict words. Distinguish (a) **climatological calendar utility** (encoding the mean annual cycle into memorable 9–14 day markers — genuinely useful before modern calendars), (b) **interannual forecasting skill** (predicting whether a *specific* year will be wet or dry beyond climatology and ENSO), and (c) **astronomical frame drift** (sidereal *Nirayana* Nakshatras precessing relative to the tropical *Sayana* solar season).

---

## 1. Datasets & Exact Definitions

1. **Daily Rainfall (`1901–2025`, `n = 125` years):** IMD $0.25^\circ \times 0.25^\circ$ gridded daily rainfall (Pai et al., 2014, *MAUSAM* 65(1):1–18), local binary archive `$HYDRODATA_DIR/imd_rain/rain_YYYY.bin` (`129 × 135` grid, `6.5°–38.5° N`, `66.5°–100.0° E`, little-endian `float32`, missing `< 0`).
2. **Daily Temperature (`1951–2025`, `n = 75` years):** IMD $1.0^\circ \times 1.0^\circ$ gridded daily $T_{\max}$ and $T_{\min}$ (Srivastava et al., 2009, *Atmos. Sci. Lett.* 10(4):249–254, extended by IMD), local archive `$HYDRODATA_DIR/imd_temp/tmax_YYYY.bin` and `tmin_YYYY.bin` (`31 × 31` grid, `7.5°–37.5° N`, `67.5°–97.5° E`, valid `-50 < T < 90`, `tmax >= tmin`).
3. **Administrative Units:** 641 Census 2011 Indian districts (`TeraIndia/main/themes/monsoon-water/results/districts_meta.json` and `web/data/india_districts_geo.json`, derived from DataMeet `2011_Dist.shp`), plus:
   - **All-India** area-weighted mean (cosine-latitude weighted across valid land grid cells),
   - **Core Monsoon Zone (CMZ):** $18^\circ\text{–}28^\circ\text{ N}, 73^\circ\text{–}82^\circ\text{ E}$ (Rajeevan et al., 2010),
   - **6 Macro-Regions** (Himalayan/North, Indo-Gangetic Plain, Arid/Semi-Arid West, Central Highlands, Peninsular/Deccan, East/Northeast & Islands),
   - **State aggregates** (specifically Kerala for *Njattuvela*; UP + Bihar + MP + Rajasthan for *Nautapa* & *Hathiya*).
4. **Astronomical Solar Nakshatra Ingress (`550 CE – 2500 CE`):** Computed with Swiss Ephemeris (`pyswisseph`) using the official Indian **Lahiri (Chitra Paksha)** ayanamsa (`SIDM_LAHIRI`) as primary and **Surya Siddhanta** (`SIDM_SURYASIDDHANTA`) as sensitivity check. Each solar Nakshatra $k \in \{0,\dots,26\}$ spans sidereal solar longitude $[k \cdot \frac{40}{3}^\circ,\ (k+1)\cdot \frac{40}{3}^\circ)$.
   - **Rohini** ($k = 3$, $40^\circ00'$–$53^\circ20'$): **Nautapa** is operationally defined as the civil IST date of Rohini ingress plus the following 8 days (9 consecutive days total; sensitivity check: full Rohini window of 13–14 days).
   - **Ardra / Thiruvathira** ($k = 5$, $66^\circ40'$–$80^\circ00'$): Kerala *Thiruvathira Njattuvela*.
   - **Hasta / Hathiya** ($k = 12$, $160^\circ00'$–$173^\circ20'$): North/East Indian *Hathiya* Nakshatra.
5. **ENSO Control (`1950–2025`):** NOAA PSL Oceanic Niño Index (`oni.data`, 3-month running mean ERSSTv5 Niño 3.4 anomaly), using pre-monsoon **AMJ** (April–May–June) and contemporaneous **JJA** (June–July–August) ONI to test whether any folk predictor adds skill beyond ENSO.

---

## 2. Pre-Registered Hypotheses & Statistical Protocol

All confidence intervals use **10,000-iteration bootstrap resampling** (seed `20261208`); all $p$-values for interannual skill are checked with **10,000-draw exact/Monte Carlo year-permutation nulls**. All 641-district spatial tests apply **Benjamini–Hochberg FDR** correction ($q < 0.05$).

### H1 — Nautapa Heat Signal (1951–2025, $n = 75$ years)
- **Lore tested:** Intense heat during the 9-day Nautapa (Rohini ingress + 8 days, ~May 25–Jun 2) predicts above-normal JJAS monsoon rainfall.
- **Climatology test (H1a):** Rank the mean 9-day Nautapa $T_{\max}$ against all 357 overlapping 9-day windows of the calendar year across All-India, CMZ, and 641 districts. Does Nautapa genuinely mark India’s annual thermal peak?
- **Interannual skill test (H1b):** Pearson $r$, Spearman $\rho$, and partial correlation controlling for (i) linear calendar year (detrending secular warming) and (ii) AMJ/JJA ONI, between Nautapa mean $T_{\max}$ and:
  - Total JJAS rainfall (Jun 1–Sep 30), and
  - Strictly post-Nautapa monsoon rainfall (Jun 4–Sep 30, zero date overlap!).
- **Steelman:** Even if Nautapa heat does not predict interannual JJAS total, the thermal low over northwest/central India in late May is a real physical prerequisite of the seasonal monsoon circulation; the lore correctly identifies the peak heating phase of the annual cycle.

### H2 — *Nautapa Galna* (Rain During Nautapa Predicts Monsoon Failure, 1901–2025, $n = 125$ years)
- **Lore tested:** *"रोहिणी गले तो सावन सूखे"* — rain falling during the 9-day Nautapa window signals a weak or failed monsoon.
- **Tests:**
  - Continuous correlation ($r$, $\rho$) between 9-day Nautapa rainfall (and full 14-day Rohini rainfall) and strictly post-Nautapa monsoon rainfall (Jun 4–Sep 30, plus full JJAS) across All-India, CMZ, North/Central heartland (UP + MP + Rajasthan + Bihar), and all 641 districts (BH-FDR $q < 0.05$).
  - Categorical tertile / rainy-day comparison: mean post-Nautapa rainfall in wettest-tertile vs. driest-tertile Nautapa years, plus drought rate (JJAS $< 90\%$ of LPA).
  - Out-of-sample leave-one-year-out (LOOCV) forecast RMSE vs. climatology mean and vs. ONI linear benchmark (1951–2025).
- **Steelman:** Early pre-monsoon convective/cyclonic rain in late May can transiently cool land surfaces, or coincide with early Kerala onset (~Jun 1) — wait: early onset in Kerala might actually produce *positive* or *negative* regional correlations depending on latitude! Testing all 641 districts separately avoids hiding opposite-sign regional effects inside an all-India average.

### H3 — Kerala *Njattuvela* Solar-Nakshatra Calendar (1901–2025, $n = 125$ years)
- **Lore tested:** The 27 solar *Njattuvelas* structure Kerala’s agricultural calendar, with *Thiruvathira (Ardra) Njattuvela* (~Jun 22–Jul 5) famous for steady, reliable monsoon rain.
- **Tests:**
  - Compute 125-year mean daily rainfall (mm/day), wet-day probability ($\ge 2.5$ mm/day), and interannual Coefficient of Variation (CV) across all 27 solar Nakshatras for Kerala (all 14 districts) and All-India (extending De, Joshi & Prakasa Rao 2004 from 30–60 yr station subsets to 125-yr gridded records).
  - Test whether *Ardra* ranks at or near #1 in wet-day reliability in Kerala.
  - Test whether wet *Ardra* predicts subsequent Jul–Sep rainfall (forecast skill vs. climatological utility).

### H4 — *Hathiya* (Hasta Nakshatra, ~Sep 27–Oct 10) & *Ghagh–Bhadli* Agronomic Windows (1901–2025, $n = 125$ years)
- **Lore tested:** *Hathiya* rain in the Indo-Gangetic Plain (UP, Bihar, Jharkhand, MP) is critical for kharif rice grain-filling and rabi sowing moisture, but famously erratic.
- **Tests:**
  - 125-year *Hathiya* total rainfall mean, median, CV, and "dry Hathiya" failure rate ($< 10$ mm total across the ~14-day window) across Indo-Gangetic districts.
  - Mann–Kendall + Theil–Sen 1901–2025 trend in *Hathiya* rainfall and late-monsoon timing.
  - Test the *Ghagh* proverb linking *Magha* / *Purva Phalguni* rain to *Hathiya* rain (cross-nakshatra lag correlation).

### H5 — Varahamihira’s *Brihat Samhita* 195-Day *Garbha-Lakshana* Lag Rule (1901–2025, $n = 124$ winter→monsoon pairs)
- **Lore tested:** *Brihat Samhita* Ch. 21 describes winter sky/precipitation "conception" signs delivering rain 195 lunar days (~192 solar days) later.
- **Tests:**
  - Daily and 7-day-smoothed lag-192-day rainfall correlation between winter (Dec 1 – Mar 15) and monsoon (Jun 11 – Sep 23) across 124 paired years, plus seasonal total correlation (DJFM winter rain vs. JJAS monsoon rain) and a lag scan across 180–205 days (multiple-testing corrected!).

### H6 — Sidereal Precession vs. Tropical Monsoon Alignment (`550 CE → 2500 CE`)
- **Physics:** Precession shifts Lahiri sidereal solar Nakshatra dates by ~1 day per 71.6 years (~14 days per millennium).
- **Tests:**
  - Tabulate exact proleptic Gregorian ingress dates of Rohini (Nautapa), Ardra (*Thiruvathira*), and Hasta (*Hathiya*) at `550 CE` (Varahamihira), `1200 CE`, `1650 CE` (Ghagh era), `1901 CE`, `2026 CE`, and `2500 CE`.
  - Shift the 9-day Nautapa window in the 1951–2025 IMD $T_{\max}$ climatology back to its `550 CE` and `1650 CE` tropical calendar dates and forward to `2500 CE`: quantify how precession moves Nautapa **into and out of** India’s true peak heat window (and moves *Thiruvathira* relative to Kerala’s true peak rainfall!).

---

## 3. Claim Ledger Schema

Every quantitative number cited in the paper or web app is exported to `data/claims.json` with:
`claim_id`, `group` (`H1`–`H6`), `title`, `statement_plain`, `value`, `unit`, `ci_low`, `ci_high`, `p_value`, `q_value`, `n`, `null_model`, `category` (`climatology | forecast_skill | trend | astronomy | descriptive`), `script`, `data_file`, `steelman`, `caveats`.

---

## 4. Planned Deliverables

1. `scripts/01_ephemeris_and_enso.py` — Swiss Ephemeris solar Nakshatra catalog (`550–2500 CE`, Lahiri & Surya Siddhanta) + NOAA ONI fetch & SHA-256 lock.
2. `scripts/02_analyse_imd.py` — Vectorized 125-year IMD rainfall & 75-year IMD temperature audit across All-India, CMZ, 6 macro-regions, states, and 641 districts; outputs compact CSV/JSON tables + `data/claims.json` + web-app payload.
3. `scripts/03_figures.py` — Publication-grade vector PDF/SVG figures for the paper.
4. `paper/nautapa-and-the-monsoon.tex` & `paper/nautapa-and-the-monsoon.pdf` — Complete LaTeX preprint compiled via `tectonic`.
5. `app/index.html` — Self-contained, offline-capable interactive explorer (641-district map/selector, Nautapa 125-yr scatter & hit/miss inspector, 27-Nakshatra Kerala/India *Njattuvela* wheel, precession epoch slider `550 CE → 2500 CE`, interactive SHA-256 claim ledger).
6. `research/field-protocol.md` — Prospective 2027 Nautapa & *Njattuvela* citizen-verification protocol.
7. `README.md`, `SHA256SUMS.txt`, and `HANDOFF.md`.
