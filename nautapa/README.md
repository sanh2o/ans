# Nautapa, Nakshatras, and the Monsoon (1901–2025)

A 125-year empirical and archaeoastronomical audit of India's best-known traditional monsoon proverbs — testing **Nautapa** (*Rohini* heat & *Nautapa galna* rain), Kerala's **27-Nakshatra *Njattuvela*** calendar (*Thiruvathira*), Indo-Gangetic ***Hathiya*** (*Hasta*) volatility and *Ghagh–Bhaddari* links, Varahamihira's ***Brihat Samhita* 195-lunar-day lag**, and **1,950 years of sidereal precession (`550 CE – 2500 CE`)** against IMD gridded rainfall (`1901–2025`), IMD gridded temperature (`1951–2025`), NOAA ONI, and Swiss Ephemeris.

[Open the offline explorer](app/index.html) · [Read the paper](paper/nautapa-and-the-monsoon.pdf) · [Editable preprint source](paper/preprint-source.tar.gz) · [Pre-registered analysis plan](research/ANALYSIS_PLAN.md) · [Primary sources](research/sources.md) · [2027 field protocol](research/field-protocol.md)

---

## Executive Summary

Across all six pre-registered hypotheses (`H1–H6`), the evidence separates **climatological calendar accuracy** from **interannual forecasting skill**:

| Hypothesis | What Was Tested | Headline Finding | Verdict |
|---|---|---|---|
| **H1a** | Nautapa thermal climax (`1951–2025`, `n = 75`) | Heartland mean `40.33 °C` (rank **#9/357**); All-India `37.04 °C` (**#10/357**) | **Confirmed as calendar** (within `0.09 °C` of peak) |
| **H1b** | Nautapa $T_{\max} \to$ strictly post-Nautapa rain (`Jun 4–Sep 30`) | All-India detrended `r = +0.051` (`p = 0.658`); Heartland `r = +0.142` (`p = 0.215`); **0/635** FDR `q < 0.05` | **No interannual skill** (`LOOCV = -1.23%` All-India) |
| **H2** | *Nautapa galna* (wet Nautapa $\to$ drought, `1901–2025`, `n = 125`) | All-India `r = +0.121` (`p = 0.181`); Heartland `r = +0.003` (`p = 0.978`, drought rate **23.8% vs. 23.8%**); first-diff FDR: **2 neg / 16 pos** of 635 | **No drought signal** |
| **H3** | Kerala *Thiruvathira (Ardra) Njattuvela* (`1901–2025`) | `20.4 mm/day`, `93.2%` wet days (**#2/27** intensity, **#3/27** wet freq); `CV = 46.3%`; skill `r = +0.040` (`p = 0.663`) | **Confirmed as planting calendar**, not anomaly predictor |
| **H4** | Indo-Gangetic *Hathiya (Hasta)* (`1901–2025`) | Mean `48.2 mm`, `CV = 70.5%`, median district `<10 mm` failure **35.2%**; trend `-0.01 mm/dec`; *Magha→Hasta* `r = +0.090` | **Confirmed as agronomic hazard**, no cross-nakshatra link |
| **H5** | *Brihat Samhita* 195-lunar-day (`~192 d`) lag (`124` seasons) | All-India 7-day anomaly `r = +0.008` (`p = 0.752`); flat across `180–205 d` scan | **No precipitation lag signal** |
| **H6** | Sidereal precession (`550 CE → 2500 CE`, Lahiri) | *Rohini*: `May 04 (550)` $\to$ `May 20 (1650)` $\to$ `May 25 (2026)` $\to$ `Jun 01 (2500)` (`+20.7 d` since Varahamihira) | **Moving target** — carried Nautapa *into* the Heartland peak by 1650 CE |
| **Benchmark** | ENSO (`JJA ONI`, `1951–2025`) | All-India LOOCV RMSE skill **`+14.27%`** (`AMJ ONI: +2.00%`) | Confirms genuine interannual skill is detectable on this exact dataset |

---

## Reproduce

Using the local Python environment (`python3` with `numpy`, `scipy`, `matplotlib`, `swisseph`) and `tectonic` (`tectonic`), from this folder:

```sh
PY=python3
$PY scripts/01_ephemeris_and_enso.py
$PY scripts/02_analyse_imd.py
$PY scripts/03_figures.py
$PY scripts/04_build_app_bundle.py
(cd paper && tectonic nautapa-and-the-monsoon.tex)
sha256sum -c SHA256SUMS.txt
```

All scripts use fixed random seed `20261208` (`10,000` bootstrap / permutation iterations).

## Data Dictionary

| File in `data/` | Contents |
|---|---|
| `oni.data`, `oni_annual.csv` | Archived NOAA PSL Oceanic Niño Index (`1950–2026`). |
| `nakshatra_ingress_1901_2026.csv` | Exact sub-minute IST ingress timestamps for all 27 solar Nakshatras (`1901–2026`, Lahiri & Surya Siddhanta). |
| `precession_epochs.csv` | Vernal equinox & Rohini/Ardra/Hasta proleptic Gregorian dates (`550–2500 CE`). |
| `annual_series.csv` | 125-year annual series (`1901–2025`) for All-India, CMZ, Heartland, Kerala, Hathiya Belt, and ONI. |
| `nakshatra_climatology.csv` | All 27 solar Nakshatras: mean mm, mm/day, median, wet-day %, CV %, and `<10 mm` dry-failure rate. |
| `district_results.csv` | All 641 Census-2011 districts: H1/H2 correlations, first-differenced correlations, BH-FDR $q$-values, and H4 Hathiya stats & trends. |
| `lag192_scan.csv` | H5 *Brihat Samhita* lag scan (`180–205` solar days) with year-block permutation $p$-values. |
| `precession_alignment.csv` | H6 IMD daily climatology evaluated at precession-shifted Nakshatra dates (`550–2500 CE`). |
| `claims.json` | 14-claim SHA-256 verifiable Claim Ledger with steelmanning and caveats. |
| `upstream-sha256.json` | Cryptographic provenance hashes for all 125 IMD rainfall binaries, 150 IMD temperature binaries, NOAA ONI, and district boundaries. |
