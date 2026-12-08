# Pre-Registered Analysis Plan — ANS/SuryaTilak

**Project:** `ANS/SuryaTilak` — *Stone Corridors and a Moving Sky: An Ephemeris and Archaeoastronomical Audit of Five Indian Solar-Aligned Temples*  
**Status:** Pre-registered before running JPL DE441 sweeps (`2026-12-08`).  
**Epistemic charter:** Calm, respectful, non-partisan (`ANS` & `PanchangAudit` standard). Credits the remarkable empirical horizon-sighting skill of Indian temple builders while quantifying six exact astronomical and geometric laws (`S1–S6`) that govern how fixed stone apertures interact with a moving sky.

---

## 1. Five Audited Temples (WGS-84 Coordinates & Celebrated Windows)

| Temple | State | Lat (°N) | Lon (°E) | Elev (m) | Event | Celebrated Dates |
|---|---|---:|---:|---:|---|---|
| **Gavi Gangadhareshwara** | Karnataka (Bengaluru) | `12.9482` | `77.5628` | `900` | Sunset | Jan 14 (Makar Sankranti) |
| **Mahalaxmi (Ambabai)** | Maharashtra (Kolhapur) | `16.6949` | `74.2229` | `570` | Sunset (*Kiranotsav*) | Jan 31–Feb 2 & Nov 9–11 |
| **Modhera Sun Temple** | Gujarat (Mehsana) | `23.5835` | `72.1328` | `70` | Equinox sunrise + Solstice zenith | Mar 20–21, Sep 22–23, Jun 21 |
| **Arasavalli Sun Temple** | Andhra Pradesh (Srikakulam) | `18.2819` | `83.9144` | `15` | Sunrise | Mar 9–10 & Oct 1–2 |
| **Sree Padmanabhaswamy** | Kerala (Thiruvananthapuram) | `8.4828` | `76.9436` | `15` | Equinox sunset (5 gopuram windows) | Mar 20–21 & Sep 22–23 |

---

## 2. Six Pre-Registered Quantitative Tests (`S1–S6`)

1. **S0 — Independent NASA/JPL Horizons DE441 Validation:** Archive airless topocentric solar azimuth & elevation from NASA/JPL Horizons DE441 across all 5 temple sites on their 2026 primary & twin alignment windows (5-minute intervals), and cross-validate against Swiss Ephemeris (`pyswisseph`) and the offline analytic browser model (`< 0.01°` RMS).
2. **S1 — The Twin-Date Law (Declination Symmetry):** For every non-solstice temple, compute the exact solar declination $\delta$ on its primary celebrated date and identify its exact symmetric **twin date** in 2026–2027 (e.g., Gavi Gangadhareshwara Jan 14 ↔ Nov 28/29; Kolhapur Jan 31–Feb 2 ↔ Nov 9–11; Arasavalli Mar 9–10 ↔ Oct 2–3; Modhera & Padmanabhaswamy Mar 20 ↔ Sep 23). Quantify the exact azimuth/declination match and lateral sweep direction reversal between spring/autumn twins.
3. **S2 — The Sidereal Precession Trap (Gavi Gangadhareshwara, `1550 CE → 2500 CE`):** Compute exact Lahiri sidereal Makar Sankranti (`270°` sidereal Sun) dates from `1000 CE` to `2500 CE` using Swiss Ephemeris (proleptic Gregorian calendar anchored to tropical seasons). Quantify the exact solar declination and sunset azimuth drift at Gavi Gangadhareshwara (`1550 CE` Kempe Gowda era → `2026 CE` → `2500 CE`) in degrees and solar diameters (`0.533°`), proving why a fixed stone doorway locks onto tropical calendar dates rather than tracking sidereal Makar Sankranti.
4. **S3 — Secular Obliquity Drift & Modhera's Tropic of Cancer (`1026 CE → 3000 CE`):** Compute exact mean/true obliquity of the ecliptic $\varepsilon(t)$ and distance in kilometers between the Tropic of Cancer and Modhera (`23.5835° N`) at `1026 CE` (foundation under Bhima I), `2026 CE` (present), and `3000 CE` (future), comparing summer solstice noon zenith distance against the `0.266°` apparent solar disc radius.
5. **S4 — Urban Skyline & Horizon Blocking (`Kolhapur Kiranotsav`):** Compute exact 3-day sunset azimuth/altitude tracks at Kolhapur (`Jan 31–Feb 2` & `Nov 9–11`), and quantify how western horizon obstructions ($\theta_h = \arctan(H/D)$ for building heights `5–30 m` at `50–500 m`) truncate low-elevation minutes (`< 5°`), clipping the final upper-idol illumination window.
6. **S5 & S6 — Non-Equinox Axis Recovery (Arasavalli) & Equatorial Vertical-Descent Geometry (Padmanabhaswamy):**
   - Recover Arasavalli's effective optical sunrise azimuth (`~94°`, `~4°` south of true East) from its celebrated `Mar 9–10` / `Oct 1–2` dates.
   - Compute the equinox sunset descent angle $90^\circ - \phi = 81.52^\circ$ and lateral drift per vertical meter (`0.149 m/m`) at Padmanabhaswamy (`8.48° N`), comparing against mid-latitude India (e.g., Delhi `28.61° N`: `0.545 m/m`, `3.7×` steeper diagonal drift) to quantify why a 5-window vertical gopuram alignment works cleanly near the equator.
7. **2026–2027 Verification Calendar:** Generate an exact, minute-by-minute IST verification calendar for all 5 temples across both their celebrated dates and their symmetric twin dates for `2026–2027`.
