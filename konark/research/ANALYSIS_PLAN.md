# Pre-Registered Analysis Plan — ANS/Konark

**Project:** `ANS/Konark` — *Reading Time on Stone: A 3D Gnomonic and Ephemeris Audit of the Konark Sun Temple Chariot Wheels*  
**Site Coordinates:** Konark Sun Temple (Jagamohana plinth), Odisha, India — `19.8876° N, 86.0945° E`, elevation `10 m` (WGS-84).  
**Status:** Pre-registered before running full-year ephemeris and error computations (`2026-12-08`).  
**Epistemic charter:** Follows the calm, non-partisan standard of `ANS` and `PanchangAudit`. Never use "debunk", "myth", "superstition", or "pseudoscience" as verdict words. Give full credit where the geometry genuinely works (specifically the surprising near-equinox accuracy of a perpendicular hub stick at low tropical latitude `19.89° N`), while quantifying exact physical bounds against the popular "3-minute / 1.5-minute year-round precision sundial" claim.

---

## 1. The Stated Claim Under Audit (Tested on Its Own Terms)

Popular tour guides, educational articles, and media accounts state that the 24 carved stone chariot wheels along the north and south plinth walls of the 13th-century Konark Sun Temple (diameter `9 ft 9 in` = `2.97 m`, `R = 1.485 m`; 8 wide spokes every `45°` = 3 h / 1 *prahara*, 8 thin spokes every `22.5°` = 1.5 h, 30 rim beads per `22.5°` sector = `3 min/bead`) function as precision sundials:
- Hold a thin stick, pen, or finger **perpendicular to the wheel face** (horizontal, normal to the vertical wall) at the center of the axle.
- Read the shadow on the rim **counter-clockwise** from the top vertical spoke (`00:00` midnight; `9 o'clock` West = `06:00`; `6 o'clock` down = `12:00` noon; `3 o'clock` East = `18:00`), counting major spokes (`3 h`), minor spokes (`1.5 h`), and beads (`3 min` each, or `1.5 min` per half-bead).

---

## 2. Exact Mathematical & Ephemeris Verification Pipeline

1. **Independent Ephemeris Validation:**
   - Query **NASA/JPL Horizons (DE441)** topocentric airless solar azimuth & elevation for Konark (`19.8876° N, 86.0945° E`, `10 m`) across all 365 days of 2026 at 10-minute intervals (`52,560` epochs, or hourly/15-min benchmarks across solstices, equinoxes, and daily transits) and cross-verify against Swiss Ephemeris (`pyswisseph`) and analytic USNO equations (targeting `< 0.01°` RMS agreement so the offline browser simulator shares the exact validated engine).
2. **Six Pre-Registered Claims (`C1–C6`):**
   - **C1 — Seasonal Illumination & Tropical Self-Shadowing:** Compute exact sunlit hours per day on a due-South vertical wheel (`normal = 180°`) and a due-North vertical wheel (`normal = 0°`) across all 365 days of 2026. Quantify exact zero-sunlight blackout days on the south wall around summer solstice (`δ > φ = 19.89°`, ~May 20 – Jul 24) and on the north wall across the entire winter half-year (`δ < 0`, Sep 23 – Mar 20), plus the north-wall shadow reversal (clockwise vs. counter-clockwise!).
   - **C2 — Perpendicular-Stick Gnomonic Error vs. Local Apparent Solar Time (LAST):** Using the exact vertical-wall projection formula:
     $$\tan\theta_{\text{perp}} = \frac{\sin H}{\sin\phi\tan\delta + \cos\phi\cos H}$$
     evaluate the reading error $\Delta t_{\text{LAST}} = 4(\theta_{\text{perp}} - H)$ (in minutes) across every sunlit minute of 2026 (`06:00–18:00` LAST, and core visitor hours `08:00–16:00` LAST). Quantify BOTH the **steelman sweet spot** (equinox `δ = 0°`, where $\cos 19.89^\circ = 0.9403$ keeps error within `±7.0 min` all day!) AND the **winter solstice drift** (`δ = -23.44°`, Dec–Jan peak tourist season!).
   - **C3 — IST Civil Clock Offset (Longitude + Equation of Time):** Quantify the annual shift between Konark Local Apparent Solar Time (`86.0945° E`, `+14.38 min` east of `82.5° E`) and Indian Standard Time (`UTC+5:30`), plus the combined total reading error `Dial − IST` across every sunlit minute of 2026.
   - **C4 — Polar-Tilted Gnomon vs. Guide's Horizontal Stick (Exact Vertical-Dial Theorem):** Because Konark sits at low tropical latitude (`φ = 19.89°`), a vertical south-facing wall is within `19.89°` of a true equatorial dial. For a **true polar-aligned gnomon** tilted downward by `19.89°` below horizontal (pointing at the South Celestial Pole), the exact shadow line obeys $\tan\theta_{\text{polar}} = \cos\phi\tan H = 0.9403\tan H$ — eliminating seasonal declination drift completely and keeping equal-spoke error within `±7.0 min` vs. LAST year-round! Comparing the guide's horizontal stick (`0°` tilt) against a `19.89°` polar-tilted stick quantifies exactly how much of the winter error comes from gnomon tilt alone, and shows that even with an ideal polar gnomon, the `±7.0 min` geometric residual + `-0.2` to `-30.8 min` IST shift + rim reach/penumbra bounds prevent 1–3 minute raw clock accuracy.
   - **C5 — Shadow Reach, Axle Protrusion & Penumbra Resolution:** Compute the exact stick length $L_{\min} = R \tan\gamma = R |s_N| / \sqrt{1 - s_N^2}$ required for a hub shadow to reach the outer bead rim (`R = 1.485 m`) across the year, versus the physical `~0.30 m` (`1 ft`) carved stone axle and human finger. Compute the solar-disc penumbra width (`0.533°` apparent angular diameter → `1.38 cm` blur at `R = 1.485 m`, ~`71%` of a `1.94 cm` bead) and finger-width broadening.
   - **C6 — Wall Azimuth Sensitivity (`ΔA ∈ [-5°, +5°]`):** Quantify how a `±1°` to `±5°` deviation of the Konark plinth wall from true East–West shifts sunrise/sunset self-shadowing and adds systematic clock bias (`~4 min` per degree at noon? Actually test exact spherical projection!).

---

## 3. Planned Deliverables

1. `scripts/01_fetch_horizons.py` — Fetch & archive NASA/JPL Horizons DE441 solar ephemerides for Konark (4 key seasonal dates at 10-min steps + 365 daily transits) and verify against Swiss Ephemeris & analytic solar model.
2. `scripts/02_gnomonic_audit.py` — Full 365-day × 5-minute (`105,120` epochs) 3D gnomonic audit across C1–C6, generating CSV tables, `data/claims.json`, and `data/app_data.json` + `app/data.js`.
3. `scripts/03_figures.py` — 4 publication-grade vector PDF figures in `paper/`.
4. `paper/konark-wheel-sundial.tex` & `paper/konark-wheel-sundial.pdf` — Compiled LaTeX research paper via `tectonic` + `paper/preprint-source.tar.gz`.
5. `app/index.html` — Offline interactive **Konark Wheel Shadow Lab** (live animated 16-spoke / 480-bead SVG Konark wheel casting the exact physical shadow + penumbra for any date & IST minute in 2026, toggle South vs North wall, toggle Perpendicular stick vs Polar-tilted gnomon, stick-length reach slider, wall-azimuth slider, annual error heatmap, and Claim Ledger).
6. `research/field-protocol.md` — 5-minute falsifiable visitor field test at Konark (using a 1 m tape/ruler, plumb line, and smartphone clock on a winter vs. equinox visit).
7. `README.md`, `SHA256SUMS.txt`, `HANDOFF.md`, and restaging into unified `sanh2o/ans` via `ANS/stage_github.py`.
