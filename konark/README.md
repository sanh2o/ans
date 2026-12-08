# Reading Time on Stone — Konark Sun Temple Wheel Sundial Audit

A 3D vector gnomonic and NASA/JPL Horizons DE441 ephemeris audit of the 24 carved stone chariot wheels at the thirteenth-century **Konark Sun Temple** (`19.8876° N, 86.0945° E`, diameter `2.97 m`), testing the popular claim that holding a finger or horizontal stick at the hub tells time to **3 minutes (or 1.5 minutes)** year-round using 8 wide spokes (3 h), 8 thin spokes (1.5 h), and 30 rim beads (3 min/bead).

[Open the Konark Wheel Shadow Lab](app/index.html) · [Read the paper](paper/konark-wheel-sundial.pdf) · [Editable preprint source](paper/preprint-source.tar.gz) · [Analysis plan](research/ANALYSIS_PLAN.md) · [Sources](research/sources.md) · [5-minute visitor field protocol](research/field-protocol.md)

---

## Executive Summary

| ID | Physical Test | Verified 2026 Result (DE441 / 3D) | Interpretation |
|---|---|---|---|
| **C0** | Ephemeris validation (`681` JPL DE441 checkpoints) | Swiss Ephemeris RMS `0.00023°`; offline browser engine RMS `0.00590°` | Numerical accuracy `< 1.5 s` of solar time |
| **C1** | Tropical self-shadowing | South wall: **65-day blackout** (`May 20–Jul 23`); North wall: **179-day blackout** | Summer requires switching to North flank and reading **clockwise** |
| **C2a** | Equinox steelman (`20 Mar 2026`) | Guide’s horizontal stick stays within **`±7.24 min`** of solar time all day | Because `cos(19.89°) = 0.9403`, spring/autumn visits look surprisingly close |
| **C2b** | Winter declination drift (`21 Dec 2026`) | Horizontal stick drifts up to **`38.36 min`** vs. solar time (core `08:00–16:00` annual RMS `15.98 min`; only `28.4%` within `±3 min`) | Severe winter distortion during peak tourist season |
| **C3** | IST watch offset (`86.09° E` vs. `82.5° E` + EoT) | Solar noon swings **`11:29 IST`** (`Nov 3`) to **`12:00 IST`** (`Feb 11`); core RMS vs. IST watch **`23.93 min`** (max `61.4 min`; `5.2%` within `±3 min`) | Modern civil clock adds `-0.2` to `-30.8 min` shift |
| **C4** | True polar gnomon (`-19.89°` downward tilt) | `tan θ = cos(19.89°)·tan H` cuts solar-time error to **`±7.04 min`** all year (RMS `5.33 min`) | Eliminates seasonal drift, yet Konark hubs have no `19.89°` tilt |
| **C5** | Axle reach & solar-disc penumbra | Dec 21 noon: `0.30 m` axle casts `0.323 m` shadow (`22%` of rim); reaching beads takes a **`1.40 m` rod**, with **`1.90 cm` penumbra** (`98%` of one `1.94 cm` bead) | A finger cannot resolve individual 3-minute rim beads |
| **C6** | Wall azimuth sensitivity (`±5°`) | Core RMS vs. solar time shifts only from `15.98 min` (`0°`) to `17.85 min` (`±5°`) | Results are robust to realistic temple alignment tolerances |

---

## Reproduce

```sh
python3 scripts/01_fetch_horizons.py
python3 scripts/02_gnomonic_audit.py
python3 scripts/03_figures.py
(cd paper && tectonic konark-wheel-sundial.tex)
sha256sum -c SHA256SUMS.txt
```
