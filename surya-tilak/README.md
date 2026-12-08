# Stone Corridors and a Moving Sky — Five Indian Solar-Aligned Temples

An ephemeris and archaeoastronomical audit of five iconic Indian solar-aligned temples — **Gavi Gangadhareshwara** (Bengaluru), **Shri Mahalaxmi *Kiranotsav*** (Kolhapur), **Modhera Sun Temple** (Gujarat), **Arasavalli Sun Temple** (Andhra Pradesh), and **Sree Padmanabhaswamy Temple** (Thiruvananthapuram) — validated against `199` NASA/JPL Horizons DE441 topocentric solar checkpoints (`RMS 0.00024°`).

[Open Surya Tilak Observatory](app/index.html) · [Read the paper](paper/surya-tilak-audit.pdf) · [Editable preprint source](paper/preprint-source.tar.gz) · [Analysis plan](research/ANALYSIS_PLAN.md) · [Sources](research/sources.md) · [2026–2027 field protocol](research/field-protocol.md)

---

## Executive Summary

| ID | Temple / Astronomical Law | Verified Result (DE441 / SWE) | Takeaway |
|---|---|---|---|
| **S0** | 5-temple JPL DE441 validation (`199` pts) | Swiss Ephemeris RMS `0.00024°`; offline browser engine RMS `0.00644°` | Exact topocentric celestial mechanics across all 5 sites |
| **S1** | Twin-Date Law (**Gavi Gangadhareshwara**) | `14 Jan` (`δ = -21.25°`, az `246.83°`) $\leftrightarrow$ `29 Nov` (`δ = -21.52°`, az `246.55°`) | Every non-solstice stone alignment repeats symmetrically twice yearly |
| **S2** | Sidereal Precession Trap (**Gavi**) | Lahiri Makar Sankranti: `Jan 08 (1550)` $\to$ `Jan 14 (2026, +2.08× Sun)` $\to$ `Jan 21 (2500, +4.94× Sun)` | Fixed rock corridors lock onto tropical calendar dates, not sidereal Makar Sankranti |
| **S3** | Obliquity Drift (**Modhera**, `1026 CE`) | Tropic of Cancer: **`2.01 km`** S in `1026 CE` (`23.565°`) $\to$ **`16.42 km`** today $\to$ **`30.45 km`** in `3000 CE` | Solanki builders sited Modhera practically dead on the `1026 CE` Tropic; obliquity decay moves it away |
| **S4** | Urban Skyline Cutoff (**Kolhapur *Kiranotsav***) | Opposite lateral day sweeps (`±0.30°/d`); `5.0°` skyline (`13.1 m` at `150 m` W) clips **`22.0 min`** | Explains why western rooflines truncate the upper-idol/face phase |
| **S5** | Non-Equinox Axis (**Arasavalli**) | `10 Mar` (az `95.06°`) & `2 Oct` (az `94.36°`) at `el = 2°` | Recovers a `~94.7°` (`4.7°` south-of-east) optical corridor axis |
| **S6** | Equatorial Vertical Drop (**Padmanabhaswamy**) | `8.48° N` gives **`81.52°`** descent (`0.149 m/m`, `1.24°`/5 min; **`3.66×`** steeper than Delhi) | Near-equatorial latitude uniquely enables the 5-window vertical *gopuram* transit |

## Reproduce

```sh
python3 scripts/01_fetch_horizons.py
python3 scripts/02_temple_audit.py
python3 scripts/03_figures.py
(cd paper && tectonic surya-tilak-audit.tex)
sha256sum -c SHA256SUMS.txt
```
