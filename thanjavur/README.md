# ANS — Archaeological & Architectural Shadow Studies

This repository hosts **ANS**, starting with the completed study on the noon shadow of the eleventh-century **Brihadisvara temple tower (vimana) at Thanjavur** (`10.784° N, 79.132° E`).

## Rajasthan studies

| Study | Materials |
|---|---|
| Jaipur’s Great Samrat Yantra, with the Bhangarh opening-hours note | [Offline explorer](../samrat-yantra/app/index.html) · [Research paper](../samrat-yantra/paper/reading-the-great-samrat.pdf) · [Data and methods](../samrat-yantra/README.md) |
| Red-wattled lapwing nest height and monsoon rainfall in Sumerpur | [Offline explorer](../sumerpur/app/index.html) · [Research paper](../sumerpur/paper/lapwings-and-the-monsoon.pdf) · [Data and methods](../sumerpur/README.md) |

The following sections document the Thanjavur study.

## Executive Summary

A recurring claim about the Brihadisvara temple at Thanjavur holds that its main tower casts no shadow on the ground at noon. This study tests the core geometric premise of a common explanation: that the tower's apex projects inside its centred `30 m × 30 m` base throughout the year.

- **Main finding:** The apex **cannot** remain inside a centred `30 m × 30 m` square year-round. At local solar transit on **21 December 2026** (`12:11 IST`, solar elevation `55.78°`), the centre-of-Sun ray through the apex intersects a level courtyard plane **40.68–44.88 m north** of the tower centre across all four published tower heights (`59.82 m`, `61 m`, `65 m`, `66 m`). Even the most distant corner of a centred `30 m` square is only `21.21 m` away.
- **Annual bounds:** Even at the lowest published height (`59.82 m`), the apex projection falls outside the square at **133 of the 365** solar transits of 2026 regardless of building orientation (and **157–165 days** at the estimated `20°` north-of-east building bearing).
- **Overhead passages:** The closest overhead solar passages occur on **18 April** (`-0.07 m` at `61 m`) and **25 August** (`+0.06 m` at `61 m`), consistent with the Astronomical Society of India's regional zero-shadow-day calendar.
- **Open observational question:** A northern subsidiary shrine occupies part of the winter ray corridor (`21.7–36.4 m` north). Whether a distinct finial shadow is visible on the courtyard paving on winter noon depends on that shrine's unmeasured roof elevation profile and requires a calibrated field observation.

## What Was Analysed

1. **Daily Solar Geometry & Independent Ephemeris Validation (`scripts/analyse.js`, `data/noon-2026.csv`, `data/ephemeris-check.csv`)**
   - Computed daily local solar transit times (IST), solar elevations, declinations, and signed northward ground displacements for all 365 days of 2026 using the US Naval Observatory (USNO) algorithm.
   - Validated the model against 365 independent airless topocentric Sun positions from **NASA/JPL Horizons (DE441)** at `06:40 UT` (`12:10 IST`) for the `61 m` baseline: RMS horizontal difference `0.0065 m`, maximum `0.011 m`.

2. **Published Tower Height Sensitivity (`data/footprint-sensitivity.csv`)**
   - Evaluated four published height values across heritage literature: `59.82 m` (UNESCO inscription), `61 m` (UNESCO/NHK baseline), `65 m` (ICOMOS evaluation), and `66 m` (Jinimon & Kurup).
   - Tested each against both an orientation-independent bound (`15 m` inscribed circle and `21.213 m` circumscribed corner radius) and the `20°` north-of-east building axis (`15.96 m` meridian crossing).

3. **Courtyard Plan & Ray-Corridor Obstruction (`scripts/plan.js`, `data/plan-picks.json`, `data/plan-results.json`)**
   - Mapped the tower footprint and northern subsidiary shrine on a north-up Esri World Imagery zoom-18 tile (`0.587 m/pixel`).
   - Computed ray heights above courtyard datum across the shrine's horizontal span (`21.70–36.37 m` north): on 21 December at the far screening plane (`36.37 m`), the ray passes `6.34–12.52 m` above datum (`7.52 m` at `61 m`), leaving roof interception open without a measured section.
   - Quantified sensitivity to centre-point uncertainty (`±3 m` shifts clearance by `4.4 m`), `2 m` raised receivers (`-1.36 m` projection), and solar-disc radius (`0.27°`, `±0.42 m` limb shift).

4. **Archival Photo Screen (`scripts/screen.js`, `data/commons-metadata.json`, `data/photo-candidates.json`)**
   - Screened the nearest 500 geotagged Wikimedia Commons files within `450 m` of the temple (`427` with parseable timestamps) for winter exterior transits within `±15 min` of solar noon.
   - One image (`Tanjore 28.jpg`, 3 February 2023) met the time/date screen, but its framing omits the predicted pavement endpoint, leaving zero qualifying direct archival measurements.

5. **Interactive Explorer, Research Paper & Field Protocol (`app/index.html`, `paper/thanjavur-shadow.pdf`, `research/field-protocol.md`)**
   - Built an offline-capable interactive web viewer sharing the exact USNO solar equations, alongside a 6-page LaTeX research note and a falsifiable photographic field protocol for 21 December 2026.

## Read or explore

- Open [the six-page research note](paper/thanjavur-shadow.pdf) for the methods, figures, uncertainty and interpretation.
- Open [the interactive app](app/index.html) directly in a browser. It works offline. Choose a date in 2026, a published height and a time within one hour of solar noon. Click the annual curve to inspect a date.
- [Evidence and prior work](research/evidence.md) records sources, archive coverage, image picks and the scope of the originality claim.
- [Field protocol](research/field-protocol.md) gives a time and place to look, expected motion, measurement controls and decision criteria.
- [Deposit and authorship notes](research/preprint.md) describe the editable manuscript and a repository route.

## Reproduce

From this folder, with Node.js 18 or newer:

~~~sh
node scripts/analyse.js
node scripts/plan.js
node scripts/screen.js
~~~

These commands use the archived inputs, regenerate the CSV tables, plan geometry and photo shortlist, and check model consistency. No network connection is required. The interactive uses the same solar equations. For the figures, install Python 3 and ReportLab and run the following commands from the package root. A standard LaTeX installation with amsmath, booktabs, geometry, graphicx, hyperref, lmodern and xcolor builds the paper.

~~~sh
python3 scripts/figures.py
cd paper
pdflatex thanjavur-shadow.tex
pdflatex thanjavur-shadow.tex
~~~

The preprint source archive includes the TeX and the three generated vector figures, so rebuilding just the PDF does not require Python or Node. A dated NASA query is saved alongside its response. The Wikimedia metadata snapshot fixes the photo sample. The optional Python refresh script queries the live Commons service and replaces that snapshot. Use a working copy when comparing vintages.

## Data dictionary

| File in data/ | Content and units |
|---|---|
| noon-2026.csv | One row per Indian civil day. Transit is minutes since midnight IST and a rounded clock display. Solar elevation and declination are degrees. Signed north distances are metres at each of the four heights. East is zero at exact transit. Final columns classify the 61 m case at all bearings and at the estimated bearing. |
| footprint-sensitivity.csv | Counts by assumed height and first/last dates in the two necessarily exterior intervals. A boundary point counts as inside. |
| horizons-2026.txt and horizons-query.txt | Original NASA/JPL observer ephemeris and exact retrieval URL. Azimuth is clockwise from true north. The tabulated 06:40 UT is 12:10 IST. |
| ephemeris-check.csv | JPL and model east/north ground positions and Euclidean differences in metres, 61 m height, same fixed time. |
| plan-picks.json and plan-results.json | Image identifier and checksum, pixels, local coordinates, screening rectangle and ray clearances. Datum is modeled courtyard grade. |
| commons-metadata.json | Triples of Commons filename, original-date field and date field supplied by the API. Camera timezone is unverified. |
| photo-candidates.json | Candidate filenames after the positional/time screen. Offset is minutes from solar noon, north is the baseline transit projection in metres. |

Archive metadata and external measurements retain their original provenance. This package contains original diagrams derived from numerical inputs. Source photographs and commercial imagery are linked from the evidence record.
