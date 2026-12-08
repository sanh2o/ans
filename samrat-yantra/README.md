# Rajasthan — "Two seconds of what?" The Samrat Yantra claims (+ Bhangarh add-on)

The Jaipur analysis, offline explorer and five-page preprint are complete. The study quantifies the shadow of the Sun’s disc and compares the instrument surveys. The Bhangarh note checks the sunset claim against the published First Schedule.

[Open the explorer](app/index.html) · [Read the research paper](paper/reading-the-great-samrat.pdf) · [Download the editable preprint source](paper/preprint-source.tar.gz) · [Field test](field-test.md)

## Index

| Path | What it is |
|---|---|
| `README.md` | This file: summary, verdicts, reproduce |
| `references.md` | Numbered reference list with read status and what each supports |
| `evidence.md` | Claim genealogy, quotes, method notes, limitations |
| `bhangarh.md` | Add-on: is Bhangarh's "no entry after sunset" sign unusual? |
| `00_scoping_brief.md` | Why this topic was chosen; candidates screened |
| `vps-handoff.md` | Original build brief with local completion status |
| `scripts/samrat.py` | Model (Python 3, standard library only) |
| `data/horizons-jaipur-2026.txt` · `horizons-jaipur-query.txt` | NASA/JPL Horizons DE441 Sun ephemeris, Jaipur, 2026, 12:00 IST daily, with the exact query |
| `data/samrat-2026.csv` | Daily penumbra width and dial-vs-IST offset, 2026 |
| `data/penumbra-profile.csv` | Brightness across the shadow edge |
| `data/samrat-summary.json` | Headline numbers plus the sensitivity block |
| `sources/kaye1918_*.png` · `kaye1918_samrat_dimensions.csv` | Kaye (1918) p. 36 table and p. 52 Jaipur entry (public domain), with a transcription |

## The small example first

Hold a pencil a hand's width above paper in sunshine: the shadow edge is crisp. Raise it to a metre and the edge goes soft, because the Sun is a disc 0.53° wide, not a point.

At Jaipur the scale sits **15.15 m** from the gnomon edge. The soft band there is **14–16 cm** wide, and the shadow moves **1.1 mm/s**, so the band takes **~2 minutes** to pass. For geometrically similar equatorial dials at the same solar declination, increasing the radius spreads the marks apart and widens the band in the same proportion. Size buys finer marks, not a sharper edge. The real question is how precisely an observer can find the middle of the band.

## Verdicts (v2)

| # | Popular claim | Finding | Verdict |
|---|---|---|---|
| C1 | Shadow moves ~1 mm/s | 1.10 mm/s with the ICOMOS radius, 1.105 with Kaye's | **True** |
| C2 | "Accurate to 2 seconds" | 2 s is the finest graduation. The geometric edge spans **127–142 s**, and at its middle brightness changes **~2% per mark** (1.9–2.2% for any plausible limb darkening). Kaye (1918): reading to seconds "impossible in practice"; the two quadrants disagreed by **~2 minutes**. Sharma: hard to beat ±15 s by eye; with a string aid readings **repeat** to ±3 s (repeatability, not accuracy); measured Jaipur range **±10 to ±90 s**. Kaye also notes the quadrants were originally graduated in ghatis and palas (1 pala = 24 s) | **Overstated**: a 2-s scale, the reviewed sources do not demonstrate routine absolute accuracy at that level |
| C3a | "Penumbra can be as wide as 30 mm" | Traces to Sharma's observation ("3 cm or more", mid-morning), relayed by Perlus; Wikipedia drops the source and the "or more". The geometric band is 140–156 mm. A 3 cm band matches the **middle 36–64%** of the modelled brightness ramp, where the eye sees the change most easily | **Misleading**: a visual width whose intensity thresholds were unrecorded |
| C3b | "Soft edge spans 6 or 7 seconds" | jantarmantar.org says 6–7 **marks** = 12–14 s. That is close to Sharma's 3 cm (≈27 s) in order of magnitude | **Misquote** (marks, not seconds) |
| C4 | "27 m / 88–90 ft tall" | Kaye 1918: overall height AC″ **89 ft 9 in (27.4 m)**; the shadow-casting triangle AC **75 ft 3 in (22.9 m)**. ICOMOS: **22.6 m incl. 3.5 m below ground**, i.e. ~19 m above ground. Kaye's AC and base give a 50.3 m hypotenuse, which matches ICOMOS's 50.1 m | **True for overall height on Kaye's datum**; the edge that tells time is ~22.6–22.9 m, of which ~19 m is above ground |
| C5 | Shows Indian Standard Time | Shows Jaipur solar time: **10.3–40.9 min behind IST** in 2026. Kaye gave a conversion table in 1918 | **Needs conversion** |
| C6 | "World's largest sundial" | Zaragoza's 2009–11 dial: gnomon **30.3 m above ground, 46 m long**. Jaipur's edge is longer (~50 m) but lower | **Depends on the yardstick**: the two instruments rank differently by edge length and vertical height; world rankings need a broader inventory |

**Bhangarh.** Rajasthan Tourism lists daylight visiting hours. The central rules give a daylight default, and the Ministry’s published First Schedule includes an Ajmer exception and omits Bhangarh. [Evidence and sources](bhangarh.md)

## Robustness checks

| Check | Result |
|---|---|
| Model vs JPL Horizons (365 days) | USNO hour angle within 1.17 s RMS, 2.41 s max; solar diameter 0.99″ RMS. Published tables use Horizons directly |
| Limb darkening u = 0 to 0.8 | 10–90% edge 84–92 s; 25–75% edge 48–54 s; ~2% per mark at the centre. No verdict changes |
| Radius 15.15 m (ICOMOS) vs 15.19 m (Kaye) | Speed 1.102 vs 1.105 mm/s; penumbra width changes by under 0.5 mm |
| Site longitude ±10″ | ±0.67 s on the IST conversion |
| Kaye vs ICOMOS geometry | Triangle height 22.94 vs 22.6 m; hypotenuse 50.31 vs 50.1 m; radius 15.19 vs 15.15 m |

## Reproduce

```sh
cd Rajasthan
python3 scripts/samrat.py      # ~45 s, no network
```

To refresh the ephemeris, re-run the URL in `data/horizons-jaipur-query.txt`.

After rebuilding the model, regenerate the portable app data and check the full year against Horizons.

~~~sh
python3 scripts/app-data.py
python3 scripts/check-clocks.py
~~~

To regenerate the paper figures use Python with ReportLab and run scripts/paper-figures.py. From paper/, run pdfLaTeX twice on reading-the-great-samrat.tex. The source archive includes both rendered figures. Before public deposit, an accountable author should review the methods, add the byline and select the terms for the original materials. The field test is proposed and the study has no new on-site measurements.
