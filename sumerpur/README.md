# Lapwings and the monsoon at Sumerpur, Rajasthan

Three published examples of relative nest height agree with the direction of the season in NASA POWER rainfall. Only the April 2023 example has clearly documented pre-June timing. The remaining five seasons lack a verifiable height direction in the material available here. This audit supports investigating the traditional reading and cannot estimate its forecast accuracy.

[Open the offline app](app/index.html) · [Read the paper](paper/lapwings-and-the-monsoon.pdf) · [Editable preprint source](paper/preprint-source.tar.gz) · [Read the source register](research/sources.md) · [View the prospective field protocol](research/field-protocol.md)

## Explore

Open app/index.html in a browser. Select 2018 to compare the study's reported 200 mm with the IMD grid's 202.9 mm for 27 June–21 August. Select 2023 and compare the published July window with the dates strictly following the 16 July observation. The chart always shows seasonal totals; the adjacent figures show the selected window. Use Forecast benchmark to inspect 25 rolling predictions. The dropdowns and expandable data table provide keyboard access to chart values. The app runs from local files.

## Evidence and data

| File in data/ | What it contains |
|---|---|
| nesting-evidence.csv | One row per original study year, height direction, timing evidence and locator. “Unverified” preserves missingness. |
| power-daily.json | Dated daily NASA POWER response for 1981–2025, including source metadata and units. |
| imd-cell.csv | Daily mm for the nearest IMD 0.25° grid centre, 2016–2023. |
| sumerpur-gauge.csv | All rows labelled Sumerpur from the two Rajasthan resources. Source timestamps, coordinates and administrative labels retained. |
| seasons.csv | Annual June–September totals, May predictors, fixed-date storm sensitivity and two historical-period classifications. |
| window-checks.csv | Matched dates, window-specific POWER thresholds, totals, and gauge coverage/conflict fields. Min/max sums count each available date once. |
| hindcasts.csv | The observed and three predicted seasonal totals and their absolute errors by year, 2001–2025. All amounts in mm. |
| summary.json | Aggregate model comparisons and thresholds. |
| upstream-sha256.json | SHA-256 for each original statewide CSV and national IMD binary before extraction. |

## Reproduce

From this directory, Python 3.9+ rebuilds the numerical results and the data used by the offline app. Figure regeneration requires ReportLab. The preprint source archive includes the finished vector figures and uses pdfLaTeX.

~~~sh
python3 scripts/analyse.py
python3 scripts/figures.py
cd paper
pdflatex lapwings-and-the-monsoon.tex
pdflatex lapwings-and-the-monsoon.tex
~~~

To reproduce the local extracts from the national/statewide files, run the following from the package root. It requires network access and a scratch directory with approximately 260 MB available. The downloader checks each original against the archived hash before extraction.

~~~sh
python3 scripts/fetch-inputs.py /path/to/scratch
python3 scripts/extract-inputs.py /path/to/scratch
python3 scripts/analyse.py
~~~

The paper/source archive contains one TeX file and two vector figures. The full project also supplies the app, observations and analysis. Before deposit, a human author should verify the interpretation of the primary paper, add a byline and decide the data licensing and community attribution terms. A repository such as Zenodo supports DOI-backed deposits of results, data and code. This package has not been submitted. [Zenodo deposit guide](https://help.zenodo.org/docs/get-started/quickstart/)
