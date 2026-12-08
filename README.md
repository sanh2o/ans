# ANS — Archaeological, Astronomical & Lore-Audit Studies

**Live Interactive Hub & Research Papers:** https://sanh2o.github.io/ans/

**ANS** is an open, reproducible research series that audits widely repeated Indian heritage, astronomical, meteorological, architectural, and natural-history claims — **on their own stated terms**.

Every sub-project in this repository is a self-contained scientific package pairing primary open datasets and deterministic analysis code with an **offline interactive web explorer**, a **compiled LaTeX research preprint**, a **SHA-256 verification manifest**, and a **falsifiable citizen field protocol**.

---

## Longer-Term Vision & Goals

Public discussion of India’s architectural, astronomical, and ecological heritage frequently polarizes into two unhelpful extremes: uncritical viral claims of miraculous precision on one side, and dismissive one-line rejections on the other. Neither camp usually checks the primary data, runs the spherical geometry, or gives honest credit to what traditional observers actually got right.

The long-term goal of **ANS** is to build a **calm, durable, openly verifiable reference library** that any curious student, journalist, engineer, or heritage enthusiast can inspect, reproduce, and test in the field:
- **Credit where due:** Quantify and celebrate genuine observational sophistication — such as why Konark’s vertical wheels are unexpectedly accurate near the equinoxes, why traditional *Nautapa* and Kerala *Njattuvela* calendars nail the seasonal climate cycle, or how 11th-century Solanki builders sited Modhera within `2.01 km` of the 1026 CE Tropic of Cancer.
- **Honest physical and statistical bounds:** Report exact geometric limits, optical penumbra blurs, secular precession/obliquity drift, and statistical null results with full bootstrap confidence intervals and permutation tests — without mockery or editorializing.
- **One repository, symmetric sub-projects:** Housing ANS as a single monorepo lets every study share one transparent standard, one live GitHub Pages hub (`https://sanh2o.github.io/ans/`), and clean permanent sub-URLs (`/<study>/app/` and `/<study>/paper/*.pdf`) as the series grows.

---

## Methodology & Epistemic Charter

Every ANS sub-project follows five non-negotiable standards (shared with our flagship sister study **PanchangAudit**):

1. **Test on the claim’s own stated terms:** Quote the exact popular rule, tour-guide recipe, or classical textual claim before building any model. Never attack a strawman.
2. **Pre-register before running statistics:** Every empirical study commits its hypotheses, definitions, null models, and multiple-testing corrections (`Benjamini–Hochberg FDR`, `10,000`-draw bootstrap/permutation nulls, zero-overlap windows) in `research/ANALYSIS_PLAN.md` before computing headline numbers.
3. **Primary, independently validated inputs only:** All astronomical models are cross-validated directly against **NASA/JPL Horizons (DE441)** topocentric checkpoints (`< 0.01°` RMS); meteorological audits use official **IMD** (`0.25°` rain, `1.0°` temperature), **NASA POWER**, and **NOAA ONI** archives; architectural audits cite **ASI**, **ICOMOS**, **UNESCO**, and archival plates. Every input and output is locked in `SHA256SUMS.txt`.
4. **Non-partisan tone & mandatory steelmanning:** Never use `"debunk"`, `"myth"`, `"superstition"`, or `"pseudoscience"` as verdict words. Every claim entry in `data/claims.json` states the strongest fair reply a knowledgeable practitioner would offer alongside exact caveats.
5. **Reproducible triple deliverable + field test:** Each study ships (a) deterministic scripts & CSV/JSON tables, (b) an editable LaTeX preprint + compiled PDF, (c) a zero-dependency offline HTML/SVG/JS explorer, and (d) a non-destructive citizen field protocol (`research/field-protocol.md`) stating what observation would falsify or refine the study.

---

## Published Studies in This Repository

| Study | Region / Domain | Interactive App | Research Paper | Data & Methods |
|---|---|---|---|---|
| **Nautapa, Nakshatras & the Monsoon (1901–2025)** | All-India · Meteorology & Precession | [Open Explorer](https://sanh2o.github.io/ans/nautapa/app/) | [PDF](https://sanh2o.github.io/ans/nautapa/paper/nautapa-and-the-monsoon.pdf) | [nautapa/README.md](nautapa/README.md) |
| **Konark Chariot Wheel Sundials** | Odisha · 3D Gnomonics & DE441 | [Open Wheel Lab](https://sanh2o.github.io/ans/konark/app/) | [PDF](https://sanh2o.github.io/ans/konark/paper/konark-wheel-sundial.pdf) | [konark/README.md](konark/README.md) |
| **Five Solar-Aligned Temples (Surya Tilak)** | 5 States · Precession, Obliquity & Horizon | [Open Observatory](https://sanh2o.github.io/ans/surya-tilak/app/) | [PDF](https://sanh2o.github.io/ans/surya-tilak/paper/surya-tilak-audit.pdf) | [surya-tilak/README.md](surya-tilak/README.md) |
| **Brihadisvara Vimana Noon Shadow** | Thanjavur · Archaeoastronomy | [Open Explorer](https://sanh2o.github.io/ans/thanjavur/app/) | [PDF](https://sanh2o.github.io/ans/thanjavur/paper/thanjavur-shadow.pdf) | [thanjavur/README.md](thanjavur/README.md) |
| **Red-Wattled Lapwings & the Monsoon** | Sumerpur, Rajasthan · Natural History | [Open Explorer](https://sanh2o.github.io/ans/sumerpur/app/) | [PDF](https://sanh2o.github.io/ans/sumerpur/paper/lapwings-and-the-monsoon.pdf) | [sumerpur/README.md](sumerpur/README.md) |
| **Jaipur’s Great Samrat Yantra & Bhangarh** | Jaipur · Solar Optics & Statutory Note | [Open Explorer](https://sanh2o.github.io/ans/samrat-yantra/app/) | [PDF](https://sanh2o.github.io/ans/samrat-yantra/paper/reading-the-great-samrat.pdf) | [samrat-yantra/README.md](samrat-yantra/README.md) |

### Flagship Sister Audits
- **PanchangAudit** (*127 primary Indian almanacs, 1868–2027, 14 languages, L0–L7, 47-page preprint, 64-claim ledger*): Live at [panchang-audit.aih2o.workers.dev](https://panchang-audit.aih2o.workers.dev/) (standalone repository scheduled in `sanh2o`).
- **SamratYantraAudit (Standalone Mirror):** [sanh2o/samrat-yantra-audit](https://github.com/sanh2o/samrat-yantra-audit).

---

## Executive Findings Across All Six Studies

1. **Nautapa & Traditional Monsoon Lore (`nautapa/`):** Across 125 years of IMD `0.25°` rainfall (`1901–2025`) and 75 years of IMD `1.0°` temperature (`1951–2025`), traditional windows excel as **seasonal calendars** (Nautapa ranks `#9/357` in Heartland $T_{\max}$ at `40.33 °C`; Kerala’s *Thiruvathira Njattuvela* ranks `#2/27` at `20.4 mm/day`), yet show **zero interannual forecasting skill** across All-India, regional heartlands, or 635 continuous-record districts (Heartland *Nautapa galna* `r = +0.003`, identical `23.8%` drought rate in wet and dry tertiles; *Brihat Samhita* 192-day lag `r = +0.008`; vs. `+14.27%` LOOCV RMSE skill for JJA ENSO ONI). Axial precession shifted Lahiri *Rohini* `+20.7 days` since 550 CE, carrying Nautapa directly onto the Heartland heat peak around 1650 CE.
2. **Konark Sun Temple Wheels (`konark/`):** Validated against 681 NASA/JPL Horizons DE441 checkpoints (RMS `0.00023°`), a horizontal hub stick stays within `±7.24 min` of solar time on the equinox (`cos 19.89° = 0.9403`), but suffers a 65-day summer blackout on South wheels, `38.4 min` winter declination drift (`23.93 min` core RMS vs. IST watch), and a `0.323 m` winter-noon axle shadow reach (`1.40 m` rod needed to reach the rim beads, where solar-disc penumbra spans `98%` of a 3-min bead).
3. **Five Solar-Aligned Temples (`surya-tilak/`):** Across Gavi Gangadhareshwara, Kolhapur *Kiranotsav*, Modhera, Arasavalli, and Padmanabhaswamy (`199` JPL DE441 checkpoints, RMS `0.00024°`), sidereal Makar Sankranti has shifted `+2.08` solar diameters north at Gavi since 1550 CE (`+4.94×` by 2500 CE); Earth's obliquity decay moved the Tropic of Cancer from `2.01 km` (1026 CE) to `16.42 km` (2026) south of Modhera; a `5°` western roofline clips `22.0 min` of Kolhapur *Kiranotsav*; Arasavalli recovers a `~94.7°` optical axis; and Kerala's `8.48° N` latitude enables Padmanabhaswamy's `81.52°` 5-window vertical sunset drop.
4. **Thanjavur Brihadisvara Shadow (`thanjavur/`):** On 21 December 2026 (`12:11 IST`), the apex ray hits a level courtyard `40.68–44.88 m` north of tower centre across all four published heights (`59.82–66 m`) — far outside the `21.21 m` corner radius of a centred `30 m × 30 m` base. Northern subsidiary shrine interception remains an open field observation for 21 Dec 2026.
5. **Sumerpur Lapwings (`sumerpur/`):** Three published relative nest-height examples agree in direction with NASA POWER seasonal rainfall, but only April 2023 has clearly documented pre-June timing and five seasons lack verifiable height directions — motivating a prospective field protocol rather than estimating forecast accuracy.
6. **Jaipur’s Great Samrat Yantra & Bhangarh (`samrat-yantra/`):** Limb-darkened solar penumbra (`~25–30 mm`), scale curvature, and IST offset bound practical single-glance precision far coarser than the popular "2-second accuracy" headline; Bhangarh Fort’s sunset closure is documented from the statutory ASI notice.

---

## Longer-Term Roadmap (Planned Future Sub-Projects)

- **`vastu/`** — Classical *Vastushastra* texts (*Mayamata*, *Manasara*, *Brihat Samhita*) vs. modern urban flat Vastu audited against building physics (solar gain, wind roses, geomagnetic bounds) across India’s 5 BIS/ECBC climate zones.
- **`kailasa/`** — Volumetric DEM reconstruction & quarrying logistics audit of the "400,000 tons of basalt in 18 years" claim for Ellora Cave 16.
- **`gravity-hills/`** — High-resolution DEM longitudinal profiles & optical horizon-occlusion audit of Magnetic Hill (Ladakh), Kalo Dungar (Kutch), and Ulta Pani (Mainpat).
- **`gol-gumbaz/`** — Whispering-gallery acoustic geometry & open-recording impulse-response audit of Bijapur’s Gol Gumbaz.

---

## Repository Layout & Verification

```text
ans/
├── index.html          # Series landing hub (GitHub Pages root)
├── README.md           # Charter, methodology, verdicts & roadmap
├── LICENSE             # CC BY 4.0 (sanh2o)
├── nautapa/            # app/, paper/, data/, scripts/, research/, SHA256SUMS.txt
├── konark/             # app/, paper/, data/, scripts/, research/, SHA256SUMS.txt
├── surya-tilak/        # app/, paper/, data/, scripts/, research/, SHA256SUMS.txt
├── thanjavur/          # app/, paper/, data/, scripts/, research/, SHA256SUMS.txt
├── sumerpur/           # app/, paper/, data/, scripts/, research/, SHA256SUMS.txt
└── samrat-yantra/      # app/, paper/, data/, scripts/, sources/, SHA256SUMS.txt
```

Verify cryptographic integrity inside any sub-project:
```sh
for d in nautapa konark surya-tilak thanjavur sumerpur samrat-yantra; do
  (cd "$d" && sha256sum -c SHA256SUMS.txt)
done
```

## License

Creative Commons Attribution 4.0 International (CC BY 4.0) — `sanh2o` (`https://github.com/sanh2o/ans`). Upstream public datasets (IMD, NASA/JPL Horizons, NASA POWER, NOAA PSL, Wikimedia Commons, Kaye 1918) retain their original provenance and licenses.
