# Evidence and prior work

Research cut-off: 5 December 2026. Numerical results are model predictions. Manual readings on a map image have lower positional accuracy than the solar calculation.

## What came before

| Source | Overlap with this work | Implication |
|---|---|---|
| [Jinimon and Kurup, Heritage 10, pp. 385–393](https://heritageuniversityofkerala.com/JournalPDF/Volume10/24.pdf) | The paper is specifically about this shadow. Pages 392–393 discuss taper, base containment, geographic location and the midday Sun. | The subject has a direct academic precedent. These pages present interpretations without a daily prediction series or a dated survey of the shadow edge. |
| [Geva and Mukherji, 2007](https://doi.org/10.1260/147807707782581756) | Digital daylight simulations at the same monument, with particular attention to interior light levels. The paper cites related work from 2001 and 2006. | Quantitative lighting simulation here also has a precedent. |
| [The Shadow Myth, Explained](https://www.brihadeeswara.com/architecture/shadow-mystery) | Gives the approximately 41 m winter projection and a June estimate, but places zenith dates around 24 May and 19 July. | Credit the winter estimate. The reproducible model and Indian astronomical outreach calendar support April/August. |
| [ProperPandit’s Thanjavur fact-check](https://www.properpandit.com/blog/temple-myths-konark-thanjavur-lepakshi-fact-check) | Already computes roughly 40 m north in late December, distinguishes April/August from the equinoxes and suggests a winter visit. Identifies itself as AI-assisted. | The seasonal explanation and proposed winter observation are prior public work. |
| [Pichard, IGNCA architectural study](https://ignca.gov.in/tanjavur-brhadisvara-an-architectural-study/) and [publisher’s excerpts](https://ignca.gov.in/7350-2/) | Detailed site documentation, square sanctuary, raised socle, galleries and subsidiary shrines. | Architecture has been surveyed extensively. The excerpt gives a socle height of nearly two metres. The full monograph and survey archive have not been comprehensively reviewed here. |

**Search record.** English combinations included Thanjavur, Tanjavur, Tanjore, Brihadisvara, Brihadeeswara, shadow, noon, December, 3D simulation, solar orientation, measured plan, and Candikesvara height. Tamil searches included “தஞ்சை பெரிய கோவில்”, “விமானத்தின் நிழல்” and “நண்பகல்”. A Tamil-language visitor video also discusses visible shadow. Upload dates alone cannot establish the local date and time of a photograph. [Visitor video](https://www.youtube.com/watch?v=CoZov0QGqEY)

The [index search snapshot](index-search.json) stores actual query URLs, returned counts and screened titles. Crossref's 30 highest-ranked results for the query were largely on other temples or unrelated uses of “shadow”. The first 30 of 111 OpenAlex matches included related daylight and visual-setting studies. The stated arXiv query returned zero entries. General web search found the direct Heritage study missed by those first pages. Book chapters, local theses, paywalled material and unindexed Tamil publications limit coverage. The defensible contribution is a replicable calculation, model-to-model validation and a quantified receiver test.

## Model inputs

| Input | Source | Treatment |
|---|---|---|
| Latitude 10.784° N, longitude 79.132° E | [UNESCO periodic reporting, component 250–001](https://whc.unesco.org/document/216408) | A site reference for solar coordinates. The tower centre is picked separately on the tile. |
| Heights 59.82, 61, 65 and 66 m | [UNESCO inscription](https://whc.unesco.org/en/list/250/), [UNESCO/NHK](https://whc.unesco.org/en/documents/122141), [ICOMOS evaluation, printed p. 55](https://www.icomos.org/images/DOCUMENTS/World_Heritage/Volumes_Evaluation/EN_Volume_d%C3%A9valuation_2004_COMPLET.pdf#page=62), [Heritage paper, p. 385](https://heritageuniversityofkerala.com/JournalPDF/Volume10/24.pdf) | Four published scenarios. Descriptions vary in the precision of their height datums. The 61 m baseline preserves continuity with the initial estimate. |
| 30 m by 30 m square; enclosure about 240 by 120 m | Same ICOMOS evaluation | Use the main square, not the entire raised platform complex. Circles of radius 15 and 21.213 m bound a centred square at every bearing. |
| Solar equations and independent ephemeris | [USNO algorithm](https://aa.usno.navy.mil/faq/sun_approx), [NASA JPL Horizons](https://ssd.jpl.nasa.gov/horizons/), [archived query](../data/horizons-query.txt) | Airless comparison for a point Sun. Solar parallax and other precision adjustments in Horizons contribute to differences. |
| Regional calendar | [Astronomical Society of India](https://astron-soc.in/outreach/activities/zero-shadow-day/) | The regional grouping lists 17 April and 25 August. The nearest transit depends on site and year. |
| Published plan and site interpretation | [CEC course, PDF p. 17](https://cec.nic.in/webpath/curriculum/Module/FART/Paper27/11/downloads/script.pdf#page=17), [historical ground plan, PDF p. 22](https://ignca.gov.in/Asi_data/11617.pdf#page=22), [Friends of Heritage Sites view](https://artsandculture.google.com/story/brihadeesvara-temple-thanjavur-friends-of-heritage-sites/HgWhnVO44mWnIw) | Used to identify the main shrine and the northern subsidiary shrine. The spatial picks use the north-up tile below. |

## Reproduce the map readings

Inspect the [original 256 × 256 tile](https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/18/123173/188693). The origin is at its upper left. Read the centre of the ground footprint at roughly (141,162). The visible top appears displaced relative to the footprint. Two points along the northern enclosure (20,97) and (236,18) give 20.1° north of east. Adopt 20° for the local square. The COS latitude correction yields 0.587 m per source pixel. The [numerical picks](../data/plan-picks.json) include the tile checksum. Source imagery is Esri World Imagery and its contributors.

The rectangular pick (127,100) to (153,125) encloses the apparent northern roof core. It is a screening device for possible obstruction. At 61 m assumed height, the 21 December projected endpoint lies near (141,91), just north of the marked core. The image does not resolve all raised surfaces or their elevations. The visual centre, registration, offsets of elevated objects, finite pixels and acquisition date all limit physical interpretation. In particular, the interval between pixel rows 91 and 100 is too small to assume the ray clears the building. The paper quantifies this limitation with a 3 m centre sensitivity.

## Photo search

The query used the Commons geosearch API, namespace 6, 450 m radius around 10.7828° N, 79.1318° E, with a 500-file cap and returned original-time metadata. The dataset contains 500 filenames and 427 parseable timestamps. Screening for a necessarily exterior winter point and a ±15 minute window gave [Tanjore 28.jpg](https://commons.wikimedia.org/wiki/File:Tanjore_28.jpg). The tower is visible; the pavement endpoint is outside the photograph. No clock offset was verified for that camera. This bounded search neither establishes that useful photos do not exist nor supplies a positive observation. The frozen metadata, shortlist and filtering code are provided for replication.
