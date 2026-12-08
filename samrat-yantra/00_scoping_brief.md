# Rajasthan study — scoping brief (proposal, 5 Dec 2026)

Historical scoping proposal. The completed local app, manuscript and data are indexed in [the project README](README.md).

## Selection criteria
1. The legend makes a **numerical or yes/no claim** that can be checked.
2. Free online data plus computation can settle it, with no field visit needed.
3. Low cost: reuse the ANS solar code where possible.
4. Room for something new beyond existing blog posts.

## Candidates screened

| Candidate | Claim to test | Data | Cost | Verdict |
|---|---|---|---|---|
| **Samrat Yantra, Jantar Mantar, Jaipur** | "Accurate to 2 seconds", "shadow moves 1 mm/s", "27 m tall", "world's largest sundial" | Published dimensions, Kaye 1918 (pre-1929; check archive.org), jantarmantar.org, NASA Horizons, Commons photos | **Low**: reuses Thanjavur solar code | **Recommended** |
| Bhangarh Fort | The ASI sunset ban is unique, so it must be about ghosts | ASI monument timing lists | Very low | Good short add-on; too thin for a paper |
| Kuldhara | 84 villages emptied "overnight" in 1825 | Gazetteers, censuses, Roy et al. 2017 (Current Science, earthquake) | High: scattered archives | Defer |

## Recommended study: "Two seconds of what?"

### Claims and first checks (rough numbers to verify)

| # | Popular claim | First check | Status |
|---|---|---|---|
| C1 | Shadow moves about 1 mm/s | Quadrant radius ~15.2 m (Perlus) × Earth rotation = **1.1 mm/s** | Likely true |
| C2 | "Accurate to 2 seconds" | Sun's disc is 0.533° wide, so the geometric penumbra spans **~128–139 s of time on any sundial, whatever its size** (~141–154 mm on this quadrant) | Needs care: 2 s is the scale step, not the blur |
| C3 | "Penumbra up to 30 mm" (Wikipedia), "6–7 s soft edge" (bordersundials) | 30 mm corresponds to only ~3.2 m from the gnomon edge, not 15 m | Looks wrong or means the *perceived* edge; model with limb darkening |
| C4 | Gnomon "27 m / 88 ft" tall | jantarmantar.org and Perlus give **22.6 m / 74 ft** | Conflict to resolve (Kaye 1918, geometry) |
| C5 | "Accurate to IST within 2 s once converted" | Jaipur is 26.7 min behind the IST meridian; the equation of time adds −14 to +16 min | Conversion explainer; not an error |
| C6 | "World's largest sundial" | Qualifier matters: "stone", "gnomon height", "dial area" | Survey of competitors |

### Method
1. Reuse `scripts/analyse.js` (USNO) and the Horizons validation for the Jaipur coordinates (26.9247° N, 75.8244° E).
2. Penumbra model: intensity across the shadow edge with solar limb darkening; work out how precisely an observer, or the bead/rod trick, can locate the 50% point.
3. Error budget: penumbra centring, gnomon edge alignment to the pole, quadrant tilt and graduation errors (as published), refraction and reading parallax. Compare with Sharma's published field estimates (±10 to ±90 s).
4. Claim genealogy: trace where "2 seconds", "1 mm/s", "27 m" and "30 mm" first appear and how they spread.
5. Optional: screen Commons photos with timestamps near the dial, using the same code as `scripts/screen.js`.

### Outputs (on the VPS)
- `Rajasthan/` code + data, GitHub Pages explainer with an interactive penumbra slider, 5–6 page paper draft, claim-by-claim verdict table.

### Prior work to credit
Kaye (1918); V. N. Sharma, *Sawai Jai Singh and His Astronomy* (1995) and the Cambridge review; Perlus / jantarmantar.org (penumbra critique already noted); bordersundials.co.uk.
