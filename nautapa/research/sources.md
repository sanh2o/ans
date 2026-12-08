# Primary Source Register — ANS/Nautapa

Every primary meteorological, astronomical, geographical, and textual source used in this audit is documented below with exact provenance.

---

## 1. Meteorological & Climate Datasets

1. **IMD High-Resolution Daily Gridded Rainfall (`0.25° × 0.25°`, `1901–2025`)**
   - **Citation:** Pai, D. S., Sridhar, L., Rajeevan, M., Sreejith, O. P., Satbhai, N. S., & Mukhopadhyay, B. (2014). Development of a new high spatial resolution ($0.25^\circ \times 0.25^\circ$) long period (1901–2010) daily gridded rainfall data set over India and its comparison with existing data sets over the region. *MAUSAM*, 65(1), 1–18. DOI: `10.54302/mausam.v65i1.851`.
   - **Upstream provider:** India Meteorological Department (IMD), Pune (`https://www.imdpune.gov.in/cmpg/Griddata/Rainfall_25_Bin.html`).
   - **Local archive:** `$HYDRODATA_DIR/imd_rain/rain_1901.bin` through `rain_2025.bin` (125 files, `float32` little-endian, `days × 129 × 135`, grid `6.5°–38.5° N`, `66.5°–100.0° E`, missing value `-999.0`).

2. **IMD Daily Gridded Temperature (`1.0° × 1.0°`, `1951–2025`)**
   - **Citation:** Srivastava, A. K., Rajeevan, M., & Kshirsagar, S. R. (2009). Development of a high resolution daily gridded temperature data set (1969–2005) for the Indian region. *Atmospheric Science Letters*, 10(4), 249–254. DOI: `10.1002/asl.232` (extended back to 1951 and forward to 2025 by IMD Pune).
   - **Upstream provider:** IMD Pune (`https://www.imdpune.gov.in/cmpg/Griddata/Maxtemp_Bin.html` & `Mintemp_Bin.html`).
   - **Local archive:** `$HYDRODATA_DIR/imd_temp/tmax_1951.bin`..`tmax_2025.bin` and `tmin_1951.bin`..`tmin_2025.bin` (150 files, `float32` little-endian, `days × 31 × 31`, grid `7.5°–37.5° N`, `67.5°–97.5° E`).

3. **NOAA Oceanic Niño Index (ONI, ERSSTv5, `1950–2025`)**
   - **Source:** NOAA Physical Sciences Laboratory / Climate Prediction Center (`https://psl.noaa.gov/data/correlation/oni.data`).
   - **Archived snapshot:** `data/oni.data` (SHA-256 recorded in `data/upstream-sha256.json`).

4. **Indian District Boundaries (Census 2011, 641 Districts)**
   - **Source:** DataMeet Community Maps (`2011_Dist.shp`), simplified GeoJSON and metadata verified in `$DISTRICTS_DIR/results/districts_meta.json` and `web/data/india_districts_geo.json`.

---

## 2. Astronomical Computation

5. **Swiss Ephemeris (`pyswisseph`)**
   - **Reference frame:** Official Indian National Calendar **Lahiri (Chitra Paksha)** ayanamsa (`SIDM_LAHIRI`) as primary; **Surya Siddhanta** (`SIDM_SURYASIDDHANTA`) as sensitivity check.
   - **Basis:** JPL DE431/Moshier planetary ephemeris for apparent geocentric ecliptic longitude of the Sun; root-finding to `< 1 minute` precision for every solar Nakshatra boundary ($k \cdot 13^\circ20'$, $k = 0 \dots 26$) across `1901–2026` plus historical/future precession benchmark years (`550 CE`, `1200 CE`, `1650 CE`, `1800 CE`, `1901 CE`, `2026 CE`, `2500 CE`).

---

## 3. Prior Scientific Literature

6. **De, U. S., Joshi, U. R., & Prakasa Rao, G. S. (2004).** Nakshatra based rainfall climatology. *MAUSAM*, 55(2), 305–312.
   - Established that 13–14 day Nakshatra rainfall periods exhibit very high interannual Coefficients of Variation (40–80%+ even in peak monsoon), limiting deterministic Nakshatra forecasting for operational farming.
7. **Rajeevan, M., Gadgil, S., & Bhate, J. (2010).** Active and break spells of the Indian summer monsoon. *Journal of Earth System Science*, 119(3), 229–247.
   - Defines the Core Monsoon Zone (CMZ, $18^\circ\text{–}28^\circ\text{ N}, 73^\circ\text{–}82^\circ\text{ E}$) used widely in Indian monsoon diagnostics.
8. **Gadgil, S. (2003).** The Indian monsoon and its variability. *Annual Review of Earth and Planetary Sciences*, 31, 429–467.
   - Foundational dynamical account of the seasonal ITCZ migration, ENSO, and Indian Ocean Dipole drivers of interannual monsoon variability.
9. **Bavadekar, S. N., & Mooley, D. A. (1981)** / **IMD Monsoon Onset Climatology:** Normal onset over Kerala around 1 June ($\sigma \approx 7$ days), reaching central/northwest India through June.

---

## 4. Traditional & Historical Textual Sources

10. **Varahamihira (c. 505–587 CE), *Brihat Samhita*, Chapters 21–28 (*Garbhalakshana*, *Garbhadharana*, *Pravarshana*, *Rohiniyoga*).**
    - Standard English translation: M. Ramakrishna Bhat (1981), *Varāhamihira's Bṛhat Saṁhitā*, Motilal Banarsidass, Delhi (available on Internet Archive). Chapter 21 specifies the 195-lunar-day gestation period between winter atmospheric signs and monsoon precipitation; Chapter 24 treats Rohini conjunctions.
11. **Ghagh and Bhaddari (*Ghagh aur Bhaddari ki Kahavatein*, ~16th–17th c. CE oral-agricultural corpus of the Gangetic plains).**
    - Classic compilations: Ram Naresh Tripathi (1931), *Ghāgh aur Bhaḍḍarī*, Hindustani Academy, Allahabad; W. Crooke (1888), *A Rural and Agricultural Glossary for the North-Western Provinces and Oudh*. Encodes North Indian monsoon proverbs on *Rohini/Nautapa*, *Ardra*, *Magha*, *Purva*, *Hasta (Hathiya)*, and *Swati*.
12. **Kerala *Njattuvela* Agricultural Calendar (Malayalam Kollam Era tradition).**
    - Traditional 27-fold solar Nakshatra cycle (~13.5 days each), notably *Thiruvathira (Ardra) Njattuvela* (late June–early July), historically used for planting black pepper, ginger, and wetland rice across Kerala; documented by Kerala Agricultural University (KAU) agro-meteorology extension publications.
