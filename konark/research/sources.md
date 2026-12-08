# Primary Source Register — ANS/Konark

Every astronomical, architectural, and gnomonic reference used in this audit is documented below.

---

## 1. Ephemeris & Astronomical Standards

1. **NASA/JPL Horizons System (DE441 Ephemeris)**
   - **Endpoint:** `https://ssd.jpl.nasa.gov/api/horizons.api`
   - **Observer coordinates:** Konark Sun Temple, Odisha (`19.8876° N, 86.0945° E`, elevation `10 m`, geodetic WGS-84), apparent airless topocentric solar azimuth & elevation (`QUANTITIES=4`).
   - **Archived snapshots:** `data/horizons_seasons_2026.txt` (10-minute intervals on Mar 20, Jun 21, Sep 23, Dec 21, 2026) and `data/horizons_noon_2026.txt` (all 365 daily transits at `06:15 UT = 11:45 IST`), SHA-256 recorded in `data/upstream-sha256.json`.
2. **Swiss Ephemeris (`pyswisseph`)**
   - Used for continuous 365-day × 5-minute (`105,120` epochs) topocentric solar position computation, cross-validated to `< 0.01°` RMS against NASA/JPL Horizons DE441.
3. **US Naval Observatory (USNO) / Meeus (1998) Analytic Solar Equations**
   - Jean Meeus (1998), *Astronomical Algorithms*, 2nd ed., Willmann-Bell, Ch. 25 & 28. Used inside the offline browser explorer (`app/index.html`) and verified against JPL Horizons DE441 to `< 0.02°` RMS.

---

## 2. Archaeological & Architectural Primary Literature

4. **Mitra, Debala (1968; rev. eds. 1976, 1986).** *Konarak*. Archaeological Survey of India (ASI), New Delhi.
   - Authoritative ASI architectural handbook documenting the 24 plinth wheels (12 pairs along the northern and southern walls of the *jagamohana* and *deul* basement), wheel diameter `9 ft 9 in` (`~2.97 m`), 8 thick and 8 thin spokes, carved rim beads, and projecting central hub (`~1 ft`).
5. **UNESCO World Heritage List — Sun Temple, Konârak (Inscription No. 246, 1984).**
   - Official nomination and ICOMOS advisory evaluation (`https://whc.unesco.org/en/list/246/`): 13th-century Kalinga chariot temple commissioned under Eastern Ganga king Narasimhadeva I (c. 1250 CE), 24 wheels (~3 m diameter) on north and south flanks, east-west axial orientation.
6. **Boner, Alice, Rath Sarma, Sadasiva, & Das, Rajendra Prasad (1972).** *New Light on the Sun Temple of Koṇārka: Four Unpublished Manuscripts Relating to Construction History and Ritual of This Temple*. Chowkhamba Sanskrit Series Office, Varanasi.
   - Critical edition and translation of the *Baya Chakada* and related Odia temple manuscripts documenting construction chronology and *ratha* (chariot) iconography.

---

## 3. Gnomonics & Sundial Physics References

7. **Rohr, René R. J. (1970 / 1996).** *Sundials: History, Theory, and Practice*. Dover Publications, New York.
   - Standard spherical gnomonics for direct south/north vertical dials, declining walls, polar-aligned styles ($\tan\theta = \sin\phi\tan H$), and non-polar perpendicular nodus/pin projections.
8. **Waugh, Albert E. (1973).** *Sundials: Their Theory and Construction*. Dover Publications, New York.
   - Practical geometry of shadow reach ($L \cot\gamma$), Equation of Time, longitude correction, and solar-disc penumbra angular blur ($0.533^\circ$).
