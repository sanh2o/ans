"""Embed the published CSVs so the app works on local files without a server."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
def rows(filename):
    with (root / "data" / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))

seasons = {r["date"]: [r["dial_reading_at_IST_noon"], float(r["dial_minus_IST_min"]),
                       float(r["penumbra_full_s"]), float(r["sun_diameter_arcsec"]), float(r["declination_deg"])]
           for r in rows("samrat-2026.csv")}
profile = [[float(r[k]) for k in ("edge_position_disc_radii", "visible_limb_darkened")]
           for r in rows("penumbra-profile.csv")]
(root / "app" / "data.js").write_text("const observations = " + json.dumps(
    {"days": seasons, "profile": profile}, separators=(",", ":")) + ";\n")
