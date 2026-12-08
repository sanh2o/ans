"""Check every displayed clock against its independent archived Horizons row."""
import csv
from datetime import datetime, timedelta
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
source = (data / "horizons-jaipur-2026.txt").read_text()
entries = source.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
with (data / "samrat-2026.csv").open(newline="") as stream:
    days = list(csv.DictReader(stream))
assert len(days) == len(entries) == 365
for row, line in zip(days, entries):
    parts = line.split()
    noon = datetime.strptime(parts[0], "%Y-%b-%d").replace(hour=12)
    expected = noon + timedelta(seconds=round(float(parts[-1]) * 3600))
    assert row["date"] == noon.date().isoformat()
    assert row["dial_reading_at_IST_noon"] == expected.strftime("%H:%M:%S"), row
print("All 365 dates and clock strings match the archived ephemeris.")
