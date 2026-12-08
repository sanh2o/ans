"""Download and verify the originals used to extract the two rainfall series."""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path
from urllib.request import Request, urlopen

DATA = Path(__file__).resolve().parents[1] / "data"
CATALOGUE = "https://nwdp.nwic.gov.in/dataset/1f2e35bc-9dd1-4040-a760-c0a175f593b3/resource/"
GAUGES = {
    "8b73ccfb.csv": "8b73ccfb-0b27-4b5e-bd98-6d0470a23495/download/rainfall_manual_daily_rajasthan-sw_rj_1991_2020.csv",
    "3ec27a2d.csv": "3ec27a2d-7569-42c2-8da0-053e4a1bf3d9/download/rainfall_manual_daily_rajasthan_sw_rj_2021_2025.csv",
}

def fetch(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, digest in json.loads((DATA / "upstream-sha256.json").read_text()).items():
        path = directory / name
        if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == digest:
            continue
        if name in GAUGES:
            request = Request(CATALOGUE + GAUGES[name])
        else:
            request = Request("https://www.imdpune.gov.in/cmpg/Griddata/rainfall.php",
                              data=("rain=" + path.stem).encode())
        with urlopen(request, timeout=180) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Provider returned different bytes for {name}. Existing files were preserved.")
        with tempfile.NamedTemporaryFile(dir=directory, delete=False) as temporary:
            temporary.write(data)
        Path(temporary.name).replace(path)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch_directory", type=Path)
    fetch(parser.parse_args().scratch_directory)
