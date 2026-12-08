#!/usr/bin/env python3
"""
Step 04: Build compact offline JS data bundle (app/data.js) for app/index.html.

Pre-projects all 641 Indian district polygons from india_districts_geo.json into
compact SVG path strings (viewBox 0 0 560 620) and combines them with data/app_data.json
so app/index.html runs completely offline via file:// or static hosting with zero fetches.
"""
from __future__ import annotations

import json
import os
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
APP = ROOT / "app"
APP.mkdir(parents=True, exist_ok=True)
GEO_PATH = Path(os.environ.get("DISTRICTS_GEO", "data/external/india_districts_geo.json"))

# Equirectangular projection centered at 22 deg N into 560 x 620 SVG viewBox
LON_MIN, LON_MAX = 67.5, 98.0
LAT_MIN, LAT_MAX = 6.5, 37.5
COS_22 = math.cos(math.radians(22.0))
W, H = 560.0, 620.0
SPAN_X = (LON_MAX - LON_MIN) * COS_22
SPAN_Y = LAT_MAX - LAT_MIN
SCALE = min((W - 20.0) / SPAN_X, (H - 20.0) / SPAN_Y)
OFF_X = (W - SPAN_X * SCALE) / 2.0
OFF_Y = (H - SPAN_Y * SCALE) / 2.0


def proj(lon: float, lat: float) -> tuple[float, float]:
    x = OFF_X + (lon - LON_MIN) * COS_22 * SCALE
    y = OFF_Y + (LAT_MAX - lat) * SCALE
    return round(x, 1), round(y, 1)


def ring_to_svg(ring: list[list[float]]) -> str:
    pts = [proj(p[0], p[1]) for p in ring]
    if len(pts) < 3:
        return ""
    # Deduplicate consecutive identical rounded points to shrink size cleanly
    out = [pts[0]]
    for pt in pts[1:]:
        if pt != out[-1]:
            out.append(pt)
    if len(out) < 3:
        return ""
    cmds = [f"M{out[0][0]},{out[0][1]}"] + [f"L{p[0]},{p[1]}" for p in out[1:]] + ["Z"]
    return "".join(cmds)


def main() -> None:
    app_data = json.loads((DATA / "app_data.json").read_text(encoding="utf-8"))
    geo = json.loads(GEO_PATH.read_text(encoding="utf-8"))["features"]

    paths_by_id: dict[int, str] = {}
    for feat in geo:
        cid = int(feat["properties"]["censuscode"])
        geom = feat["geometry"]
        parts = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
        segs = []
        for rings in parts:
            s = ring_to_svg(rings[0])
            if s:
                segs.append(s)
        paths_by_id[cid] = "".join(segs)

    for d in app_data["districts"]:
        d["p"] = paths_by_id.get(int(d["id"]), "")

    bundle = "window.NAUTAPA_DATA=" + json.dumps(app_data, separators=(",", ":")) + ";\n"
    out_js = APP / "data.js"
    out_js.write_text(bundle, encoding="utf-8")
    print(f"Wrote {out_js} ({out_js.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
