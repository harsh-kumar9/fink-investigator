"""Check NEOWISE visits against the historical field and optical standards."""

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys
from urllib.parse import urlencode

from infrared import HERE, POS, COLS, pilot, capture

sys.path.insert(0, str(HERE.parents[1] / "october-census/infrared"))
from compare import read_ipac

FOLDER = HERE / "infrared"
QUERY = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urlencode(
    dict(
        catalog="neowiser_p1bs_psd",
        spatial="cone",
        objstr=f"{POS[0]} {POS[1]}",
        radius=120,
        radunits="arcsec",
        outfmt=1,
        selcols=COLS,
    )
)


def inventory(fetch):
    path = FOLDER / "field.tbl.gz"
    receipt = FOLDER / "field.json"
    if fetch and not receipt.exists():
        FOLDER.mkdir(exist_ok=True)
        raw = pilot.curl(QUERY, [])
        path.write_bytes(gzip.compress(raw, mtime=0))
        pilot.json_write(
            receipt,
            dict(
                url=QUERY,
                sha256_uncompressed=hashlib.sha256(raw).hexdigest(),
                retrieved_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            ),
        )
    meta = json.loads(receipt.read_text())
    if (
        meta["url"] != QUERY
        or hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest()
        != meta["sha256_uncompressed"]
    ):
        raise ValueError("NEOWISE field request or contents changed")
    rows = read_ipac(path)
    if len({r["source_id"] for r in rows}) != len(rows):
        raise ValueError("Duplicate NEOWISE source")
    for r in rows:
        r["dx"], r["dy"] = pilot.offsets(float(r["ra"]), float(r["dec"]), *POS)
        if math.hypot(r["dx"], r["dy"]) > 120.01:
            raise ValueError("Out of field")
        r["event"] = 60415 <= float(r["mjd"]) < 60477
    return rows


def good(r, b=1, quality=1):
    return (
        int(r["qual_frame"]) >= quality
        and r["cc_flags"][b - 1] == "0"
        and float(r[f"w{b}snr"] or -1) >= 5
    )


def scans(rows, x=0, y=0, radius=3, b=1, quality=1):
    # Overlaps in one scan are counted once. Retain the closest match per frame.
    frames = {}
    for r in rows:
        dist = math.hypot(r["dx"] - x, r["dy"] - y)
        if dist <= radius and good(r, b, quality):
            key = r["scan_id"], r["frame_num"]
            if key not in frames or dist < frames[key][0]:
                frames[key] = (dist, r)
    groups = defaultdict(list)
    for (scan, _), (_, r) in frames.items():
        groups[scan].append(float(r[f"w{b}mpro"]))
    values = {k: median(v) for k, v in sorted(groups.items())}
    return dict(
        frames=len(frames),
        scans=len(groups),
        median_mag=median(values.values()) if values else None,
        scan_mags=values,
        median_separation=median(d for d, _ in frames.values()) if frames else None,
    )


def run(fetch):
    rows = inventory(fetch)
    early = [r for r in rows if float(r["mjd"]) < 60415]
    event = [r for r in rows if r["event"]]
    archive = json.loads((HERE / "results/infrared.json").read_text())
    event_ids = sorted(
        r["source_id"] for r in event if math.hypot(r["dx"], r["dy"]) <= 3 and good(r)
    )
    if len(event) != archive["event"]["rows"] or event_ids != sorted(
        r["source_id"] for r in archive["event"]["near"] if "w1" in r["accepted_bands"]
    ):
        raise ValueError("TAP and Gator disagree on NEOWISE event")
    near = {r["source_id"] for r in rows if math.hypot(r["dx"], r["dy"]) <= 6}
    if near != {r["source_id"] for r in archive["history"]["near"]}:
        raise ValueError("TAP and Gator disagree within 6 arcsec")
    target = scans(event)
    checks = []
    for dx in range(-110, 111, 10):
        for dy in range(-110, 111, 10):
            if not 0 < math.hypot(dx, dy) <= 110:
                continue
            n = scans(event, dx, dy)["scans"]
            pre = scans(early, dx, dy)["scans"] if n >= target["scans"] else None
            checks.append((dx, dy, n, pre))
    cat = HERE / "frames"
    # Use the pinned catalog after checking the full request in frames.py.
    meta = json.loads((cat / "standards-1.json").read_text())
    stars = capture(cat, "standards-1", meta["url"], {"ra", "dec", "oid"}, False)
    optical = json.loads((HERE / "results/frames.json").read_text())["measurements"]
    controls = sorted(next(r for r in optical if r["band"] == "g")["residuals"])
    field = {}
    for oid in controls:
        star = next(r for r in stars if r["oid"] == oid)
        xy = pilot.offsets(float(star["ra"]), float(star["dec"]), *POS)
        e, h = scans(event, *xy), scans(early, *xy)
        field[oid] = dict(
            distance=math.hypot(*xy),
            event_scans=e["scans"],
            earlier_scans=h["scans"],
            event_median=e["median_mag"],
            earlier_median=h["median_mag"],
            change_mag=(
                e["median_mag"] - h["median_mag"] if e["scans"] and h["scans"] else None
            ),
        )
    times = [float(r["mjd"]) for r in event if r["source_id"] in event_ids]
    return dict(
        w1_mjd_range=[min(times), max(times)],
        rows=len(rows),
        event_rows=len(event),
        earlier_rows=len(early),
        earlier_field_scans=len({r["scan_id"] for r in early}),
        event_field_scans=len({r["scan_id"] for r in event}),
        event_source_ids=event_ids,
        event_w1=target,
        event_w2=scans(event, b=2),
        earlier_w1=scans(early),
        earlier_w2=scans(early, b=2),
        strict_event_w1=scans(event, radius=1.5, quality=10),
        offset_positions=len(checks),
        as_many_scans=[r for r in checks if r[3] is not None],
        as_many_with_no_earlier_match=sum(r[3] == 0 for r in checks),
        optical_controls=field,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "results/infrared-field.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
