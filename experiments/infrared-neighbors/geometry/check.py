"""Test repeat viewing seasons, position shifts and centered-scan W1 contrasts."""

import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import correlation, median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from archive import fields, pilot, separation, table
from search import matched, pos, quality, score, visits

FIELD = "ZTF21abkqzgr"
NAME = "J224136.29-125344.6"


def ranks(values):
    return [
        sum(v < item for v in values) + (sum(v == item for v in values) + 1) / 2
        for item in values
    ]


def rho(records):
    mag = ranks([r["mag"] for r in records])
    return {
        key: round(correlation(mag, ranks([r[key] for r in records])), 5)
        for key in ("east", "north", "radius")
    }


def offset(target, row):
    ra, dec = target
    return (
        (float(row["ra"]) - ra) * math.cos(math.radians(dec)) * 3600,
        (float(row["dec"]) - dec) * 3600,
    )


def summarize(scans):
    x, y = [median(q[k] for q in scans) for k in ("east", "north")]
    return {
        "n": len(scans),
        "mjd": median(q["mjd"] for q in scans),
        "mag": median(q["mag"] for q in scans),
        "east": x,
        "north": y,
        "radius": math.hypot(x, y),
        "median_scan_radius": median(q["radius"] for q in scans),
        "select": median(q["mag"] for q in scans[::2]),
        "check": median(q["mag"] for q in scans[1::2]),
    }


def run():
    center = fields()[FIELD]["center"]
    cat = table(FIELD, center, "catalog")
    obs = table(FIELD, center, "visits")
    (target,) = [r for r in cat if r["designation"] == NAME]
    xy = pos(target)
    ((_, rows),) = list(matched(obs, [target]))
    base = score(visits(rows))
    if not base["passed"]:
        raise ValueError("Admission did not replay")
    bs, fs = base["bright"]["mjd"], base["faint"]["mjd"]
    group = defaultdict(list)
    for row in rows:
        if quality(row):
            group[row["scan_id"]].append(row)
    scans = []
    for sid, pts in group.items():
        x, y = [median(v) for v in zip(*(offset(xy, r) for r in pts))]
        scans.append(
            {
                "mjd": median(float(r["mjd"]) for r in pts),
                "mag": median(float(r["w1mpro"]) for r in pts),
                "east": x,
                "north": y,
                "radius": math.hypot(x, y),
                "scan_id": sid,
            }
        )
    leads = defaultdict(list)
    blocks = []
    for q in sorted(scans, key=lambda v: v["mjd"]):
        if not blocks or q["mjd"] - blocks[-1][-1]["mjd"] > 30:
            blocks.append([])
        blocks[-1].append(q)
    records = []
    for block in blocks:
        if len(block) < 6:
            continue
        q = summarize(block)
        j = round((q["mjd"] - bs) / (365.25 / 2))
        q.update(
            {
                "half_year_index": j,
                "season": "A" if j % 2 == 0 else "B",
                "offset_days": round(q["mjd"] - bs - j * 365.25 / 2, 3),
            }
        )
        if q["mjd"] in (bs, fs):
            leads[q["mjd"]] = block
        records.append(q)
    original = visits(rows)
    if len(records) != len(original) or any(
        r["select"] != v["select"] or r["check"] != v["check"] or r["mag"] != v["all"]
        for r, v in zip(records, original)
    ):
        raise ValueError("Scan/visit mismatch")
    b, f = [next(v for v in records if v["mjd"] == x) for x in (bs, fs)]
    dx, dy = f["east"] - b["east"], f["north"] - b["north"]
    nearest = min(
        (r for r in cat if r != target), key=lambda r: separation(*pos(r), xy)
    )
    nx, ny = offset(xy, nearest)
    dist = math.hypot(nx, ny)
    delta = math.hypot(dx, dy)
    neighborhoods = []
    for item in sorted(
        [r for r in cat if r != target], key=lambda r: separation(*pos(r), xy)
    )[:5]:
        x, y = offset(xy, item)
        neighborhoods.append(
            {
                "name": item["designation"],
                "east": x,
                "north": y,
                "separation_arcsec": math.hypot(x, y),
                "w1": item["w1mpro"],
            }
        )
    checks = {}
    for lim in (0.3, 0.5, 0.8, 2.5):
        pair = []
        for t in (bs, fs):
            which = [v for v in leads[t] if v["radius"] <= lim]
            pair.append(
                {
                    "n": len(which),
                    "mag": median(v["mag"] for v in which) if which else None,
                }
            )
        checks[str(lim)] = {
            "bright": pair[0],
            "faint": pair[1],
            "contrast": (
                pair[1]["mag"] - pair[0]["mag"] if all(q["n"] for q in pair) else None
            ),
        }
    seasons = {}
    for key in ("A", "B"):
        selected = [q for q in records if q["season"] == key]
        bright = min(selected, key=lambda q: q["select"])
        faint = max(selected, key=lambda q: q["select"])
        typical = [q for q in selected if q["mjd"] not in (bs, fs)]
        seasons[key] = {
            "n_visits": len(selected),
            "median_mag": median(q["mag"] for q in selected),
            "typical_excluding_extreme": median(q["mag"] for q in typical),
            "bright_mjd": bright["mjd"],
            "faint_mjd": faint["mjd"],
            "contrast_select": faint["select"] - bright["select"],
            "contrast_check": faint["check"] - bright["check"],
            "w1_position_spearman": rho(selected),
        }
    # Remove a constant proper-motion-like drift before comparing visit positions.
    for axis in ("east", "north"):
        slope = median(
            (v[axis] - u[axis]) / (v["mjd"] - u["mjd"])
            for u, v in combinations(records, 2)
        )
        for r in records:
            r[axis + "_detrended"] = r[axis] - slope * (r["mjd"] - bs)
    residual = math.hypot(
        *(f[k + "_detrended"] - b[k + "_detrended"] for k in ("east", "north"))
    )
    # Preserve the omitted tail of low-S/N visits when interpreting the selected pair.
    all_dates = defaultdict(list)
    for row in rows:
        all_dates[round((float(row["mjd"]) - bs) / 182.625)].append(row)
    tail = []
    for j, all_rows in sorted(all_dates.items()):
        if j <= max(q["half_year_index"] for q in records):
            continue
        tail.append(
            {
                "half_year_index": j,
                "median_mjd": median(float(q["mjd"]) for q in all_rows),
                "matched_frames": len(all_rows),
                "eligible_scans": len({q["scan_id"] for q in all_rows if quality(q)}),
                "median_frame_snr": median(
                    float(q["w1snr"]) for q in all_rows if q["w1snr"]
                ),
            }
        )
    return {
        "name": NAME,
        "later_undercovered_visits": tail,
        "field": FIELD,
        "source_matches": len(rows),
        "quality_scans": len(scans),
        "eligible_visits": len(records),
        "max_abs_season_offset_days": max(abs(q["offset_days"]) for q in records),
        "seasons": seasons,
        "pair": {
            "bright": b,
            "faint": f,
            "centroid_shift_arcsec": delta,
            "detrended_shift_arcsec": residual,
            "shift_projection_toward_nearest_arcsec": (dx * nx + dy * ny) / dist,
            "centered_scan_cuts_arcsec": checks,
        },
        "catalog_neighbors": neighborhoods,
        "w1_position_spearman": rho(records),
        "visits": records,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results.json")
    pilot.json_write(p.parse_args().out, run())
