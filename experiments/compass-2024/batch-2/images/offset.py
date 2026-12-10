"""Check the fading star's signed positions on later nights and direct-image counterparts."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
YEAR = HERE.parents[1]
sys.path.insert(0, str(YEAR.parents[1]))
import compass
import compass_archive
import compass_astrometry
import compass_reference
import compass_direct
import pilot

NAME = "ZTF18abckrpd"
COND = ("field", "rcid", "jdstartref", "jdendref")


def run(fetch):
    anchors, history, _ = compass_archive.load(YEAR / "snapshot")
    anchor = next(a for a in anchors if pilot.oid(a) == NAME)
    src = HERE / "offset-source"
    src.mkdir(exist_ok=True)
    path = src / "manifest.json"
    meta = json.loads(path.read_text()) if path.exists() else {"sources": {}}
    if not fetch and "history.json.gz" not in meta["sources"]:
        raise ValueError("Missing reference history")
    params = {
        "objectId": NAME,
        "columns": pilot.COLUMNS + "," + ",".join("i:" + k for k in COND),
        "output-format": "json",
    }
    raw = pilot.store_raw(src, meta, "history.json.gz", pilot.FINK + "/objects", params)
    if fetch:
        pilot.json_write(path, meta)
    extended = {str(r["i:candid"]): r for r in pilot.histories(raw)[NAME]}
    available = {}
    for r in history[NAME]:
        if not compass.quality(r):
            continue
        cid = str(r["i:candid"])
        q = extended[cid]
        if any(r[k] != q[k] for k in ("i:jd", "i:ra", "i:dec", "i:fid", "i:isdiffpos")):
            raise ValueError("Public and snapshot positions differ")
        available[cid] = q
    end = {**anchor, "i:jd": max(r["i:jd"] for r in available.values())}
    edge = pilot.day_of(anchor["i:jd"])
    direct_dir = HERE.parent / "direct" / NAME
    receipt = json.loads((direct_dir / "photometry.json").read_text())
    direct = compass_direct.capture(
        direct_dir,
        "photometry",
        receipt["url"],
        {"expid", "ra", "dec", "mjd", "ccdid", "qid", "field", "oid", "filtercode"},
        False,
    )
    result = {}
    for fid, band in compass.BANDS.items():
        pairs = {}
        for split in ["through_anchor", "after_anchor"]:
            groups = defaultdict(list)
            for r in available.values():
                d = pilot.day_of(r["i:jd"])
                if (
                    r["i:fid"] != fid
                    or (split == "through_anchor" and r["i:jd"] > anchor["i:jd"])
                    or (split == "after_anchor" and d <= edge)
                ):
                    continue
                groups[tuple(r["i:" + k] for k in COND)].append(r)
            rows = []
            for ref, g in sorted(groups.items()):
                rows.extend(
                    compass_astrometry.date_pairs(compass_astrometry.daily(end, g, fid))
                )
            used = set()
            for pair in rows:
                days = {pair["positive"], pair["negative"]}
                if used & days:
                    raise ValueError("One date reused across reference groups")
                used.update(days)
            pairs[split] = rows
        if not pairs["through_anchor"]:
            continue
        initial = [
            median(p[k] for p in pairs["through_anchor"]) for k in ["east", "north"]
        ]
        length = math.hypot(*initial)
        model = {
            "case": {
                "ra": anchor["i:ra"],
                "dec": anchor["i:dec"],
                "best_band": band,
                "bands": {band: {"training_east_north_arcsec": initial}},
            },
            "pairs": pairs,
        }
        matched = compass_reference.matched_positions(
            available, model, [r for r in direct if r["filtercode"] == "z" + band]
        )
        result[band] = {}
        for tag, rows in pairs.items():
            f = (
                [median(p[k] for p in rows) for k in ["east", "north"]]
                if rows
                else None
            )
            result[band][tag] = {
                "pairs": len(rows),
                "positive_minus_negative_east_north_arcsec": f,
                "original_direction_projection_arcsec": (
                    sum(a * b for a, b in zip(initial, f)) / length if f else None
                ),
                "direct_crosscheck": {
                    k: v for k, v in matched[tag].items() if k != "paired_projections"
                },
            }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    out = run(a.fetch)
    path = HERE / "offset.json"
    if a.fetch:
        pilot.json_write(path, out)
    else:
        compass.check_replay(out, json.loads(path.read_text()), str(path))
    print(json.dumps(out, indent=2))
