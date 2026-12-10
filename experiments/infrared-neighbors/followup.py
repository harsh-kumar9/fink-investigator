"""Check both infrared bands, visit coverage and field stability for the admitted source."""

import argparse
from collections import defaultdict
from statistics import median
from pathlib import Path
from archive import HERE, fields, pilot, table
from search import matched, pos, visits, separation
from optical import target
import json


def relaxed(rows, b):
    groups = defaultdict(list)
    for r in rows:
        if (
            r["cc_flags"][b - 1] == "0"
            and r["moon_masked"][b - 1] == "0"
            and int(r["qual_frame"]) > 0
            and r["nb"] == "1"
            and r[f"w{b}mpro"]
            and float(r[f"w{b}sigmpro"] or -1) > 0
        ):
            groups[r["scan_id"]].append((float(r["mjd"]), float(r[f"w{b}mpro"])))
    return {
        k: (median(x for x, _ in v), median(y for _, y in v)) for k, v in groups.items()
    }


def windows(obs):
    by_scan = defaultdict(list)
    for r in obs:
        by_scan[r["scan_id"]].append(float(r["mjd"]))
    groups = []
    for t, k in sorted((median(ts), k) for k, ts in by_scan.items()):
        if not groups or t - groups[-1][-1][0] > 30:
            groups.append([])
        groups[-1].append((t, k))
    return groups


def seasonal(rows, groups, b):
    good = relaxed(rows, b)
    out = []
    for v in groups:
        t = median(t for t, _ in v)
        values = [good[k][1] for _, k in v if k in good]
        out.append(
            dict(
                mjd=t,
                date=str(pilot.day_of(t + 2400000.5)),
                field_scans=len(v),
                n=len(values),
                mag=median(values) if values else None,
                scatter=(
                    median(abs(x - median(values)) for x in values) if values else None
                ),
            )
        )
    return out


def contrast(v):
    out = {}
    for season in ["spring", "fall"]:
        group = [
            r
            for r in v
            if r["n"] >= 3 and (r["date"][5:7] < "07") == (season == "spring")
        ]
        early = [r["mag"] for r in group if "2014" <= r["date"][:4] <= "2016"]
        late = [r["mag"] for r in group if "2022" <= r["date"][:4] <= "2024"]
        out[season] = dict(
            early=early,
            late=late,
            delta=median(late) - median(early) if early and late else None,
        )
    return out


def run():
    r = target()
    field = r["field"]
    obs = table(field, fields()[field]["center"], "visits")
    cat = json.loads((HERE / "results.json").read_text())["fields"][field]["sources"]
    dates = windows(obs)
    out = {}
    for star, rows in matched(obs, cat):
        v = visits(rows)
        endpoints = [
            next((p["all"] for p in v if abs(p["mjd"] - r[k]["mjd"]) <= 5), None)
            for k in ("bright", "faint")
        ]
        record = dict(
            separation_arcsec=separation(*pos(star), pos(r)),
            strict_endpoints=endpoints,
            change=endpoints[1] - endpoints[0] if None not in endpoints else None,
        )
        for b in (1, 2):
            relaxed_visits = seasonal(rows, dates, b)
            record[f"W{b}"] = dict(
                strict=visits(rows, b),
                relaxed=relaxed_visits,
                comparison=contrast(relaxed_visits),
            )
        out[star["name"]] = record
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "followup.json")
    a = p.parse_args()
    pilot.json_write(a.out, run())
