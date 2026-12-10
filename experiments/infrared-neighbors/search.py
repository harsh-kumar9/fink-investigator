"""Find large W1 visit changes and test the selected dates on other scans."""

import argparse
from collections import Counter, defaultdict
from statistics import median
import json
import math
from pathlib import Path
from archive import HERE, IR, fields, ledger, pilot, read_ipac, separation, table


def quality(r, band=1):
    return (
        r["cc_flags"][band - 1] == "0"
        and r["moon_masked"][band - 1] == "0"
        and int(r["qual_frame"]) > 0
        and r["nb"] == "1"
        and float(r[f"w{band}snr"] or -1) >= 10
        and 0 < float(r[f"w{band}sigmpro"] or -1) <= 0.15
        and math.isfinite(float(r[f"w{band}mpro"] or "nan"))
    )


def visits(rows, band=1):
    scans = defaultdict(list)
    last = None
    group = 0
    for r in sorted(rows, key=lambda r: float(r["mjd"])):
        if not quality(r, band):
            continue
        t = float(r["mjd"])
        # Older control queries omit scan IDs. Overlapping frames are 11s
        # apart there, with a gap of at least 91 min to the next scan.
        if last is None or t - last > 0.01:
            group += 1
        last = t
        scans[r.get("scan_id", group)].append((t, float(r[f"w{band}mpro"])))
    points = sorted(
        (median(t for t, _ in v), median(m for _, m in v)) for v in scans.values()
    )
    groups = []
    for t, m in points:
        if not groups or t - groups[-1][-1][0] > 30:
            groups.append([])
        groups[-1].append((t, m))
    return [
        dict(
            mjd=median(t for t, _ in v),
            n=len(v),
            select=median(m for _, m in v[::2]),
            check=median(m for _, m in v[1::2]),
            all=median(m for _, m in v),
        )
        for v in groups
        if len(v) >= 6
    ]


def score(v):
    out = dict(visits=len(v), passed=False)
    if len(v) < 10:
        return out
    bright = min(v, key=lambda p: p["select"])
    faint = max(v, key=lambda p: p["select"])
    delta = faint["select"] - bright["select"]
    check = faint["check"] - bright["check"]
    out.update(
        bright=bright,
        faint=faint,
        selection_mag=delta,
        reserved_mag=check,
        passed=delta >= 0.25 and check >= 0.15,
    )
    return out


def calibrate():
    results = {}
    counts = Counter(dict(tp=0, fp=0, tn=0, fn=0))
    for row in json.loads((IR / "results.json").read_text()):
        name = row["designation"]
        result = score(visits(read_ipac(IR / (name + ".tbl.gz"))))
        expected = row["role"] == "target"
        counts[
            ("t" if result["passed"] == expected else "f")
            + ("p" if result["passed"] else "n")
        ] += 1
        results[name] = dict(expected=expected, **result)
    return dict(
        counts=counts,
        gate=counts["tp"] == 1
        and counts["tn"] == 2
        and not counts["fp"] + counts["fn"],
        cases=results,
    )


def pos(r):
    return (float(r["ra"]), float(r["dec"]))


def reason(r, cat, anchors):
    if not 20 <= float(r["dist"]) <= 145:
        return "outside annulus"
    if r["ext_flg"] != "0" or r["nb"] != "1" or r["cc_flags"][0] != "0":
        return "extended, blended or flagged"
    if not 8.5 <= float(r["w1mpro"] or -1) <= 15 or float(r["w1snr"] or -1) < 20:
        return "catalog brightness or S/N"
    if any(
        separation(*pos(r), pos(q)) < 8
        for q in cat
        if q["designation"] != r["designation"]
    ):
        return "neighbor within 8 arcsec"
    if any(separation(*pos(r), xy) < 20 for xy in anchors):
        return "near a ledger anchor"
    return None


def matched(rows, cat):
    # Sorted declination windows avoid an all-pairs angular match.
    from bisect import bisect_left, bisect_right

    ordered = sorted(rows, key=lambda r: float(r["dec"]))
    decs = [float(r["dec"]) for r in ordered]
    for r in cat:
        xy = pos(r)
        window = ordered[
            bisect_left(decs, xy[1] - 2.5 / 3600) : bisect_right(
                decs, xy[1] + 2.5 / 3600
            )
        ]
        yield r, [q for q in window if separation(*pos(q), xy) <= 2.5]


def measure(name, info, anchors, root=HERE):
    cat = table(name, info["center"], "catalog", root=root)
    obs = table(name, info["center"], "visits", root=root)
    reasons = Counter()
    retained = []
    for r in cat:
        why = reason(r, cat, anchors)
        if why:
            reasons[why] += 1
        else:
            retained.append(r)
    sources = []
    for r, rows in matched(obs, retained):
        v = visits(rows)
        result = score(v)
        flagged = any(c in "6789" for c in r["var_flg"][:2])
        sources.append(
            dict(
                name=r["designation"],
                field=name,
                ra=float(r["ra"]),
                dec=float(r["dec"]),
                w1=float(r["w1mpro"]),
                flag=r["var_flg"],
                already_flagged=flagged,
                matches=len(rows),
                **result,
            )
        )
    return dict(
        **info,
        catalog=len(cat),
        observations=len(obs),
        excluded=reasons,
        sources=sources,
    )


def run(pointings=None, root=HERE):
    calibration = calibrate()
    if not calibration["gate"]:
        raise ValueError("Calibration failed")
    anchors = [pos(r) for y in (2024, 2025) for r in ledger(y)]
    pointings = fields() if pointings is None else pointings
    data = {k: measure(k, v, anchors, root) for k, v in pointings.items()}
    sources = [r for v in data.values() for r in v["sources"]]
    if len({r["name"] for r in sources}) != len(sources):
        raise ValueError("Duplicate designation across fields")
    ranked = sorted(
        (r for r in sources if r["visits"] >= 10 and not r["already_flagged"]),
        key=lambda r: (-r["selection_mag"], r["name"]),
    )
    passed = [r for r in ranked if r["passed"]]
    summary = dict(
        fields=len(data),
        catalog=sum(v["catalog"] for v in data.values()),
        observations=sum(v["observations"] for v in data.values()),
        retained=len(sources),
        sufficient=sum(r["visits"] >= 10 for r in sources),
        eligible=len(ranked),
        selected=sum(r["selection_mag"] >= 0.25 for r in ranked),
        passed=len(passed),
    )
    return dict(
        summary=summary,
        calibration=calibration,
        admitted=[r["name"] for r in passed],
        ranking=[r["name"] for r in ranked],
        fields=data,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results.json")
    p.add_argument("--controls", action="store_true")
    a = p.parse_args()
    if a.controls:
        print(json.dumps(calibrate(), indent=2))
    else:
        result = run()
        pilot.json_write(a.out, result)
        print(result["summary"], result["admitted"])
