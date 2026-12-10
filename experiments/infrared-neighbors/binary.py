"""Check WISE eclipse depths with an optical clock fixed before opening the scan series."""

from collections import defaultdict
import json
from statistics import median
from urllib.parse import urlencode
import argparse
from pathlib import Path
from archive import HERE, fields, pilot, table, separation
from search import matched, quality, pos
from compass_direct import capture

NAME = "ZTF18aaaxsnp"


def run(fetch=False):
    center = fields()[NAME]["center"]
    ephemeris = json.loads(
        (HERE.parent / "compass-2024/batch-2/variables/timing.json").read_text()
    )["ephemeris"]
    period = ephemeris["period_days"]
    zero = ephemeris["cycle_zero_bjd_tdb"]
    cols = (
        "designation,ra,dec,vartype,period1,period2,suspect_period,period_significance"
    )
    sql = f"SELECT TOP 10 {cols} FROM varwiseext WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{center[0]},{center[1]},0.0014))=1"
    url = (
        pilot.IRSA
        + "?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql))
    )
    (var,) = capture(HERE / "catalogs", "binary", url, set(cols.split(",")), fetch)
    if separation(*pos(var), center) > 1:
        raise ValueError("Wrong binary")
    cat = table(NAME, center, "catalog")
    (source,) = [r for r in cat if float(r["dist"]) < 1]
    ((_, rows),) = matched(table(NAME, center, "visits"), [source])
    out = dict(ephemeris=[zero, period], varwise=var, source=source)
    for b in (1, 2):
        groups = defaultdict(list)
        for r in rows:
            if quality(r, b):
                groups[r["scan_id"]].append((float(r["mjd"]), float(r[f"w{b}mpro"])))
        scans = sorted(
            (median(t for t, m in v), median(m for t, m in v)) for v in groups.values()
        )
        series = []
        for dt in (0, -0.007, 0.007):
            for width in (0.02, 0.01, 0.03):
                item = {"offset_days": dt, "half_width": width}
                grouped = defaultdict(list)
                for t, m in scans:
                    cycle = (t + 2400000.5 + dt - zero) / period
                    d = abs(cycle - round(cycle))
                    group = (
                        "primary"
                        if d <= width
                        else (
                            "secondary"
                            if d >= 0.5 - width
                            else "outside" if 0.12 < d < 0.38 else None
                        )
                    )
                    if group:
                        grouped[group].append(
                            (round(cycle - (0.5 if group == "secondary" else 0)), m)
                        )
                for group in ("primary", "secondary", "outside"):
                    v = grouped[group]
                    by_orbit = defaultdict(list)
                    for n, m in v:
                        by_orbit[n].append(m)
                    item[group] = dict(
                        scans=len(v),
                        orbits=len(by_orbit),
                        median_mag=median(m for _, m in v) if v else None,
                        orbit_median=(
                            median(median(x) for x in by_orbit.values()) if v else None
                        ),
                    )
                series.append(item)
        out[f"W{b}"] = dict(scans=scans, comparisons=series)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", default=HERE / "binary.json", type=Path)
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
