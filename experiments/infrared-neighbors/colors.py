"""Assess color changes on matched dates and test sensitivity to optical centering."""

import argparse
from collections import defaultdict
from datetime import date
from pathlib import Path
from statistics import median
import json
import math

from archive import HERE, pilot, table, fields
from followup import relaxed, windows
from optical import target
from optical_field import catalog, groups, photometry
from search import matched, pos


def contrast(series):
    years = defaultdict(list)
    for d, y in series.items():
        years[d.year].append(y)
    early = [v for d, v in series.items() if 2018 <= d.year <= 2020]
    late = [v for d, v in series.items() if 2022 <= d.year <= 2024]
    drop_year = {}
    for year in (2018, 2019, 2020, 2022, 2023, 2024):
        e = [v for d, v in series.items() if 2018 <= d.year <= 2020 and d.year != year]
        l = [v for d, v in series.items() if 2022 <= d.year <= 2024 and d.year != year]
        if e and l:
            drop_year[str(year)] = median(l) - median(e)
    return dict(
        omit_year=drop_year,
        n_early=len(early),
        n_late=len(late),
        early=median(early) if early else None,
        late=median(late) if late else None,
        delta=median(late) - median(early) if early and late else None,
        annual={
            str(y): dict(n=len(v), median=median(v)) for y, v in sorted(years.items())
        },
    )


def infrared():
    item = target()
    name = item["field"]
    data = table(name, fields()[name]["center"], "visits")
    cat = json.loads((HERE / "results.json").read_text())["fields"][name]["sources"]
    win = windows(data)
    out = {}
    for star, rows in matched(data, cat):
        w1, w2 = relaxed(rows, 1), relaxed(rows, 2)
        colors = {}
        for v in win:
            common = [k for t, k in v if k in w1 and k in w2]
            if len(common) >= 3:
                d = pilot.day_of(median(t for t, _ in v) + 2400000.5)
                colors[d] = median(w1[k][1] - w2[k][1] for k in common)
        out[star["name"]] = contrast(colors)
    return out


def optical():
    out = {}
    data = json.loads((HERE / "optical-field.json").read_text())
    for field in ["392", "393"]:
        g, r = [data[field + b]["nights"] for b in "gr"]
        dates = sorted(g.keys() & r.keys())
        out[field] = {}
        for i, name in enumerate(["target", "star", "relative"]):

            def mag(v):
                return v[i] if i < 2 else v[0] - v[1]

            out[field][name] = contrast(
                {date.fromisoformat(d): mag(g[d]) - mag(r[d]) for d in dates}
            )
    return out


def centroids():
    center = pos(target())
    # PS1 DR1 objID 92523404010045945, the nearer of two 4-detection centroids.
    dx, dy = pilot.offsets(340.401032580, -12.895335870, *center)
    dist = math.hypot(dx, dy)
    out = {}
    for key, pair in groups(catalog(False)).items():
        rows = photometry(key, pair, False)
        for threshold in [0.2, 0.1] if key.endswith("r") else [0.2]:
            sets = [
                {
                    r["expid"]: r
                    for r in rows
                    if r["oid"] == q["oid"]
                    and int(r["catflags"]) == 0
                    and 0 < float(r["magerr"]) <= threshold
                }
                for q in pair
            ]
            by = defaultdict(list)
            for exp in sorted(sets[0].keys() & sets[1].keys()):
                t, c = [s[exp] for s in sets]
                day = pilot.day_of(float(t["mjd"]) + 2400000.5)
                x, y = pilot.offsets(*pos(t), *center)
                u, v = pilot.offsets(*pos(c), *pos(pair[1]))
                by[day].append(
                    (
                        float(t["mag"]) - float(c["mag"]),
                        (x * dx + y * dy) / dist,
                        ((x - u) * dx + (y - v) * dy) / dist,
                    )
                )
            out[f"{key}_{threshold}"] = {
                name: contrast(
                    {d: median(z[i] for z in points) for d, points in by.items()}
                )
                for i, name in enumerate(
                    ["relative_mag", "toward_ps1_arcsec", "differential_arcsec"]
                )
            }
    return out


def depth_check():
    # Restrict both filters to better-than-typical limiting magnitudes.
    high = {}
    for key, pair in groups(catalog(False)).items():
        cut = 21.15 if key.endswith("g") else 20.6
        rows = photometry(key, pair, False)
        stars = [
            {
                r["expid"]: r
                for r in rows
                if r["oid"] == q["oid"]
                and int(r["catflags"]) == 0
                and 0 < float(r["magerr"]) <= 0.2
                and float(r["limitmag"]) >= cut
            }
            for q in pair
        ]
        mags = defaultdict(list)
        for exp in sorted(stars[0].keys() & stars[1].keys()):
            t, c = [s[exp] for s in stars]
            d = pilot.day_of(float(t["mjd"]) + 2400000.5)
            mags[d].append(float(t["mag"]) - float(c["mag"]))
        high[key] = {d: median(v) for d, v in mags.items()}
    result = {k: contrast(v) for k, v in high.items()}
    for f in ("392", "393"):
        g, r = high[f + "g"], high[f + "r"]
        result[f + "color"] = contrast(
            {d: g[d] - r[d] for d in sorted(g.keys() & r.keys())}
        )
    return result


def run():
    return dict(
        g_minus_r=optical(),
        w1_minus_w2=infrared(),
        astrometry=centroids(),
        deep_frames=depth_check(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "colors.json")
    pilot.json_write(p.parse_args().out, run())
