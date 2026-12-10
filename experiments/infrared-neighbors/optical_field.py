"""Keep optical detectors separate and compare an isolated star on the same exposures."""

import argparse
from pathlib import Path
from statistics import median
from urllib.parse import urlencode
from archive import HERE, pilot, separation
from compass_direct import capture, SERVICE, nightly
from search import pos
from optical import target

FOLDER = HERE / "optical"


def catalog(fetch):
    ra, dec = pos(target())
    cols = "oid,ra,dec,field,ccdid,qid,fid,nobs,meanmag"
    sql = f"SELECT TOP 5000 {cols} FROM ztf_objects_dr24 WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.05))=1 AND fid IN (1,2)"
    url = (
        pilot.IRSA
        + "?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql))
    )
    rows = capture(FOLDER, "field", url, set(cols.split(",")), fetch)
    if len(rows) >= 5000:
        raise ValueError("Field truncated")
    return rows


def groups(rows):
    center = pos(target())
    result = {}
    for field in ("392", "393"):
        for fid, b in enumerate("gr", 1):
            stars = [r for r in rows if r["field"] == field and r["fid"] == str(fid)]
            (source,) = [r for r in stars if separation(*pos(r), center) <= 1.5]
            same = [
                r
                for r in stars
                if r["ccdid"] == source["ccdid"] and r["qid"] == source["qid"]
            ]
            controls = [
                r
                for r in same
                if 15.5 <= float(r["meanmag"] or 0) <= 18
                and int(r["nobs"]) >= 0.8 * int(source["nobs"])
                and 12 < separation(*pos(r), center) < 155
                and all(separation(*pos(q), pos(r)) >= 6 for q in same if q != r)
            ]
            nearest = min(
                controls, key=lambda r: (separation(*pos(r), center), r["oid"])
            )
            result[field + b] = [source, nearest]
    return result


def photometry(key, pair, fetch):
    ids = [r["oid"] for r in pair]
    url = (
        SERVICE
        + "?"
        + urlencode(
            [("ID", oid) for oid in ids]
            + [
                ("COLLECTION", "ztf_dr24"),
                ("FORMAT", "csv"),
                ("BAD_CATFLAGS_MASK", 65535),
            ]
        )
    )
    rows = capture(
        FOLDER,
        key,
        url,
        {"oid", "filtercode", "expid", "mjd", "mag", "magerr", "catflags"},
        fetch,
    )
    if any(r["oid"] not in ids or r["filtercode"] != "z" + key[-1] for r in rows):
        raise ValueError("Unmatched optical rows")
    return rows


def contrast(nights):
    early = {d: m for d, m in nights.items() if 2018 <= d.year <= 2020}
    late = {d: m for d, m in nights.items() if 2022 <= d.year <= 2024}
    change = (
        median(late.values()) - median(early.values())
        if min(len(early), len(late)) >= 10
        else None
    )
    common = sorted({d.month for d in early} & {d.month for d in late})
    months = [
        median(m for d, m in late.items() if d.month == n)
        - median(m for d, m in early.items() if d.month == n)
        for n in common
    ]
    return dict(
        early_dates=len(early),
        late_dates=len(late),
        change=change,
        common_months=common,
        monthly_changes=months,
        median_month_change=median(months) if months and change is not None else None,
    )


def run(fetch=False, only=None):
    result = {}
    for key, pair in groups(catalog(fetch)).items():
        if only and key != only:
            continue
        rows = photometry(key, pair, fetch)
        per_star = [
            [
                q
                for q in rows
                if q["oid"] == s["oid"]
                and int(q["catflags"]) == 0
                and 0 < float(q["magerr"]) <= 0.2
            ]
            for s in pair
        ]
        common = set.intersection(*[{q["expid"] for q in rr} for rr in per_star])
        t, c = [
            nightly([q for q in rr if q["expid"] in common], key[-1], 2500000)[0]
            for rr in per_star
        ]
        if t.keys() != c.keys():
            raise ValueError("Unmatched UTC dates")
        result[key] = dict(
            pair=pair,
            exposures=len(common),
            target=contrast(t),
            control=contrast(c),
            relative=contrast({d: t[d] - c[d] for d in t}),
            nights={str(d): [t[d], c[d]] for d in sorted(t)},
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "optical-field.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
