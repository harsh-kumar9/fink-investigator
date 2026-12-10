"""Look for previous identifications independently of the light-curve scores."""

import argparse
from urllib.parse import urlencode
from archive import HERE, fields, pilot, separation
from compass_direct import capture

SERVICES = {
    "simbad": (pilot.SIMBAD, "basic", "main_id,otype,ra,dec,pmra,pmdec,nbref"),
    "varwise": (
        pilot.IRSA,
        "varwiseext",
        "designation,ra,dec,vartype,confidence,variability_snr,period1,w1_amp,n_obs",
    ),
}
ROTSE = (152.3839616, -2.0318335)


def catalogs(kind, fetch=False, centers=None, root=HERE):
    service, table, cols = SERVICES[kind]
    if centers is None:
        centers = [v["center"] for v in fields().values()] + [ROTSE]
    data = []
    step = 1 if kind == "varwise" else 5
    for start in range(0, len(centers), step):
        group = centers[start : start + step]
        cones = [
            f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.05))=1"
            for ra, dec in group
        ]
        sql = f"SELECT TOP 5000 {cols} FROM {table} WHERE " + " OR ".join(cones)
        url = (
            service
            + "?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql))
        )
        rows = capture(
            root / "catalogs",
            f"{kind}-{start}",
            url,
            set(cols.split(",")),
            fetch,
        )
        if len(rows) >= 5000 or any(
            min(separation(float(r["ra"]), float(r["dec"]), c) for c in group) > 180.01
            for r in rows
        ):
            raise ValueError("Check catalog cone or row limit")
        data.extend(rows)
    return data


def lookup(rows, center, radius=5):
    matches = []
    for row in rows:
        d = separation(float(row["ra"]), float(row["dec"]), center)
        if d <= radius:
            matches.append(dict(**row, arcsec=round(d, 3)))
    return sorted(matches, key=lambda r: r["arcsec"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--kind", choices=list(SERVICES))
    a = p.parse_args()
    for service in [a.kind] if a.kind else SERVICES:
        data = catalogs(service, a.fetch)
        print(service, len(data), "ROTSE", lookup(data, ROTSE))
