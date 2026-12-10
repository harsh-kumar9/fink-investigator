"""Evaluate attention proxies only after the ranking is fixed."""

import argparse
import json
from pathlib import Path
from attention import catalogs, lookup, ROTSE, SERVICES
from archive import HERE, pilot
from search import pos


def run():
    result = json.loads((HERE / "results.json").read_text())
    catalog = {k: catalogs(k) for k in SERVICES}
    result = summarize(result, catalog)
    result["rotse"] = {k: lookup(rows, ROTSE) for k, rows in catalog.items()}
    return result


def summarize(result, catalog):
    sources = {r["name"]: r for v in result["fields"].values() for r in v["sources"]}
    matches = {}
    for name in result["ranking"]:
        r = sources[name]
        matches[name] = {k: lookup(rows, pos(r)) for k, rows in catalog.items()}
    return dict(
        radius_arcsec=5,
        catalog_neighbors={
            k: sum(bool(v[k]) for v in matches.values()) for k in catalog
        },
        neither=sum(not any(v.values()) for v in matches.values()),
        neither_selection=sum(
            not any(v.values()) and sources[name]["selection_mag"] >= 0.25
            for name, v in matches.items()
        ),
        neither_admitted=sum(not any(matches[k].values()) for k in result["admitted"]),
        matches=matches,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "attention.json")
    pilot.json_write(p.parse_args().out, run())
