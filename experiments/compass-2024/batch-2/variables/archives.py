"""Retrieve TESS pixels for the binary and forced ASAS-SN flux at both positions."""

import argparse
from collections import defaultdict
from datetime import date
import math
from pathlib import Path
from statistics import median
import numpy as np

from measure import HERE, NAMES, load, pilot
from asas import obtain
from tess_data import cube, sectors

SRC = HERE / "sources"
BINARY = NAMES[0]
DWARF = NAMES[1]


def sky(case, fetch):
    cone, rows = obtain(
        fetch,
        None,
        ra=case["ra"],
        dec=case["dec"],
        sources=SRC,
        stem=case["id"] + "-asas",
    )
    if not rows:
        return cone, [], {}
    oid = min(cone, key=lambda v: v["separation_arcsec"])["asas_sn_id"]
    good = [
        v
        for v in rows
        if v["asas_sn_id"] == oid
        and v["quality"] == "G"
        and all(math.isfinite(v[k]) for k in ("jd", "flux", "flux_err"))
        and v["flux_err"] > 0
    ]
    nightly = defaultdict(list)
    for r in good:
        nightly[pilot.day_of(r["jd"])].append(r["flux"])
    return cone, good, {d: median(v) for d, v in nightly.items()}


def run(fetch):
    SRC.mkdir(exist_ok=True)
    out = {}
    for name in NAMES:
        case, _, _ = load(name)
        cone, rows, dd = sky(case, fetch)
        out[name] = {
            "asas_cone": cone,
            "asas_observations": len(rows),
            "asas_nights": len(dd),
            "asas_first": str(min(dd)) if dd else None,
            "asas_last": str(max(dd)) if dd else None,
        }
        if name == BINARY:
            options = sectors(case, fetch, SRC)
            # Sector 82 started in August 2024, after the frozen July cutoff.
            chosen = sorted(s for s in options if s <= 81)[:6]
            info = []
            for s in chosen:
                m, t, px = cube(case, s, *options[s], fetch, SRC)
                info.append(
                    {
                        "sector": s,
                        "n": len(t),
                        "start": str(pilot.day_of(t[0])),
                        "end": str(pilot.day_of(t[-1])),
                        "xy": m["target_xy"],
                        "cadence_minutes": round(
                            float(np.median(np.diff(t)) * 1440), 3
                        ),
                    }
                )
            out[name].update({"all_tess_sectors": sorted(options), "tess": info})
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "archives.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
