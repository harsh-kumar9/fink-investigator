"""Measure the three z/y dates in matched fixed-position images of MGAB-V562 and field stars."""

import argparse
import csv
import gzip
import importlib.util
import json
import math
from collections import defaultdict
from statistics import median
import sys
import io
from urllib.parse import urlencode

from historical import HERE, prior, ps1

sys.modules["ps1"] = ps1
spec = importlib.util.spec_from_file_location("early", prior.with_name("early_state.py"))
early = importlib.util.module_from_spec(spec)
spec.loader.exec_module(early)
early.NAME, early.DAY = "MGAB-V562", 56498


def field_query(table, key, params, columns, fetch):
    # Keep the original 90 arcsec and resolve the local crowded 1000-row response with a larger page.
    params = {**params, "nDetections.gte": 3, "columns": "[" + ",".join(columns) + "]", "pagesize": 5000}
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?" + urlencode(params)
    reader = csv.DictReader(io.StringIO(ps1.archive.source(key + "-complete.csv", url, fetch).decode()))
    rows = list(reader)
    if reader.fieldnames != columns or len(rows) >= 5000 or any(int(r["nDetections"]) < 3 for r in rows):
        raise ValueError("Incomplete field control cone")
    return rows


early.fetch_table = field_query


def run(fetch):
    data = early.run(fetch)
    rows = list(csv.DictReader(gzip.open(HERE / "field-forced.csv.gz", "rt")))
    out = {}
    for band, fid in [("z", "4"), ("y", "5")]:
        warps = {r["forcedwarpid"] for r in rows if r["objid"] == data["target"]
                 and r["filterid"] == fid and float(r["fpsfqfperfect"]) >= 0.85}
        visits = defaultdict(lambda: defaultdict(list))
        for r in rows:
            t = float(r["obstime"])
            flux, err = float(r["fpsfflux"]), float(r["fpsffluxerr"])
            if (int(t) in [56146, 56498, 56585] and r["forcedwarpid"] in warps and r["filterid"] == fid
                    and err > 0 and flux / err >= 5 and float(r["fpsfqfperfect"]) >= 0.85):
                visits[r["objid"]][t].append(-2.5 * math.log10(flux / 3631))
        bystar = {}
        for obj, obs in visits.items():
            nights = defaultdict(list)
            for t, mags in obs.items():
                nights[int(t)].append(median(mags))
            if 56498 in nights and len(nights) > 1:
                mags = {d: median(v) for d, v in nights.items()}
                bystar[obj] = {"night_mags": {d: round(m, 4) for d, m in sorted(mags.items())},
                               "bright_minus_faint_mag": {d: round(mags[d] - mags[56498], 4)
                                                          for d in [56146, 56585] if d in mags}}
        out[band] = bystar
    return {"target": data["target"], "selected_controls": data["selected_controls"],
            "source_exposures": data["source_exposures"], "three_dates": out}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    print(json.dumps(run(p.parse_args().fetch), indent=2))
