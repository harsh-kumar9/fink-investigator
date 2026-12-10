"""Apply the previously frozen Pan-STARRS checks to the 2024 dwarf nova."""

import argparse
import importlib.util
import json
import math
import csv
import gzip
from collections import defaultdict
from statistics import median

from priors import HERE, STARS

prior = HERE.parents[2] / "compass-2025/batch-5/catalog/ps1.py"
spec = importlib.util.spec_from_file_location("ps1", prior)
ps1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ps1)


def historical(fetch):
    result = ps1.run(fetch)
    for name, info in result.items():
        (obj,) = info["measurements"]
        groups = defaultdict(lambda: defaultdict(list))
        for r in csv.DictReader(gzip.open(HERE / (obj + ".csv.gz"), "rt")):
            t, f, err, q = (float(r[k]) for k in ["obsTime", "psfFlux", "psfFluxErr", "psfQfPerfect"])
            a, d = STARS[name][:2]
            flag = int(r["infoFlag"])
            sep = math.hypot(*ps1.archive.pilot.offsets(float(r["ra"]), float(r["dec"]), a, d))
            if (err > 0 and f / err >= 10 and q >= 0.9 and sep <= 1.2 and
                    not flag & (0x8 | 0x80 | 0x100 | 0x400 | 0x800 | 0x1000 | 0x400000)):
                groups[int(t)]["grizy"[int(r["filterID"]) - 1]].append(-2.5 * math.log10(f / 3631))
        dates = {d: {b: median(obs) for b, obs in bands.items()} for d, bands in groups.items()}
        out = []
        for d, bands in sorted(dates.items()):
            if len(bands) < 2:
                continue
            diffs = {}
            for b, m in bands.items():
                others = [vals[b] for day, vals in dates.items() if day != d and b in vals]
                if len(others) >= 3:
                    diffs[b] = round(m - median(others), 4)
            out.append({"mjd": d, "difference_from_other_nights_mag": diffs,
                        "passes": sum(value <= -1.5 for value in diffs.values()) >= 2})
        info["strict_single_night_test"] = out
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    print(json.dumps(historical(p.parse_args().fetch), indent=2))
