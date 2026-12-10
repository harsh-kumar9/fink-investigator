"""Test the fixed six-sector eclipse solutions on three later TESS pointings."""

import argparse
from pathlib import Path
import json
from statistics import mean, median
import numpy as np

from timing import BINARY, HERE, SRC, load, pilot, sectors, events
from tess_data import cube


def run(fetch):
    case, _, _ = load(BINARY)
    ephem = json.loads((HERE / "timing.json").read_text())["ephemeris"]
    options = sectors(case, False, SRC)
    extra = sorted(s for s in options if 61 < s < 1000)
    if extra != [71, 72, 88]:
        raise ValueError("New sector inventory")
    for s in extra:
        cube(case, s, *options[s], fetch, SRC)
    rows = events(case, [{"sector": s} for s in extra])
    train = [r for r in ephem["events"] if r["raw_3x3"]["0.5"]]
    if len(train) != 18:
        raise ValueError("Changed training sample")
    p = ephem["period_days"]
    periods = {
        "tess": p,
        "gaia": 1 / 0.1432461424296018,
        "css": 6.980520,
        "asas": 6.9802,
    }
    models = {}
    for key, period in periods.items():
        zero = (
            ephem["cycle_zero_bjd_tdb"]
            if key == "tess"
            else mean(
                r["raw_3x3"]["0.5"]["bjd_tdb"] - r["cycle"] * period for r in train
            )
        )
        estimates = {}
        for mode in ["raw_3x3", "raw_1x1", "corrected_3x3"]:
            for level in ["0.35", "0.5", "0.65"]:
                data = [r for r in rows if r[mode][level] is not None]
                if not data:
                    continue
                offsets = [
                    (r[mode][level]["bjd_tdb"] - (zero + r["cycle"] * period)) * 1440
                    for r in data
                ]
                estimates[mode + "_" + level] = dict(
                    n=len(data),
                    median=median(offsets),
                    median_abs=median(map(abs, offsets)),
                    rms=float(np.sqrt(np.mean(np.square(offsets)))),
                    sector_offsets={
                        str(s): [dt for r, dt in zip(data, offsets) if r["sector"] == s]
                        for s in extra
                    },
                )
        models[key] = dict(period=period, zero=zero, scores=estimates)
    return dict(held_out=extra, events=rows, models=models)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "later.json")
    args = p.parse_args()
    pilot.json_write(args.out, run(args.fetch))
