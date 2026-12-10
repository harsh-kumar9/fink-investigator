"""Time secondary minima between two observed primary eclipses in the same sector."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from timing import P, crossings
from measure import HERE, load, pilot
from archives import BINARY, SRC
from eclipse import tess_curve
from tess_data import sectors


def summarize(pairs):
    used = [p for p in pairs if "delay_minutes" in p]
    if not used:
        return {"n": 0, "pairs": pairs}
    by = defaultdict(list)
    for r in used:
        by[r["sector"]].append(r["delay_minutes"])
    keys = sorted(by)
    rng = np.random.default_rng(20240301)
    medians = []
    for group in rng.choice(keys, size=(2500, len(keys)), replace=True):
        medians.append(np.median([v for s in group for v in by[s]]))
    obs = np.array([v["delay_minutes"] for v in used])
    return {
        "n": len(used),
        "sectors_used": keys,
        "median_phase": round(
            float(np.median([p["secondary_phase"] for p in used])), 7
        ),
        "median_delay_minutes": round(float(np.median(obs)), 4),
        "range_minutes": list(np.round([min(obs), max(obs)], 4)),
        "median_abs_deviation_minutes": round(
            float(np.median(abs(obs - np.median(obs)))), 4
        ),
        "sector_bootstrap_median_p025_p975_minutes": list(
            np.round(np.quantile(medians, [0.025, 0.975]), 4)
        ),
        "per_sector_median_minutes": {
            str(k): round(float(np.median(by[k])), 4) for k in keys
        },
        "pairs": pairs,
    }


def run():
    case, _, _ = load(BINARY)
    opts = sectors(case, False, SRC)
    data = json.loads((HERE / "timing.json").read_text())["ephemeris"]["events"]
    samples = defaultdict(list)
    for sector in sorted({r["sector"] for r in data}):
        m, t, raw, corr = tess_curve(case, sector, *opts[sector])
        x, y = np.round(m["target_xy"]).astype(int)
        streams = {
            "raw_3x3": raw[:, 3:6, 3:6].sum(axis=(1, 2)),
            "raw_1x1": raw[:, y, x],
            "corrected_3x3": corr[:, 3:6, 3:6].sum(axis=(1, 2)),
        }
        entries = [r for r in data if r["sector"] == sector]
        for a, b in zip(entries, entries[1:]):
            if b["cycle"] != a["cycle"] + 1:
                continue
            for key, flux in streams.items():
                for lev in ("0.35", "0.5", "0.65"):
                    q = {"sector": sector, "starting_cycle": a["cycle"]}
                    samples[key, lev].append(q)
                    if a[key][lev] is None or b[key][lev] is None:
                        q["status"] = "incomplete primary pair"
                        continue
                    left = a[key][lev]["bjd_tdb"]
                    right = b[key][lev]["bjd_tdb"]
                    middle = (left + right) / 2
                    subset = abs(t - middle) <= 0.16 * P
                    sec = (
                        crossings(t[subset], flux[subset], middle, float(lev))
                        if subset.sum() >= 12
                        else None
                    )
                    if not sec:
                        q["status"] = (
                            "insufficient secondary coverage, contrast or crossings"
                        )
                        continue
                    tick = sec["bjd_tdb"]
                    q.update(
                        {
                            "status": "measured",
                            "left_bjd": left,
                            "right_bjd": right,
                            "secondary": sec,
                            "delay_minutes": round((tick - middle) * 1440, 5),
                            "secondary_phase": round((tick - left) / (right - left), 8),
                        }
                    )
    return {
        f"{key}_{level}": summarize(pairs) for (key, level), pairs in samples.items()
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "secondary.json")
    pilot.json_write(p.parse_args().out, run())
