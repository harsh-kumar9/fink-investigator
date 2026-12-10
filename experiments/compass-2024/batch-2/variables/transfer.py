"""Use the early red training mask to predict separate deep-eclipse nights."""

import argparse
from datetime import date
import json
from pathlib import Path

from astropy import constants as const, units as u
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
import numpy as np

from measure import HERE, load, pilot
from eclipse import BINARY, phot, wrap


def bjd_from_hjd(hjd, case):
    # This small correction assumes that the survey's heliocentric dates use UTC.
    t = Time(hjd, format="jd", scale="utc")
    unit = SkyCoord(case["ra"], case["dec"], unit="deg").cartesian.xyz.value
    projected = unit @ get_body_barycentric("sun", t).xyz
    return t.tdb.jd + (projected / const.c).to_value(u.day)


def score(deep, offset, half_width):
    inside = abs(offset) <= half_width
    return {
        "n": len(inside),
        "observed_deep": int(deep.sum()),
        "hits": int((inside & deep).sum()),
        "false_positives": int((inside & ~deep).sum()),
        "missed": int((~inside & deep).sum()),
        "median_distance_to_minimum_hours": (
            round(float(np.median(abs(offset[deep])) * 24), 5) if deep.any() else None
        ),
    }


def run():
    case, pre, full = load(BINARY)
    anchor = date.fromisoformat(case["date"])
    cutoff = date.fromisoformat(
        json.loads((HERE / "results.json").read_text())[BINARY]["training_through"]
    )
    timing = json.loads((HERE / "timing.json").read_text())
    eph = timing["ephemeris"]
    epoch = eph["cycle_zero_bjd_tdb"]
    half_width = (
        eph["extraction_and_crossing_checks"]["raw_3x3"]["0.5"]["width_hours_median"]
        / 48
    )
    periods = {key: row["period"] for key, row in timing["heldout_ztf"].items()}
    periods.update(
        {
            "absolute_tess_hjd": eph["period_days"],
            "absolute_tess_bjd": eph["period_days"],
        }
    )
    out = {
        "half_width_hours": half_width * 24,
        "training_through": str(cutoff),
        "thresholds": {},
    }
    red_train = [d for d in pre["r"] if d <= cutoff]
    rt, ry = phot(pre["r"], red_train)
    for fraction in (0.7, 0.65, 0.6):
        unique = set()
        cycles = set()
        deep_days = set()
        deep_cycles = set()
        deep_t = rt[ry <= fraction * np.quantile(ry, 0.85)]
        if not len(deep_t):
            raise ValueError("No deep training visits")
        centers = {}
        for name, period in periods.items():
            centers[name] = (
                epoch
                if name.startswith("absolute")
                else epoch
                + period
                * np.angle(np.mean(np.exp(2j * np.pi * ((deep_t - epoch) / period))))
                / (2 * np.pi)
            )
        level = {
            "red_calibration_n": len(deep_t),
            "centers": {k: round(float(v), 7) for k, v in centers.items()},
            "tests": {},
        }
        for b in "rg":
            series = full[b]
            _, train = phot(series, [d for d in series if d <= cutoff])
            for label, dates in [
                ("later", [d for d in series if cutoff < d <= anchor]),
                ("post_anchor", [d for d in series if d > anchor]),
            ]:
                t, y = phot(series, dates)
                bjd = bjd_from_hjd(t, case)
                deep = y <= fraction * np.quantile(train, 0.85)
                for d, tx, is_deep in zip(dates, bjd, deep):
                    unique.add(d)
                    c = int(round((tx - epoch) / eph["period_days"]))
                    cycles.add(c)
                    if is_deep:
                        deep_days.add(d)
                        deep_cycles.add(c)
                z = {}
                for key, p in periods.items():
                    tx = bjd if key == "absolute_tess_bjd" else t
                    z[key] = score(deep, wrap((tx - centers[key]) / p) * p, half_width)
                level["tests"][b + "_" + label] = z
        level["unique_calendar_days"] = len(unique)
        level["unique_deep_dates"] = len(deep_days)
        level["deep_cycle_count"] = len(deep_cycles)
        level["sampled_cycles"] = len(cycles)
        out["thresholds"][str(fraction)] = level
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "transfer.json")
    pilot.json_write(p.parse_args().out, run())
