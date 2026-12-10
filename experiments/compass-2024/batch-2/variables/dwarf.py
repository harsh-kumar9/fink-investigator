"""Replay the frozen previous cohort's dwarf-nova duration and lag rules."""

import argparse
from datetime import date
import json
from pathlib import Path
import numpy as np

from measure import HERE, load, pilot, previous
from archives import DWARF, sky
from duration import states, classify, external
from cadence import lag, LAGS


def catalog_forecast(full, anchor):
    selected = json.loads((HERE / "results.json").read_text())[DWARF]["clocks"]
    periods = {
        "chen_r": 24.0599,
        "chen_g": 0.96,
        "chen_g_daily_alias": 1 / (1 / 0.96 - 1),
        "chen_r_daily_alias": 1 / (1 / 24.0599 + 1),
        "blind": selected["early_red"]["period_days"],
        "blind_daily_alias": selected["sidereal_day_minus"]["period_days"],
    }
    out = {}
    for b, v in full.items():
        tr = [d for d in v if d.year < 2020]
        later = [d for d in v if 2020 <= d.year < 2024]
        post = [d for d in v if d > anchor]
        t, y = np.array([v[d] for d in tr]).T
        obs = np.array([r[0] for r in v.values()])
        drift = (1 / periods["chen_g"] - 1 / periods["chen_r"]) * (obs - obs[0])
        tests = {}
        for k, p in periods.items():
            _, coef = previous.fit(t - t[0], y, 1 / p)
            tests[k] = {
                "period_days": p,
                "later": previous.score(later, v, 1 / p, coef, np.mean(y), t[0]),
                "post_anchor": previous.score(post, v, 1 / p, coef, np.mean(y), t[0]),
            }
        out[b] = {
            "training_dates": len(tr),
            "all_dates_phase_difference_resultant": round(
                float(abs(np.mean(np.exp(2j * np.pi * drift)))), 5
            ),
            "scores": tests,
        }
    return out


def run():
    case, pre, full = load(DWARF)
    anchor = date.fromisoformat(case["date"])
    levels = {
        b: float(np.quantile([v for _, v in rr.values()], 0.8)) for b, rr in pre.items()
    }
    _, _, skycurve = sky(case, False)
    skycurve = {d: f for d, f in skycurve.items() if date(2019, 1, 1) <= d <= anchor}
    flux = {
        b: {d: 3631000 * 10 ** (-0.4 * m) for d, (t, m) in rr.items()}
        for b, rr in pre.items()
    }
    flux["asas"] = skycurve
    out = {
        "faint_q80": levels,
        "lag_windows_days": LAGS,
        "lags": {k: lag(v) for k, v in flux.items()},
        "durations": {},
    }
    out["chen_forecast"] = catalog_forecast(full, anchor)
    windows = [(10, 14), (22, 26), (34, 38)]
    out["chen_windows_days"] = windows
    out["chen_lags"] = {k: lag(v, windows) for k, v in flux.items()}
    for name, cut, gap in [
        ("primary", 1.5, 5),
        ("shallow", 1.25, 5),
        ("deep", 1.75, 5),
        ("tight_gap", 1.5, 4),
    ]:
        gr = classify(states(pre, levels, cut), gap)
        picks = [g for g in gr if g["kind"] != "unresolved"]
        out["durations"][name] = {
            "short": sum(v["kind"] == "short" for v in gr),
            "long": sum(v["kind"] == "long" for v in gr),
            "all_groups": len(gr),
            "selected": picks,
        }
        if name == "primary":
            for g in picks:
                a = external(g, {d: {"flux": f} for d, f in skycurve.items()})
                g["external"] = a
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "dwarf.json")
    pilot.json_write(p.parse_args().out, run())
