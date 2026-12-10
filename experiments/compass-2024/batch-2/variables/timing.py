"""Time individual primary eclipses with symmetric crossings and test the ephemeris."""

import argparse
from datetime import date
import json, math
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter
from scipy.stats import spearmanr

from eclipse import P, ZERO, phot, wrap, tess_curve
from measure import HERE, load, pilot
from archives import BINARY, SRC
from tess_data import sectors

SEED = 0.765


def crossings(t, y, mid, level):
    # Fixed integer windows use the published period only to gather each event.
    off = (t - mid) / P
    l = (off >= -0.14) & (off <= -0.09)
    r = (off >= 0.09) & (off <= 0.14)
    floor = abs(off) <= 0.012
    if min(l.sum(), r.sum(), floor.sum()) < 2:
        return None
    x0, x1 = np.median(t[l]), np.median(t[r])
    f0, f1 = np.median(y[l]), np.median(y[r])
    continuum = f0 + (f1 - f0) * (t - x0) / (x1 - x0)
    if np.min(continuum) <= 0:
        return None
    v = y / continuum
    depth = 1 - np.median(v[floor])
    if depth < 0.1:
        return None
    cadence = np.median(np.diff(t))
    width = max(cadence, 10 / 1440)
    bins = np.floor((t - mid) / width).astype(int)
    xx = []
    flux = []
    for k in np.unique(bins):
        sel = bins == k
        xx.append(np.median(t[sel]))
        flux.append(np.median(v[sel]))
    xx = np.array(xx)
    flux = median_filter(np.array(flux), size=3, mode="nearest")
    cut = 1 - level * depth
    left = []
    right = []
    for j in range(len(xx) - 1):
        if xx[j + 1] - xx[j] > max(0.03, 2 * cadence + 1e-6) or flux[j] == flux[j + 1]:
            continue
        if (flux[j] - cut) * (flux[j + 1] - cut) > 0:
            continue
        cross = xx[j] + (xx[j + 1] - xx[j]) * (cut - flux[j]) / (flux[j + 1] - flux[j])
        if cross < mid and flux[j] > flux[j + 1]:
            left.append(cross)
        if cross > mid and flux[j] < flux[j + 1]:
            right.append(cross)
    if not (left and right):
        return None
    a, b = max(left), min(right)
    return {
        "bjd_tdb": round(float((a + b) / 2), 7),
        "duration_days": round(float(b - a), 7),
        "depth_fraction": round(float(depth), 7),
    }


def events(case, info=None):
    if info is None:
        info = json.loads((HERE / "archives.json").read_text())[BINARY]["tess"]
    opts = sectors(case, False, SRC)
    rows = []
    for v in info:
        s = v["sector"]
        m, t, raw, correct = tess_curve(case, s, *opts[s])
        x, y = np.round(m["target_xy"]).astype(int)
        signals = {
            "raw_3x3": raw[:, 3:6, 3:6].sum(axis=(1, 2)),
            "raw_1x1": raw[:, y, x],
            "corrected_3x3": correct[:, 3:6, 3:6].sum(axis=(1, 2)),
        }
        cycles = np.round((t - ZERO) / P - SEED).astype(int)
        for n in np.unique(cycles):
            mid = ZERO + (n + SEED) * P
            sel = abs(t - mid) <= 0.16 * P
            q = {
                "sector": s,
                "cycle": int(n),
                "covered_window_cadences": int(sel.sum()),
            }
            for key, flux in signals.items():
                q[key] = {
                    str(a): (
                        crossings(t[sel], flux[sel], mid, a)
                        if sel.sum() >= 12
                        else None
                    )
                    for a in (0.35, 0.5, 0.65)
                }
            rows.append(q)
    return rows


def linfit(n, t):
    return np.linalg.lstsq(np.column_stack([np.ones(len(n)), n]), t - ZERO, rcond=None)[
        0
    ]


def residual(n, t, z, p):
    err = (t - (ZERO + z + p * n)) * 1440
    return {
        "n": len(err),
        "median_abs_minutes": round(float(np.median(abs(err))), 4),
        "rms_minutes": round(float(np.sqrt(np.mean(err**2))), 4),
        "range_minutes": list(np.round([min(err), max(err)], 4)),
    }


def eph(rows):
    data = [r for r in rows if r["raw_3x3"]["0.5"]]
    n = np.array([r["cycle"] for r in data])
    t = np.array([r["raw_3x3"]["0.5"]["bjd_tdb"] for r in data])
    sec = np.array([r["sector"] for r in data])
    s = np.unique(sec)
    z, p = linfit(n, t)
    early = np.isin(sec, s[:2])
    zz, pp = linfit(n[early], t[early])
    rng = np.random.default_rng(20240301)
    draw = []
    for i in range(2500):
        a = rng.choice(s, size=len(s), replace=True)
        if len(set(a)) < 2:
            continue
        idx = np.concatenate([np.flatnonzero(sec == k) for k in a])
        draw.append(linfit(n[idx], t[idx]))
    checks = {}
    for key in ("raw_3x3", "raw_1x1", "corrected_3x3"):
        checks[key] = {}
        for lev in ("0.35", "0.5", "0.65"):
            vv = [r for r in data if r[key][lev]]
            tt = np.array([r[key][lev]["bjd_tdb"] for r in vv])
            ns = np.array([r["cycle"] for r in vv])
            zc, pc = linfit(ns, tt)
            checks[key][lev] = {
                "epochs": len(vv),
                "period": round(float(pc), 9),
                "epoch_bjd_tdb": round(float(ZERO + zc), 7),
                "width_hours_median": round(
                    float(np.median([r[key][lev]["duration_days"] * 24 for r in vv])), 5
                ),
                "rms_minutes": residual(ns, tt, zc, pc)["rms_minutes"],
            }
    return {
        "usable_events": len(data),
        "period_days": round(float(p), 9),
        "cycle_zero_bjd_tdb": round(float(ZERO + z), 7),
        "residuals": residual(n, t, z, p),
        "bootstrap_whole_sectors": len(draw),
        "p025_p975_period": list(
            np.round(np.quantile(np.array(draw)[:, 1], [0.025, 0.975]), 9)
        ),
        "early_sectors": list(map(int, s[:2])),
        "early_events": int(early.sum()),
        "early_period": round(float(pp), 9),
        "early_epoch": round(float(ZERO + zz), 7),
        "late_sectors_scores": {
            key: residual(
                n[~early],
                t[~early],
                float(np.mean((t[early] - ZERO) - value * n[early])),
                value,
            )
            for key, value in [
                ("early_measured", pp),
                ("css", P),
                ("asas", 6.9802),
                ("gaia", 1 / 0.1432461424296018),
                ("atlas", 6.984585),
                ("atlas_doubled", 2 * 3.488949),
            ]
        },
        "sector_residual_minutes": {
            str(k): round(
                float(np.median((t[sec == k] - (ZERO + z + p * n[sec == k])) * 1440)), 4
            )
            for k in s
        },
        "extraction_and_crossing_checks": checks,
        "events": rows,
    }


def profile(t, y, p, n=48):
    phase = ((t - ZERO) / p) % 1
    ix = np.floor(phase * n).astype(int)
    # Interpolate across unsampled phases rather than treating their flux as zero.
    grid = np.unique(ix)
    levels = np.array([np.median(y[ix == k]) for k in grid])
    x = (grid + 0.5) / n
    return lambda tx: np.interp(((tx - ZERO) / p) % 1, x, levels, period=1)


def forecasts(case, ephem):
    _, pre, full = load(BINARY)
    cut = date.fromisoformat(
        json.loads((HERE / "results.json").read_text())[BINARY]["training_through"]
    )
    anchor = date.fromisoformat(case["date"])
    tr, fr = phot(pre["r"], [d for d in pre["r"] if d <= cut])
    out = {}
    # Both clocks get their shape, phase and mean from the same early red dates only.
    for key, p in [
        ("tess", ephem["period_days"]),
        ("css", P),
        ("asas", 6.9802),
        ("gaia", 1 / 0.1432461424296018),
        ("atlas", 6.984585),
        ("half", P / 2),
        ("atlas_short", 3.488949),
    ]:
        pred = profile(tr, fr, p)
        out[key] = {"period": p}
        for b, vv in full.items():
            t, y = phot(vv, [d for d in vv if d <= cut])
            sc, off = (
                np.linalg.lstsq(
                    np.column_stack([pred(t), np.ones(len(t))]), y, rcond=None
                )[0]
                if b == "g"
                else (1.0, 0.0)
            )
            for tag, dd in [
                ("later", [d for d in vv if cut < d <= anchor]),
                ("post", [d for d in vv if d > anchor]),
            ]:
                tt, yy = phot(vv, dd)
                pr = pred(tt) * sc + off
                out[key][b + "_" + tag] = {
                    "n": len(yy),
                    "error_reduction": round(
                        float(
                            1 - np.sum((yy - pr) ** 2) / np.sum((yy - np.mean(y)) ** 2)
                        ),
                        5,
                    ),
                    "spearman": round(float(spearmanr(yy, pr).statistic), 5),
                }
    return out


def run():
    case, _, _ = load(BINARY)
    ephem = eph(events(case))
    return {"ephemeris": ephem, "heldout_ztf": forecasts(case, ephem)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "timing.json")
    a = p.parse_args()
    pilot.json_write(a.out, run())
