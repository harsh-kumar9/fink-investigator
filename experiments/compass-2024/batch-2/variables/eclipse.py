"""Measure primary/secondary eclipse shapes at the externally published period."""

import argparse
from collections import defaultdict
from datetime import date
import json, math
from pathlib import Path
from statistics import median

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import spearmanr

from measure import HERE, load, pilot
from archives import BINARY, SRC, sky
from tess_data import cube, sectors

P = 6.98052
ZERO = 2458000.0
NPHASE = 160
GRID = (np.arange(NPHASE) + 0.5) / NPHASE


def wrap(x):
    return (x + 0.5) % 1 - 0.5


def model(x, u):
    base, a, b, primary, secondary, width1, width2, dep1, dep2 = u
    angle = 2 * np.pi * x
    d1 = wrap(x - primary)
    d2 = wrap(x - primary - secondary)
    g1 = np.exp(-0.5 * (d1 / width1) ** 2)
    g2 = np.exp(-0.5 * (d2 / width2) ** 2)
    return base + a * np.sin(angle) + b * np.cos(angle) - dep1 * g1 - dep2 * g2


def jac(x, u):
    base, a, b, ph, sep, w1, w2, h1, h2 = u
    d1 = wrap(x - ph)
    d2 = wrap(x - ph - sep)
    g1 = np.exp(-0.5 * (d1 / w1) ** 2)
    g2 = np.exp(-0.5 * (d2 / w2) ** 2)
    c1 = -h1 * g1 * d1 / w1**2
    c2 = -h2 * g2 * d2 / w2**2
    return np.column_stack(
        [
            np.ones(len(x)),
            np.sin(x * 2 * np.pi),
            np.cos(x * 2 * np.pi),
            c1 + c2,
            c2,
            -h1 * g1 * d1**2 / w1**3,
            -h2 * g2 * d2**2 / w2**3,
            -g1,
            -g2,
        ]
    )


def fit(x, y, weights, seed, initial=None):
    low = [0.1, -0.7, -0.7, seed - 0.08, 0.3, 0.008, 0.008, 0, 0]
    high = [1.8, 0.7, 0.7, seed + 0.08, 0.7, 0.15, 0.15, 1.3, 1.3]
    initial = (
        [1.0, 0, 0, seed, 0.5, 0.04, 0.04, 0.5, 0.12] if initial is None else initial
    )
    return least_squares(
        lambda v: (model(x, v) - y) * weights,
        initial,
        jac=lambda v: jac(x, v) * weights[:, None],
        bounds=(low, high),
        max_nfev=90,
    ).x


def bin_cycles(t, f, period=P):
    x = (t - ZERO) / period
    ids = np.floor(x).astype(int)
    ph = (x % 1 * NPHASE).astype(int)
    cyc = np.unique(ids)
    ci = np.searchsorted(cyc, ids)
    count = np.zeros((len(cyc), NPHASE))
    flux = count.copy()
    np.add.at(count, (ci, ph), 1)
    np.add.at(flux, (ci, ph), f)
    return cyc, count, flux


def summary(u):
    return {
        "primary_phase": round(float(u[3] % 1), 6),
        "secondary_separation": round(float(u[4]), 6),
        "primary_width_sigma_cycles": round(float(u[5]), 6),
        "secondary_width_sigma_cycles": round(float(u[6]), 6),
        "primary_depth_flux": round(float(u[7]), 6),
        "secondary_depth_flux": round(float(u[8]), 6),
        "coefficients": list(np.round(u, 9)),
    }


def measure(t, flux, seed, nboot=0):
    t = np.asarray(t)
    flux = np.asarray(flux)
    f = flux / np.quantile(flux, 0.85)
    cycles, count, fsum = bin_cycles(t, f)

    def eval(weights, initial=None):
        n = weights @ count
        z = weights @ fsum
        ok = n > 0
        return fit(GRID[ok], z[ok] / n[ok], np.sqrt(n[ok]), seed, initial)

    u = eval(np.ones(len(cycles)))
    out = {
        **summary(u),
        "epochs": len(t),
        "cycles": len(cycles),
        "populated_phase_bins": int(np.sum(count.sum(axis=0) > 0)),
    }
    if nboot:
        rng = np.random.default_rng(20240301)
        samples = []
        for _ in range(nboot):
            w = rng.multinomial(len(cycles), np.full(len(cycles), 1 / len(cycles)))
            if np.sum(w @ count > 0) < 12:
                continue
            samples.append(eval(w, u)[3:])
        a = np.array(samples)
        out["resampled_cycles"] = {
            "trials": len(samples),
            "p025_p975": {
                label: list(np.round(np.quantile(a[:, i], [0.025, 0.975]), 6))
                for i, label in enumerate(
                    (
                        "primary_phase",
                        "secondary_separation",
                        "primary_width",
                        "secondary_width",
                        "primary_depth",
                        "secondary_depth",
                    )
                )
            },
        }
    return out


def red_seed(pre, cut):
    vals = defaultdict(list)
    for d, (t, m) in pre["r"].items():
        if d <= cut:
            vals[int(((t - ZERO) / P % 1) * 50)].append(10 ** (-0.4 * m))
    j = min((j for j in vals if len(vals[j]) >= 3), key=lambda j: median(vals[j]))
    return (j + 0.5) / 50


def phot(vv, days):
    return (
        np.array([(vv[d][0], 3631000 * 10 ** (-0.4 * vv[d][1])) for d in days])
        .reshape(-1, 2)
        .T
    )


def tess_curve(case, s, cam, ccd):
    meta, t, pix = cube(case, s, cam, ccd, False, SRC)
    yy, xx = np.indices((9, 9))
    outer = np.maximum(abs(yy - 4), abs(xx - 4)) >= 3
    matrix = pix[:, outer]
    mid = np.median(matrix, axis=0)
    sc = 1.4826 * np.median(abs(matrix - mid), axis=0)
    keep = sc > 0
    comp = (matrix[:, keep] - mid[keep]) / sc[keep]
    basis = np.linalg.svd(comp, full_matrices=False)[2][:4]
    x = np.column_stack([np.ones(len(t)), comp @ basis.T])
    # No target or neighboring central pixel enters the control basis.
    q = pix.reshape(len(t), 81)
    resid = q - x @ np.linalg.lstsq(x, q, rcond=None)[0] + np.median(q, axis=0)
    return meta, t, pix, resid.reshape(-1, 9, 9)


def tess_values(case, seed):
    info = json.loads((HERE / "archives.json").read_text())[BINARY]["tess"]
    options = sectors(case, False, SRC)
    all_t = []
    all_f = []
    out = []
    for row in info:
        s = row["sector"]
        m, t, raw, px = tess_curve(case, s, *options[s])
        xy = m["target_xy"]
        vals = px[:, 3:6, 3:6].sum(axis=(1, 2))
        norm = np.quantile(vals, 0.85)
        all_t.extend(t)
        all_f.extend(vals / norm)
        fit = measure(t, vals, seed)
        u = fit["coefficients"]
        phase = (t - ZERO) / P % 1
        offset1 = abs(wrap(phase - u[3]))
        offset2 = abs(wrap(phase - u[3] - u[4]))
        clear = (offset1 > max(0.09, 2.5 * u[5])) & (offset2 > max(0.09, 2.5 * u[6]))
        eclipses = {}
        for tag, sel in [("primary", offset1 <= u[5]), ("secondary", offset2 <= u[6])]:
            differentials = {}
            for key, im in [("raw", raw), ("corrected", px)]:
                delta = np.median(im[clear], axis=0) - np.median(im[sel], axis=0)
                y, x = np.unravel_index(delta.argmax(), delta.shape)
                differentials[key] = {
                    "peak_xy": [int(x), int(y)],
                    "distance_pixels": round(math.hypot(x - xy[0], y - xy[1]), 4),
                    "target_pixel_delta": round(
                        float(delta[round(xy[1]), round(xy[0])]), 5
                    ),
                    "corner_pixel_deltas": [
                        round(float(delta[i, j]), 5)
                        for i, j in [(0, 0), (8, 0), (0, 8), (8, 8)]
                    ],
                    "difference_image": np.round(delta, 5).tolist(),
                }
            eclipses[tag] = {
                "in_cadences": int(sel.sum()),
                "clear_cadences": int(clear.sum()),
                **differentials,
            }
        out.append({"sector": s, "fitted": fit, "differentials": eclipses})
    return out, (np.array(all_t), np.array(all_f))


def run():
    case, pre, full = load(BINARY)
    cut = date.fromisoformat(
        json.loads((HERE / "results.json").read_text())[BINARY]["training_through"]
    )
    seed = red_seed(pre, cut)
    result = {
        "period_days": P,
        "zero_hjd": ZERO,
        "initial_red_primary": seed,
        "ztf": {},
    }
    anchor = date.fromisoformat(case["date"])
    for b, v in full.items():
        result["ztf"][b] = {}
        for tag, dd in [
            ("early", [d for d in v if d <= cut]),
            ("later", [d for d in v if cut < d <= anchor]),
            ("post_anchor", [d for d in v if d > anchor]),
            ("all", list(v)),
        ]:
            t, f = phot(v, dd)
            result["ztf"][b][tag] = measure(t, f, seed, 500 if tag == "all" else 0)
    case, _, _ = load(BINARY)
    cone, skyrows, days = sky(case, False)
    # Preserve the archive JD convention. Only within-survey phase separations enter the comparison.
    st = np.asarray([r["jd"] for r in skyrows])
    sf = np.asarray([r["flux"] for r in skyrows])
    bycam = defaultdict(list)
    for i, r in enumerate(skyrows):
        bycam[r["camera"]].append(i)
    for ix in bycam.values():
        sf[ix] /= np.quantile(sf[ix], 0.85)
    day_group = defaultdict(list)
    for i, r in enumerate(skyrows):
        day_group[pilot.day_of(r["jd"])].append(i)
    dd = sorted(day_group)
    ts = np.array([np.median(st[day_group[d]]) for d in dd])
    fs = np.array([np.median(sf[day_group[d]]) for d in dd])
    result["asas"] = measure(ts, fs, seed, 500)
    sec, (t, f) = tess_values(case, seed)
    result["tess_sectors"] = sec
    result["tess_combined"] = measure(t, f, seed, 500)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "eclipse.json")
    a = p.parse_args()
    pilot.json_write(a.out, run())
