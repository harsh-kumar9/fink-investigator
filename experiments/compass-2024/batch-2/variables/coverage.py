"""Compare paired eclipse depths and the phase sampling of TESS and ZTF."""

import argparse
from datetime import date
from pathlib import Path
import json
import numpy as np

from measure import HERE, load, pilot
from archives import BINARY, SRC
from tess_data import cube, sectors
from transfer import bjd_from_hjd


def tess_flux(case):
    options = sectors(case, False, SRC)
    for row in json.loads((HERE / "archives.json").read_text())[BINARY]["tess"]:
        sector = row["sector"]
        m, t, px = cube(case, sector, *options[sector], False, SRC)
        x, y = np.round(m["target_xy"]).astype(int)
        a = px[:, 3:6, 3:6].sum(axis=(1, 2))
        center = px[:, y, x]
        yield sector, t, a / np.quantile(a, 0.85), center / np.quantile(center, 0.85)


def run():
    case, _, full = load(BINARY)
    e = json.loads((HERE / "timing.json").read_text())["ephemeris"]
    cutoff = date.fromisoformat(
        json.loads((HERE / "results.json").read_text())[BINARY]["training_through"]
    )

    def phase(t):
        return (t - e["cycle_zero_bjd_tdb"]) / e["period_days"]

    pairs = []
    for s, t, y, center in tess_flux(case):
        f = phase(t)
        for i in np.unique(np.floor(f + 0.2).astype(int)):
            a = np.abs(f - i) <= 0.01
            b = np.abs(f - i - 0.5) <= 0.01
            if min(a.sum(), b.sum()) < 2:
                continue
            pairs.append(
                {
                    "sector": s,
                    "cycle": int(i),
                    "n_primary": int(a.sum()),
                    "n_secondary": int(b.sum()),
                    "primary_flux": round(float(np.median(y[a])), 6),
                    "secondary_flux": round(float(np.median(y[b])), 6),
                    "difference_3x3": round(
                        float(np.median(y[b]) - np.median(y[a])), 6
                    ),
                    "difference_1x1": round(
                        float(np.median(center[b]) - np.median(center[a])), 6
                    ),
                }
            )
    ztf = {}
    for b, vv in full.items():
        tt = [v[0] for d, v in vv.items() if d > cutoff]
        f = phase(bjd_from_hjd(tt, case)) % 1
        ztf[b] = {
            "all_later_dates": len(f),
            "near_primary": int(np.sum(abs((f + 0.5) % 1 - 0.5) <= 0.01)),
            "near_secondary": int(np.sum(abs(f - 0.5) <= 0.01)),
        }
    return {
        "later_ztf": ztf,
        "tess_pairs": pairs,
        "paired_count": len(pairs),
        "tess_difference_range": {
            k: list(np.round(np.quantile([v[k] for v in pairs], [0, 0.5, 1]), 6))
            for k in ("difference_3x3", "difference_1x1")
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "coverage.json")
    pilot.json_write(p.parse_args().out, run())
