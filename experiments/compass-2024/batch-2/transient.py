"""Reconstruct the 2024 ROTSE3 J100932 eruption from signed ZTF measurements."""

import argparse
import math
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "compass-2025/batch-4"))
import onset, pilot


def run(fetch):
    name = "ZTF24aaktwky"
    raw, det, limits = onset.inputs(fetch, name, HERE / "onset-sources")
    _, hist, _ = onset.compass_archive.load(HERE.parent / "snapshot")
    cand = {str(r["candid"]): r for r in det}
    for f in hist[name]:
        r = cand[str(f["i:candid"])]
        if (
            abs(r["mjd"] + 2400000.5 - f["i:jd"]) > 1 / 86400
            or abs(r["magpsf"] - f["i:magpsf"]) > 0.001
            or r["fid"] != f["i:fid"]
        ):
            raise ValueError("Exposure mismatch across brokers")
    nights = onset.group_forced(raw)
    bands = {}
    for fid in [1, 2]:
        v = [r for r in nights if r["fid"] == fid]
        pre = [r for r in v if r["date"] < "2024-04-15"]
        base = median(r["flux"] for r in pre) if pre else 0
        event = [
            r for r in v if "2024-04-15" <= r["date"] < "2024-06-30" and r["snr"] >= 5
        ]
        if not event:
            continue
        peak = max(event, key=lambda r: r["flux"])
        half = (peak["flux"] + base) / 2
        high = [r for r in v if r["flux"] - 2 * r["error"] > half]
        low = [r for r in v if r["flux"] + 2 * r["error"] < half]
        first, last = high[0], high[-1]
        before = [r for r in low if r["day"] < first["day"]]
        after = [r for r in low if r["day"] > last["day"]]
        bands[str(fid)] = dict(
            peak=peak["date"],
            peak_ujy=peak["flux"],
            baseline_ujy=base,
            baseline_nights=len(pre),
            half_level_ujy=half,
            first_high=first["date"],
            last_high=last["date"],
            before_low=before[-1]["date"] if before else None,
            after_low=after[0]["date"] if after else None,
        )
    return dict(
        forced=len(raw),
        used=sum(len(r["pids"]) for r in nights),
        fink=len(hist[name]),
        alerts=len(onset.difference_detections(det)),
        bounds=len(limits),
        bands=bands,
        nights=nights,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "results/transient.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
