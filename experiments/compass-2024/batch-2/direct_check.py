"""Measure the full May sequence with three filters of catalog photometry."""

import argparse
from collections import defaultdict
import math
import json
from pathlib import Path
from statistics import median
from urllib.parse import urlencode
from frames import FOLDER, HERE, POS, standards, late, pilot
import compass_direct
from transient import onset


def run(fetch):
    out = {}
    for fid, band in enumerate("gri", 1):
        rows = standards(fid, False)
        meta = {"field": "417", "ccdid": "9", "qid": "3", "filtercode": "z" + band}
        field, xy, indices = late.phot.star_list(rows, meta, *POS, radius=280)
        distances = [math.hypot(*pilot.offsets(*POS, *pos)) for pos in xy]
        (target,) = [r for i, r in enumerate(field) if distances[i] <= 1]
        references = [
            field[i]
            for i in sorted(indices, key=lambda j: (distances[j], field[j]["oid"]))[:8]
        ]
        # The wider red query timed out. Match r/i to the image aperture field.
        if band != "g":
            references = [
                r
                for r in references
                if math.hypot(*pilot.offsets(*POS, float(r["ra"]), float(r["dec"])))
                <= 95
            ]
        ids = [target["oid"]] + [r["oid"] for r in references]
        params = [("ID", oid) for oid in ids] + [
            ("COLLECTION", "ztf_dr24"),
            ("FORMAT", "csv"),
            ("BAD_CATFLAGS_MASK", "65535"),
        ]
        url = compass_direct.SERVICE + "?" + urlencode(params)
        phot = late.capture(
            FOLDER,
            "direct-" + band,
            url,
            {"oid", "expid", "mjd", "mag", "magerr", "filtercode", "catflags"},
            fetch,
        )
        unique = set()
        by_object = defaultdict(dict)
        for r in phot:
            key = r["oid"], r["expid"]
            if r["oid"] not in ids or r["filtercode"] != "z" + band or key in unique:
                raise ValueError("Unexpected exposure or source")
            unique.add(key)
            if int(r["catflags"]) != 0 or not 0 < float(r["magerr"]) <= 0.25:
                continue
            d = str(pilot.day_of(float(r["mjd"]) + 2400000.5))
            by_object[r["oid"]][r["expid"]] = dict(
                date=d,
                mag=float(r["mag"]),
                error=float(r["magerr"]),
                mjd=float(r["mjd"]),
            )

        def outside(row):
            return row["date"] < "2024-04-15" or row["date"] > "2024-07-31"

        levels = {
            oid: median(r["mag"] for r in data.values() if outside(r))
            for oid, data in by_object.items()
            if any(outside(r) for r in data.values())
        }
        target_data = by_object[target["oid"]]
        event = {}
        for expid, r in target_data.items():
            if outside(r):
                continue
            shifts = {
                oid: by_object[oid][expid]["mag"] - levels[oid]
                for oid in ids[1:]
                if oid in levels and expid in by_object[oid]
            }
            correction = median(shifts.values()) if len(shifts) >= 3 else None
            event[expid] = {
                **r,
                "comparison_offsets": shifts,
                "corrected_mag": (
                    r["mag"] - correction if correction is not None else None
                ),
            }
        comparison = [r for r in target_data.values() if outside(r)]
        out[band] = dict(
            target=target["oid"],
            comparison_ids=ids[1:],
            n_reference_dates=len({r["date"] for r in comparison}),
            reference_median=levels.get(ids[0]),
            brightest_outside=min(comparison, key=lambda r: r["mag"], default=None),
            visits=event,
        )
    return out


def compare_exposures(data):
    # Join on processed image ID. A shared night alone is insufficient.
    raw, alerts, _ = onset.inputs(False, "ZTF24aaktwky", HERE / "onset-sources")
    det = {str(r["pid"]): r for r in onset.difference_detections(alerts)}
    forced = {r["pids"][0]: r for r in onset.group_forced(raw) if len(r["pids"]) == 1}
    images = json.loads((HERE / "results/frames.json").read_text())["measurements"]
    matches = []
    for r in images:
        pid, exp, band = r["pid"], r["expid"], r["band"]
        visit = data[band]["visits"].get(exp)
        a, f = det.get(pid), forced.get(pid)
        for other in (visit, a, f):
            if other and abs(other["mjd"] + 2400000.5 - r["jd"]) > 1 / 86400:
                raise ValueError(f"Time mismatch in {pid}")
        matches.append(
            dict(
                pid=pid,
                date=r["date"],
                band=band,
                aperture_ujy=r["flux"],
                direct_mag=visit["mag"] if visit else None,
                forced_difference_ujy=f["flux"] if f else None,
                alert_difference_mag=a["magpsf"] if a else None,
                alert_total_mag=a["magpsf_corr"] if a else None,
            )
        )
    if sum(1 for r in matches if r["direct_mag"] is not None) != sum(
        len(d["visits"]) for d in data.values()
    ):
        raise ValueError("Unmatched direct visit")
    deltas = [
        abs(r["direct_mag"] - r["alert_total_mag"])
        for r in matches
        if r["direct_mag"] is not None and r["alert_total_mag"] is not None
    ]
    contrasts = []
    for b, start, end in [
        ("i", 10, 14),
        ("i", 14, 17),
        ("i", 14, 20),
        ("i", 17, 20),
        ("r", 15, 22),
    ]:
        rows = data[b]["visits"].values()
        (x, y) = [
            next(r for r in rows if r["date"] == f"2024-05-{day:02d}")
            for day in (start, end)
        ]
        diff = x["mag"] - y["mag"]
        common = x["comparison_offsets"].keys() & y["comparison_offsets"].keys()
        shifts = [
            x["comparison_offsets"][k] - y["comparison_offsets"][k]
            for k in sorted(common)
        ]
        contrasts.append(
            dict(
                band=b,
                before=x["date"],
                after=y["date"],
                brightening_mag=diff,
                formal_mag_error=math.hypot(x["error"], y["error"]),
                flux_ratio=10 ** (0.4 * diff),
                field_stars=len(shifts),
                median_field_brightening_mag=median(shifts) if shifts else None,
                field_adjusted_ratio=(
                    10 ** (0.4 * (diff - median(shifts))) if len(shifts) >= 3 else None
                ),
            )
        )
    return dict(
        filters=data,
        exposures=matches,
        alert_total_pairs=len(deltas),
        median_absolute_alert_total_difference_mag=median(deltas),
        contrasts=contrasts,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "results/direct-check.json")
    a = p.parse_args()
    pilot.json_write(a.out, compare_exposures(run(a.fetch)))
