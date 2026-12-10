"""Search the Harvard plate archive at the three frozen 2024 alert positions."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
from statistics import median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
import pilot

FOLDER = HERE / "plate-sources"
API = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"


BINARY = "ZTF18aaaxsnp"
PERIOD = 6.9809902
ZERO = 2458005.2532866
BAD = sum(1 << (i - 1) for i in [7, 8, 12, 13, 14, 16])


def prediction(detections, shift=0):
    def contrast(offset):
        primary, baseline = [], []
        for r in detections:
            phase = abs(((r["jd"] + shift - ZERO) / PERIOD + offset + 0.5) % 1 - 0.5)
            if phase <= 0.04:
                primary.append(r["magnitude"])
            if 0.12 < phase < 0.38:
                baseline.append(r["magnitude"])
        diff = (
            median(primary) - median(baseline)
            if len(primary) >= 3 and len(baseline) >= 10
            else None
        )
        return dict(primary=primary, comparison_n=len(baseline), median_difference=diff)

    actual = contrast(0)
    if actual["median_difference"] is not None:
        trials = [contrast(i / 100)["median_difference"] for i in range(100)]
        valid = [v for v in trials if v is not None]
        actual.update(
            eligible_shifts=len(valid),
            as_large=sum(v >= actual["median_difference"] for v in valid),
        )
    return actual


def analyze(data, ra, dec, binary):
    rows = [r for r in data if r["date_jd"] and float(r["date_jd"]) < 2447892.5]
    detections = [r for r in rows if r["magcal_magdep"]]
    good = []
    for r in detections:
        dist = math.hypot(
            *pilot.offsets(ra, dec, float(r["ra_deg"]), float(r["dec_deg"]))
        )
        if (
            int(r["aflags"]) & BAD
            or int(r["reject_flag"])
            or dist > 10
            or not r["time_accuracy_days"]
            or not 0 <= float(r["time_accuracy_days"]) <= 0.01
        ):
            continue
        good.append(
            dict(
                jd=float(r["date_jd"]),
                plate=r["series"] + r["plate_number"],
                separation=dist,
                magnitude=float(r["magcal_magdep"]),
                flags=int(r["aflags"]),
                limit=float(r["limiting_mag_local"]),
            )
        )
    if len(set(v["plate"] for v in good)) != len(good):
        raise ValueError("Multiple measurements of same plate")
    limits = [
        float(r["limiting_mag_local"])
        for r in rows
        if r["limiting_mag_local"]
        and not r["magcal_magdep"]
        and 0 < float(r["limiting_mag_local"]) < 30
    ]
    out = dict(
        all_rows=len(data),
        before_1990=len(rows),
        detections=len(detections),
        limits=len(limits),
        limits_at_least_16=sum(x >= 16 for x in limits),
        usable=good,
    )
    if binary:
        out.update(phase_test={str(d): prediction(good, d) for d in (0, -0.006, 0.006)})
    return out


def tables(fetch):
    manifest_path = FOLDER / "manifest.json"
    manifest = (
        json.loads(manifest_path.read_text())
        if manifest_path.exists()
        else {"sources": {}}
    )
    used = set()

    def query(key, endpoint, params):
        name = key + ".json.gz"
        url = API + endpoint
        if fetch and name not in manifest["sources"]:
            FOLDER.mkdir(exist_ok=True)
            pilot.store_raw(FOLDER, manifest, name, url, params)
        receipt = manifest["sources"][name]
        data = gzip.decompress((FOLDER / name).read_bytes())
        if (
            receipt["url"] != url
            or receipt["params"] != params
            or receipt["sha256_uncompressed"] != hashlib.sha256(data).hexdigest()
        ):
            raise ValueError("Plate request or checksum changed")
        used.add(name)
        rows = json.loads(data)
        if not rows or not all(isinstance(line, str) for line in rows):
            raise ValueError("Invalid DASCH CSV response")
        return list(csv.DictReader(rows))

    packet = json.loads((HERE / "results/packet.json").read_text())
    ledger = json.loads((HERE / "results/ledger.json").read_text())
    obj = {r["id"]: r for r in ledger["objects"]}
    out = {}
    for case in packet["cases"]:
        name = case["id"]
        ra, dec = obj[name]["ra"], obj[name]["dec"]
        catalog = {}
        for cat in ("apass", "atlas"):
            params = dict(refcat=cat, ra_deg=ra, dec_deg=dec, radius_arcsec=60)
            rows = query(name + "-" + cat, "querycat", params)
            sources = []
            for row in rows:
                distance = math.hypot(
                    *pilot.offsets(ra, dec, float(row["ra_deg"]), float(row["dec_deg"]))
                )
                sources.append(
                    dict(
                        separation=distance,
                        source=row["ref_text"],
                        n=row["num_matches"],
                    )
                )
                if distance <= 3:
                    args = dict(
                        refcat=cat,
                        ref_number=int(row["ref_number"]),
                        gsc_bin_index=int(row["gsc_bin_index"]),
                    )
                    data = query(
                        name + "-" + cat + "-lc-" + row["ref_number"],
                        "lightcurve",
                        args,
                    )
                    sources[-1].update(analysis=analyze(data, ra, dec, name == BINARY))
            catalog[cat] = sorted(sources, key=lambda r: r["separation"])
        out[name] = catalog
    if used != set(manifest["sources"]):
        raise ValueError("Unexpected plate queries")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "results/plates.json")
    a = p.parse_args()
    pilot.json_write(a.out, tables(a.fetch))
