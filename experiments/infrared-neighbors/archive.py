"""Fetch the two Gator tables per pointing and pin the exact public requests."""

from datetime import datetime, timezone
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import math
import subprocess
import sys
import time
from urllib.parse import urlencode

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
IR = HERE.parent / "october-census/infrared"
sys.path[:0] = [str(ROOT), str(IR)]
import pilot
from compare import read_ipac, separation

CAT = "designation,ra,dec,w1mpro,w2mpro,w1snr,w2snr,var_flg,cc_flags,ext_flg,nb"
OBS = "ra,dec,mjd,scan_id,frame_num,source_id,w1mpro,w1sigmpro,w1snr,w2mpro,w2sigmpro,w2snr,cc_flags,moon_masked,qual_frame,nb"
TABLES = {
    "catalog": ("allwise_p3as_psd", 160, CAT, "designation"),
    "visits": ("neowiser_p1bs_psd", 150, OBS, "source_id"),
}


def ledger(year):
    return json.loads(
        (HERE.parent / f"compass-{year}/results/ledger.json").read_text()
    )["objects"]


def fields(year=2024, exclude=()):
    selected = {}
    for r in ledger(year):
        ra, dec = r["ra"], r["dec"]
        a, d, g = map(math.radians, [ra - 192.85948, dec, 27.12825])
        b = math.degrees(
            math.asin(
                math.sin(d) * math.sin(g) + math.cos(d) * math.cos(g) * math.cos(a)
            )
        )
        if abs(b) < 13 or r["id"] == "ZTF24aaktwky":
            continue
        if any(separation(ra, dec, xy) < 320 for xy in exclude):
            continue
        month = r["date"][:7]
        if sum(v["month"] == month for v in selected.values()) >= 2 or any(
            separation(ra, dec, v["center"]) < 320 for v in selected.values()
        ):
            continue
        selected[r["id"]] = {
            "center": [ra, dec],
            "month": month,
            "galactic_latitude": round(b, 5),
        }
    return selected


def query(center, kind):
    catalog, radius, cols, _ = TABLES[kind]
    params = dict(
        catalog=catalog,
        spatial="cone",
        objstr=f"{center[0]} {center[1]}",
        radius=radius,
        radunits="arcsec",
        outfmt=1,
        selcols=cols,
    )
    return "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urlencode(params)


def table(name, center, kind, fetch=False, root=HERE):
    url = query(center, kind)
    folder = root / "sources" / name
    path = folder / (kind + ".tbl.gz")
    receipt = folder / (kind + ".json")
    new = fetch and not receipt.exists()
    if new:
        raw = subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "180", "--max-filesize", "25000000", url]
        )
        if b"RowsRetrieved" not in raw[:500]:
            raise ValueError(f"Invalid Gator response {raw[:160]!r}")
        folder.mkdir(parents=True, exist_ok=True)
        path.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
    else:
        raw = gzip.decompress(path.read_bytes())
    rows = read_ipac(path)
    _, radius, cols, unique = TABLES[kind]
    if (
        not rows
        or not set(cols.split(",")).issubset(rows[0])
        or len({r[unique] for r in rows}) != len(rows)
    ):
        raise ValueError("Empty, duplicate or malformed field")
    if len(rows) >= 100000 or any(
        separation(float(r["ra"]), float(r["dec"]), center) > radius + 0.02
        for r in rows
    ):
        raise ValueError("Check field bounds or truncation")
    meta = dict(
        url=url, rows=len(rows), sha256_uncompressed=hashlib.sha256(raw).hexdigest()
    )
    if new:
        pilot.json_write(
            receipt,
            {
                **meta,
                "retrieved_utc": datetime.now(timezone.utc).isoformat(
                    timespec="seconds"
                ),
            },
        )
    saved = json.loads(receipt.read_text())
    if any(saved[k] != v for k, v in meta.items()):
        raise ValueError(f"Receipt mismatch in {name}/{kind}")
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--kind", choices=list(TABLES))
    p.add_argument("--limit", type=int)
    a = p.parse_args()
    errors = []
    for name, info in list(fields().items())[: a.limit]:
        for kind in [a.kind] if a.kind else TABLES:
            try:
                rows = table(name, info["center"], kind, a.fetch)
                print(name, kind, len(rows), flush=True)
            except (
                ValueError,
                subprocess.CalledProcessError,
                FileNotFoundError,
            ) as err:
                print(name, kind, str(err)[:180], flush=True)
                errors.append([name, kind])
            if a.fetch:
                time.sleep(0.3)
    if errors:
        raise SystemExit(f"Incomplete fields: {errors}")
