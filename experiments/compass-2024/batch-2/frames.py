"""Measure the rebrightening and pre-eruption images at fixed coordinates."""

import argparse
import math
from urllib.parse import urlencode
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "compass-2025/batch-4"))
import late, pilot

POS = (152.3839616, -2.0318335)
FOLDER = HERE / "frames"


def standards(band, fetch):
    cols = "oid,ra,dec,field,ccdid,qid,fid,nobs,meanmag"
    sql = (
        f"SELECT TOP 6000 {cols} FROM ztf_objects_dr24 WHERE field=417 AND ccdid=9 AND qid=3 AND fid={band} "
        f"AND CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{POS[0]},{POS[1]},0.08333334))=1"
    )
    url = (
        pilot.IRSA
        + "?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql))
    )
    rows = late.capture(
        FOLDER, "standards-" + str(band), url, set(cols.split(",")), fetch
    )
    if len(rows) >= 6000 or len({r["oid"] for r in rows}) != len(rows):
        raise ValueError("Invalid or truncated reference catalog")
    return rows


def run(fetch):
    inventory, _ = late.tables(fetch, POS, FOLDER, 2)
    rows = sorted(
        [
            r
            for r in inventory
            if r["imgtypecode"] == "o"
            and r["filtercode"] in ("zg", "zr", "zi")
            and "2024-04-15" <= str(pilot.day_of(float(r["obsjd"]))) <= "2024-07-31"
        ],
        key=lambda r: r["obsjd"],
    )
    cats = {fid: standards(fid, fetch) for fid in [1, 2, 3]}
    measured = []
    for r in rows:
        item = dict(
            pid=r["pid"],
            expid=r["expid"],
            date=str(pilot.day_of(float(r["obsjd"]))),
            band=r["filtercode"][1:],
            jd=float(r["obsjd"]),
            seeing=float(r["seeing"]),
            depth=float(r["maglimit"]),
        )
        image = late.image(r, fetch, POS, FOLDER)
        if image is None:
            item.update(status="unavailable")
        else:
            stars = cats["gri".index(item["band"]) + 1]
            result = late.phot.measure(image, r, POS, stars, standard_radius=95)
            item.update(status=result["status"], standards=result["standards"])
            if result["status"] == "measured":
                factor = 10 ** (0.4 * (23.9 - result["zero_point"]))
                flux = result["signal"] * factor
                uncertainty = math.hypot(
                    result["sigma"] * factor,
                    flux * math.log(10) * 0.4 * result["zero_point_scatter"],
                )
                item.update(
                    mag=result["mag"],
                    magerr=result["magerr"],
                    flux=flux,
                    error=uncertainty,
                    residuals=result["standard_residuals"],
                    five_sigma_limit=result["five_sigma_limit"],
                )
        measured.append(item)
    changes = []
    for b, day1, day2 in [
        ("r", "2024-05-15", "2024-05-22"),
        ("i", "2024-05-10", "2024-05-14"),
        ("i", "2024-05-14", "2024-05-17"),
        ("i", "2024-05-14", "2024-05-20"),
        ("i", "2024-05-17", "2024-05-20"),
        ("g", "2024-04-16", "2024-04-20"),
    ]:
        v = {
            r["date"]: r
            for r in measured
            if r["band"] == b and r["status"] == "measured"
        }
        if day1 not in v or day2 not in v:
            continue
        x, y = v[day1], v[day2]
        controls = {
            key: y["residuals"][key] - x["residuals"][key]
            for key in sorted(x["residuals"].keys() & y["residuals"].keys())
        }
        changes.append(
            dict(
                band=b,
                before=day1,
                after=day2,
                delta_ujy=y["flux"] - x["flux"],
                error_ujy=math.hypot(y["error"], x["error"]),
                standard_shifts=controls,
            )
        )
    return dict(inventory_count=len(inventory), measurements=measured, changes=changes)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "results/frames.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
