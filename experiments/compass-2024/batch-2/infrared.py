"""Audit NEOWISE single-exposure coverage of the ROTSE3 J100932 event."""

import argparse
from collections import Counter
import math
from pathlib import Path
from urllib.parse import urlencode
from transient import HERE, pilot
from compass_direct import capture

POS = (152.3839616, -2.0318335)
COLS = "ra,dec,mjd,scan_id,frame_num,source_id,w1mpro,w1sigmpro,w1snr,w2mpro,w2sigmpro,w2snr,cc_flags,qual_frame"


def run(fetch):
    result = {}
    for label, radius, time in [
        ("event", 120, " AND mjd>=60415 AND mjd<60477"),
        ("history", 6, ""),
    ]:
        sql = (
            f"SELECT TOP 10000 {COLS} FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),"
            f"CIRCLE('ICRS',{POS[0]},{POS[1]},{radius/3600}))=1" + time
        )
        url = (
            pilot.IRSA
            + "?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql))
        )
        data = capture(HERE / "infrared", label, url, set(COLS.split(",")), fetch)
        if len(data) >= 10000 or len({r["source_id"] for r in data}) != len(data):
            raise ValueError("Duplicate or truncated NEOWISE source extract")
        frames = {}
        close = []
        for row in data:
            key = row["scan_id"] + "-" + row["frame_num"]
            d = str(pilot.day_of(float(row["mjd"]) + 2400000.5))
            frames[key] = d
            sep = math.hypot(*pilot.offsets(*POS, float(row["ra"]), float(row["dec"])))
            if sep <= 6:
                good = [
                    b
                    for j, b in enumerate(["w1", "w2"])
                    if sep <= 3
                    and row["cc_flags"][j] == "0"
                    and float(row[b + "snr"] or -1) >= 5
                    and int(row["qual_frame"]) > 0
                ]
                close.append(dict(date=d, separation=sep, accepted_bands=good, **row))
        result[label] = dict(
            rows=len(data),
            dates=dict(sorted(Counter(frames.values()).items())),
            near=sorted(close, key=lambda r: r["mjd"]),
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results/infrared.json")
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
