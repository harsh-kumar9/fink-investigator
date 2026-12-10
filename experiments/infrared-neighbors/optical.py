"""Replay direct ZTF light curves for sources admitted from NEOWISE."""

import argparse
import json
from pathlib import Path
from archive import HERE, pilot
from compass_direct import direct_data, nightly


def target():
    d = json.loads((HERE / "results.json").read_text())
    (item,) = [
        r
        for v in d["fields"].values()
        for r in v["sources"]
        if r["name"] in d["admitted"]
    ]
    return item


def run(fetch=False):
    item = target()
    selected, rows, n = direct_data(item, HERE / "optical", fetch)
    out = dict(selected=selected, cone_rows=n, rows=len(rows))
    for b in "gr":
        nights, _, _ = nightly(rows, b, 2500000)
        out[b] = {str(k): v for k, v in sorted(nights.items())}
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=HERE / "optical.json")
    a = p.parse_args()
    pilot.json_write(a.out, run(a.fetch))
