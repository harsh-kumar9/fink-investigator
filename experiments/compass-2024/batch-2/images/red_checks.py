"""Replay the red selected fades and the detection pair late in the 2024 outburst."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
YEAR = HERE.parents[1]
sys.path.insert(0, str(YEAR.parent / "compass-2025/images"))
import check as image_check

CV = "ZTF24aaktwky"
FADER = "ZTF18abckrpd"
CV_DATES = {"2024-04-22", "2024-05-15", "2024-05-22"}


def run(fetch, plot):
    anchors, histories, _ = image_check.compass_archive.load(YEAR / "snapshot")
    for name in (CV, FADER):
        limit = next(r["i:jd"] for r in anchors if image_check.pilot.oid(r) == name)
        rows = [
            r for r in histories[name]
            if r["i:fid"] == 2 and image_check.quality(r)
            and (
                str(image_check.pilot.day_of(r["i:jd"])) in CV_DATES if name == CV
                else r["i:jd"] <= limit and image_check.positive(r) is False
            )
        ]
        anchor = max(rows, key=lambda r: r["i:jd"])
        folder = HERE / name / "red"
        stamps = image_check.stamps(rows, anchor, folder, fetch)
        if len(stamps) != 3:
            raise ValueError("Expected three red triplets")
        if plot:
            import figure
            manifest = json.loads((folder / "manifest.json").read_text())
            figure.HERE = folder.parent
            figure.panels(folder.name, [(folder, e) for e in manifest["epochs"]])
        print(name, "verified", len(stamps), "red dates")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--plot", action="store_true")
    args = p.parse_args()
    run(args.fetch, args.plot)
