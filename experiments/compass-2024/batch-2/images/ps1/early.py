"""Replay the pre-2024 Pan-STARRS DR2 photometry of ZTF24aaktwky."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
YEAR = HERE.parents[2]
sys.path.insert(0, str(YEAR.parent / "compass-2025/batch-3/images/ps1"))
import check as archive

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    archive.HERE, archive.YEAR, archive.NAME = HERE, YEAR, "ZTF24aaktwky"
    result = archive.run(args.fetch)
    path = HERE / "results.json"
    if args.fetch:
        archive.pilot.json_write(path, result)
    elif json.loads(path.read_text()) != result:
        raise ValueError("Pan-STARRS photometry changed")
    print("Verified", len(result["matches_within_1.5arcsec"]), "early counterpart(s)")
