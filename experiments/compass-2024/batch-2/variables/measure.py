"""Replay the blind clock, state and episode tests before checking catalog predictions."""

import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BATCH = HERE.parent
sys.path.insert(0, str(BATCH.parents[1] / "compass-2025/batch-5/variables"))
import analyze_vars as source
from analyze_vars import compass_direct, pilot, previous

NAMES = ["ZTF18aaaxsnp", "ZTF18abckrpd"]


def load(name):
    return source.load(name, BATCH)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results.json")
    pilot.json_write(p.parse_args().out, {n: source.run(n, BATCH) for n in NAMES})
