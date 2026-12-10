"""Prepare, acquire or replay disjoint NEOWISE fields from the 2025 ledger."""

import argparse
import json
from pathlib import Path
import time

from archive import HERE, TABLES, fields, pilot, table
from attention import SERVICES, catalogs
from attention_summary import summarize
from search import run
from compass import check_replay


def fresh():
    excluded = [v["center"] for v in fields().values()]
    return fields(2025, exclude=excluded)


def record(path, result):
    # A replay must compare with the existing snapshot, never refresh it silently.
    if path.exists():
        check_replay(
            json.loads(json.dumps(result)), json.loads(path.read_text()), str(path)
        )
    else:
        pilot.json_write(path, result)


def sweep(root, pointings, fetch=False):
    if not pointings or root.resolve() == HERE or HERE in root.resolve().parents:
        raise ValueError("Use a nonempty field selection and a separate run directory")
    root.mkdir(parents=True, exist_ok=True)
    plan = root / "plan.json"
    if plan.exists():
        if list(json.loads(plan.read_text()).items()) != list(pointings.items()):
            raise ValueError("Field selection changed. Choose a separate directory.")
    else:
        pilot.json_write(plan, pointings)
    if fetch:
        for name, info in pointings.items():
            for kind in TABLES:
                table(name, info["center"], kind, True, root)
                print(name, kind, flush=True)
                time.sleep(0.3)
    result = run(pointings, root)
    record(root / "results.json", result)
    centers = [v["center"] for v in pointings.values()]
    cat = {k: catalogs(k, fetch, centers, root) for k in SERVICES}
    attention = summarize(result, cat)
    record(root / "attention.json", attention)
    print(
        result["summary"], result["admitted"], "No catalog match", attention["neither"]
    )
    return result, attention


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--run",
        type=Path,
        help="Output directory for the chosen fields. Omit to print the plan only.",
    )
    p.add_argument("--start", type=int, default=0, help="Zero-based field offset")
    p.add_argument("--limit", type=int, help="Maximum number of fields")
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.start < 0 or (a.limit is not None and a.limit < 1) or (a.fetch and not a.run):
        p.error("Use a nonnegative start, positive limit and --run when fetching")
    chosen = dict(list(fresh().items())[a.start :][: a.limit])
    if not chosen:
        p.error("No fields at this offset")
    if a.run:
        sweep(a.run, chosen, a.fetch)
    else:
        print(json.dumps(chosen, indent=2))
