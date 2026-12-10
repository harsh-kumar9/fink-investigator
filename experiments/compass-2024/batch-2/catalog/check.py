"""Repeat the first 2024 public registry and variable-star cones on the second packet."""

import argparse
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("first_2024", HERE.parents[1] / "catalog/check.py")
previous = importlib.util.module_from_spec(spec)
spec.loader.exec_module(previous)
previous.HERE = previous.catalog.HERE = previous.archive.HERE = HERE
archive = previous.archive

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    print(json.dumps(previous.run(parser.parse_args().fetch), indent=2))
