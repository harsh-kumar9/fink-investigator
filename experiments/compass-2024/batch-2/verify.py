"""Rebuild the second 2024 queue and its archival tests without remote access."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "compass-2025"
sys.path.insert(0, str(PREVIOUS))
from batch_replay import queue_and_direct, execute, compare


def verify(science):
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        queue_and_direct(
            HERE, out, ["results/packet.json"], [PREVIOUS / "results/ledger.json"]
        )
        for script in ["check", "priors", "literature", "historical", "states"]:
            dest = "results" if script == "check" else script
            compare(
                execute(HERE / f"catalog/{script}.py"), HERE / f"catalog/{dest}.json"
            )
        for script in ["red_checks", "offset", "ps1/early"]:
            execute(HERE / f"images/{script}.py")
        jobs = [
            ("transient", "results/transient"),
            ("plates", "results/plates"),
            ("infrared", "results/infrared"),
            ("infrared_field", "results/infrared-field"),
        ]
        if science:
            jobs += [
                (s, "results/" + s.replace("_", "-"))
                for s in ["frames", "direct_check", "apertures"]
            ]
            jobs += [
                ("variables/" + s, "variables/" + ("results" if s == "measure" else s))
                for s in [
                    "measure",
                    "archives",
                    "eclipse",
                    "timing",
                    "transfer",
                    "coverage",
                    "secondary",
                    "dwarf",
                    "later",
                ]
            ]
        for script, dest in jobs:
            actual = out / "measurement.json"
            execute(HERE / (script + ".py"), "--out", actual)
            compare(actual.read_bytes(), HERE / (dest + ".json"))
    print(
        "Verified the second 2024 queue, source identities, triplets, archival fluxes, NEOWISE scans and DASCH coverage."
        + (
            " Reproduced ZTF images, TESS eclipse timings and held-out predictions."
            if science
            else ""
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--science", action="store_true")
    verify(p.parse_args().science)
