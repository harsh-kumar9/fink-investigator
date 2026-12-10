"""Offline replay of the blind infrared search, catalog comparisons and controls."""

import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
from archive import HERE, ROOT

sys.path.insert(0, str(ROOT))
from compass import check_replay


def verify():
    subprocess.run([sys.executable, HERE / "test_search.py"], check=True, cwd=HERE)
    previous = subprocess.check_output(
        [sys.executable, HERE / "priors/history.py"], cwd=HERE
    )
    check_replay(
        json.loads(previous),
        json.loads((HERE / "priors/history.json").read_text()),
        "priors",
    )
    with TemporaryDirectory() as folder:
        scripts = {
            "search": "results",
            "census": "attention",
            "binary": "binary",
            "geometry/check": "geometry/results",
            "optical": "optical",
            "optical_field": "optical-field",
            "followup": "followup",
            "colors": "colors",
        }
        for script, expected in scripts.items():
            output = Path(folder) / "new.json"
            subprocess.run(
                [sys.executable, HERE / (script + ".py"), "--out", output],
                check=True,
                cwd=HERE,
            )
            check_replay(
                json.loads(output.read_text()),
                json.loads((HERE / (expected + ".json")).read_text()),
                expected,
            )
    print(
        "Verified the blind infrared field search, comparison sources, catalog matches, scan geometry, eclipse depths and four-band follow-up."
    )


if __name__ == "__main__":
    verify()
