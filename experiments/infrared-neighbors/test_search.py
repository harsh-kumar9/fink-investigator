"""Small adversarial cases for scan splitting and repeatability."""

import unittest
from search import score, visits
from archive import fields, separation, HERE
from sweep import fresh, sweep
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations


def row(t, scan, mag, **kw):
    return (
        dict(
            mjd=t,
            scan_id=scan,
            w1mpro=mag,
            w1snr=20,
            w1sigmpro=0.05,
            nb="1",
            moon_masked="00",
            cc_flags="0000",
            qual_frame=10,
        )
        | kw
    )


class ScanTests(unittest.TestCase):
    def test_overlap_and_quality(self):
        rows = [row(50000 + j / 15, j, 12) for j in range(5)]
        rows.append(row(50000.0001, 0, 14))
        rows.append(row(50000.4, 5, 13, moon_masked="10"))
        self.assertFalse(visits(rows))
        rows.append(row(50000.5, 6, 12))
        self.assertEqual(visits(rows)[0]["n"], 6)

    def test_reverse_check_cannot_pass(self):
        rows = [
            row(
                50000 + i * 180 + j / 15,
                (i, j),
                12 + (i == 9) * (0.4 if j % 2 == 0 else -0.45),
            )
            for i in range(10)
            for j in range(6)
        ]
        s = score(visits(rows))
        self.assertLess(s["reserved_mag"], 0)
        self.assertFalse(s["passed"])

    def test_check_uses_selection_dates(self):
        data = [dict(select=12.0, check=12.0) for _ in range(10)]
        data[1] = dict(select=12.4, check=12.06)
        data[2] = dict(select=12.1, check=12.6)
        self.assertFalse(score(data)["passed"])
        data[1]["check"] = 12.2
        self.assertTrue(score(data)["passed"])
        self.assertFalse(score(data[:-1])["passed"])


class SweepTests(unittest.TestCase):
    def test_disjoint_fields_and_reproducible_order(self):
        planned = json.loads((HERE / "next-fields.json").read_text())
        self.assertEqual(list(fresh().items()), list(planned.items()))
        centers = [
            v["center"] for v in list(fields().values()) + list(planned.values())
        ]
        self.assertTrue(
            all(separation(*a, b) >= 320 for a, b in combinations(centers, 2))
        )

    def test_different_pointings_cannot_reuse_receipts(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "plan.json"
            p.write_text("{}")
            with self.assertRaisesRegex(ValueError, "selection changed"):
                sweep(Path(folder), fresh())
            self.assertEqual(p.read_text(), "{}")


if __name__ == "__main__":
    unittest.main()
