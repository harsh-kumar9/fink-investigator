"""Check flux contrasts against identical sky offsets and omitted calibration stars."""

import argparse
import io
import math
from pathlib import Path
from statistics import median
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from frames import HERE, FOLDER, POS, standards, late, pilot


def offsets(stars):
    sky = np.array([(float(r["ra"]), float(r["dec"])) for r in stars])
    coords = []
    for dx in range(-84, 85, 12):
        for dy in range(-84, 85, 12):
            if math.hypot(dx, dy) < 16:
                continue
            pos = (
                POS[0] + dx / 3600 / math.cos(math.radians(POS[1])),
                POS[1] + dy / 3600,
            )
            if all(math.hypot(*pilot.offsets(*pos, *pt)) >= 11 for pt in sky):
                coords.append(pos)
    return coords


def measure(row, stars, sky, radius):
    field, coord, idx = late.phot.star_list(stars, row, *POS, radius=95)
    with fits.open(io.BytesIO(late.image(row, False, POS, FOLDER))) as h:
        data = h[0].data.astype(float)
        wcs = WCS(h[0].header)

        def counts(pos):
            return late.phot.aperture(
                data, *wcs.all_world2pix([pos], 0)[0], radius=radius
            )

        blank = {k: counts(pos) for k, pos in enumerate(sky)}
        blank = {k: v for k, v in blank.items() if v is not None}
        level = median(blank.values())
        zeros = {}
        for i in idx:
            value = counts(coord[i])
            if value is not None and value > level:
                zeros[field[i]["oid"]] = float(field[i]["meanmag"]) + 2.5 * math.log10(
                    value - level
                )
        if len(zeros) < 3:
            raise ValueError("Need three reference stars")
        scale = 10 ** (0.4 * (23.9 - median(zeros.values())))
        flux = counts(POS) - level
        leave_out = {
            key: flux
            * 10 ** (0.4 * (23.9 - median(z for k, z in zeros.items() if k != key)))
            for key in zeros
        }
        return (
            flux * scale,
            leave_out,
            {k: (v - level) * scale for k, v in blank.items()},
        )


def run():
    inv, _ = late.tables(False, POS, FOLDER, 2)
    out = {}
    for fid, band, visits in [
        (2, "r", ["20240515", "20240522"]),
        (3, "i", ["20240510", "20240514", "20240517", "20240520"]),
    ]:
        stars = standards(fid, False)
        sky = offsets(stars)
        series = {}
        for date in visits:
            (row,) = [
                r
                for r in inv
                if r["imgtypecode"] == "o"
                and r["filtercode"] == "z" + band
                and r["filefracday"].startswith(date)
            ]
            series[date] = row
        for radius in (2.5, 3.0, 4.0):
            estimates = [measure(row, stars, sky, radius) for row in series.values()]
            for d0, d1, a, b in zip(visits, visits[1:], estimates, estimates[1:]):
                delta = b[0] - a[0]
                ctrl = [b[2][k] - a[2][k] for k in sorted(a[2].keys() & b[2].keys())]
                omitted = {
                    k: b[1][k] - a[1][k] for k in sorted(a[1].keys() & b[1].keys())
                }
                out.setdefault(f"{band}_{d0}_{d1}", {})[str(radius)] = dict(
                    before=a[0],
                    after=b[0],
                    delta=delta,
                    omitted=omitted,
                    sky_pairs=len(ctrl),
                    sky_median=median(ctrl),
                    sky_scatter=late.phot.robust_scatter(ctrl),
                    sky_as_large=sum(abs(v) >= abs(delta) for v in ctrl),
                )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results/apertures.json")
    pilot.json_write(p.parse_args().out, run())
