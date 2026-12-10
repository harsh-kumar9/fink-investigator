"""Show which parts of the binary orbit the two surveys sampled and test its timing."""

import argparse
from datetime import date
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from coverage import tess_flux
from measure import HERE, load
from eclipse import BINARY, phot, P
from transfer import bjd_from_hjd


def plot(out):
    timing = json.loads((HERE / "timing.json").read_text())
    eph = timing["ephemeris"]
    case, pre, full = load(BINARY)
    cutoff = date.fromisoformat(
        json.loads((HERE / "results.json").read_text())[BINARY]["training_through"]
    )
    epoch = eph["cycle_zero_bjd_tdb"]
    period = eph["period_days"]

    def phase(t):
        return ((t - epoch) / period + 0.20) % 1 - 0.20

    f, (top, bottom) = plt.subplots(
        2, 1, figsize=(7.1, 6.5), gridspec_kw={"height_ratios": [1.5, 1]}
    )
    f.subplots_adjust(left=0.14, right=0.97, top=0.82, bottom=0.1, hspace=0.57)
    f.text(
        0.14,
        0.965,
        "CSS J081641.0+102032",
        fontsize=18,
        weight="bold",
        ha="left",
        va="top",
    )
    f.text(
        0.14,
        0.90,
        "TESS resolves two unequal eclipses every 6.981 days.",
        fontsize=11,
        ha="left",
    )
    xy = np.concatenate(
        [np.column_stack([phase(t), y]) for s, t, y, c in tess_flux(case)]
    )
    edges = np.linspace(-0.20, 0.80, 251)
    bins = np.digitize(xy[:, 0], edges)
    med = [np.median(xy[bins == k, 1]) for k in range(1, len(edges))]
    q = np.array(
        [np.quantile(xy[bins == k, 1], [0.1, 0.9]) for k in range(1, len(edges))]
    )
    xx = (edges[:-1] + edges[1:]) / 2
    top.fill_between(xx, q[:, 0], q[:, 1], color="#b7d7eb", alpha=0.8, lw=0)
    top.plot(xx, med, lw=1.8, color="#0c4e75", label="TESS median", zorder=4)
    for b, color in [("r", "#af5537"), ("g", "#3c915e")]:
        tt, yy = phot(full[b], [d for d in full[b] if d > cutoff])
        tr, fy = phot(pre[b], [d for d in pre[b] if d <= cutoff])
        top.scatter(
            phase(bjd_from_hjd(tt, case)),
            yy / np.quantile(fy, 0.85),
            s=8,
            alpha=0.7,
            color=color,
            label=f"Later ZTF {b}",
            lw=0,
        )
    top.set(
        xlim=(-0.2, 0.8),
        ylim=(0.18, 1.10),
        ylabel="Relative flux",
        xlabel="Orbital phase from primary eclipse",
    )
    top.legend(loc="lower right", frameon=False, fontsize=9, ncols=1)
    top.text(0.5, 0.64, "Secondary", ha="center", fontsize=9, color="#0c4e75")
    rows = [r for r in eph["events"] if r["raw_3x3"]["0.5"]]
    n = np.array([r["cycle"] for r in rows])
    t = np.array([r["raw_3x3"]["0.5"]["bjd_tdb"] for r in rows])
    early = np.array([r["sector"] in eph["early_sectors"] for r in rows])
    colors = ["#9b4b2c", "#43739b", "#357c58"]
    for (name, p, marker), color in zip(
        [
            ("Catalina", P, "o"),
            ("Two TESS sectors", eph["early_period"], "D"),
            ("Gaia", timing["heldout_ztf"]["gaia"]["period"], "^"),
        ],
        colors,
    ):
        origin = np.mean(t[early] - p * n[early])
        err = (t - origin - p * n) * 1440
        bottom.scatter(
            n, err, color=color, marker=marker, s=20, label=name, alpha=0.85, lw=0.3
        )
    bottom.axhline(0, lw=0.6, color="#555", zorder=0)
    bottom.axvline((max(n[early]) + min(n[~early])) / 2, lw=1, ls="--", color="#808080")
    bottom.set(
        xlabel="Primary eclipse cycle",
        ylabel="Observed − predicted\n(minutes)",
        ylim=(-55, 155),
    )
    bottom.legend(frameon=False, loc="upper left", fontsize=9)
    for a in (top, bottom):
        a.grid(axis="y", color="#e0e0e0", lw=0.55)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
    f.savefig(out, dpi=175)
    plt.close(f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "eclipse.png")
    plot(p.parse_args().out)
