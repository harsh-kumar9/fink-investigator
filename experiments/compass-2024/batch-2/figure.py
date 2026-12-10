"""Plot the eruption and the late same-filter brightening on original ZTF images."""

import json
from pathlib import Path
from datetime import datetime, timedelta
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.dates import DateFormatter, DayLocator

HERE = Path(__file__).resolve().parent
STYLE = {"g": ("#176b62", "o"), "r": ("#bc4523", "s"), "i": ("#594197", "D")}


def run():
    rows = json.loads((HERE / "results/frames.json").read_text())["measurements"]
    catalog = json.loads((HERE / "results/direct-check.json").read_text())["filters"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.0, 6.4), layout="constrained")
    for band, (color, shape) in STYLE.items():
        v = [r for r in rows if r["band"] == band and r["status"] == "measured"]
        good = [r for r in v if r["mag"] is not None]
        a.errorbar(
            [datetime.fromisoformat(r["date"]) for r in good],
            [r["mag"] for r in good],
            yerr=[r["magerr"] for r in good],
            label=band,
            fmt=shape,
            ms=5,
            color=color,
            capsize=2,
        )
        for r in v:
            if r["mag"] is None:
                a.plot(
                    datetime.fromisoformat(r["date"]),
                    r["five_sigma_limit"],
                    "v",
                    ms=5,
                    color=color,
                    markerfacecolor="white",
                )
        late = [r for r in v if r["date"] >= "2024-05-14"]
        b.errorbar(
            [int(r["date"][-2:]) for r in late],
            [r["flux"] for r in late],
            yerr=[r["error"] for r in late],
            fmt=shape,
            ms=6,
            color=color,
            capsize=3,
            label=band,
        )
        visits = [
            t for t in catalog[band]["visits"].values() if t["date"] >= "2024-05-14"
        ]
        flux = [10 ** (0.4 * (23.9 - t["mag"])) for t in visits]
        b.errorbar(
            [int(t["date"][-2:]) + 0.17 for t in visits],
            flux,
            yerr=[f * 0.921034 * t["error"] for f, t in zip(flux, visits)],
            fmt=shape,
            ms=5,
            color=color,
            mfc="white",
            capsize=2,
            alpha=0.9,
        )
    a.set_title("ROTSE3 J100932 erupted in April 2024", loc="left", weight="bold")
    a.set_ylabel("Apparent magnitude")
    a.invert_yaxis()
    a.xaxis.set_major_locator(DayLocator(bymonthday=[1, 8, 15, 22]))
    a.xaxis.set_major_formatter(DateFormatter("%b %d"))
    a.legend(
        ncol=3, frameon=False, loc="upper right", handletextpad=0.15, columnspacing=0.8
    )
    a.text(0.98, 0.045, "▽  5σ limit", transform=a.transAxes, ha="right", fontsize=9)
    a.set_ylim(21.5, 13.55)
    a.axvspan(
        datetime(2024, 5, 13, 12), datetime(2024, 5, 22, 12), color="#edf1f6", zorder=-1
    )
    ir = json.loads((HERE / "results/infrared-field.json").read_text())
    first, last = [
        datetime(1858, 11, 17) + timedelta(days=t) for t in ir["w1_mjd_range"]
    ]
    a.axvspan(first, last, color="#dcaf4b", alpha=0.30, linewidth=0, zorder=-1)
    a.text(
        0.46,
        0.14,
        "NEOWISE W1",
        color="#79500b",
        transform=a.transAxes,
        ha="right",
        fontsize=9,
        weight="bold",
    )
    b.set_title("Light returned after the sharp decline", loc="left", weight="bold")
    b.set_xticks(range(14, 23))
    b.set_xlim(13.55, 22.55)
    b.set_ylim(0, 310)
    b.set_xlabel("May 2024  ·  UTC day")
    b.set_ylabel("Flux (µJy)")
    b.text(
        0.035,
        0.78,
        "Filled   Aperture\nOpen   ZTF catalog",
        transform=b.transAxes,
        fontsize=9,
        va="top",
    )
    b.legend(
        ncol=3, frameon=False, loc="upper left", handletextpad=0.15, columnspacing=0.8
    )
    for ax in (a, b):
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(HERE / "results/rotse.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    run()
