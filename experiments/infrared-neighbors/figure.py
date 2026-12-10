"""Plot optical and infrared measurements on their actual observing baselines."""

import json
from statistics import median
from datetime import date
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / (name + ".json")).read_text())


def year(d):
    t = date.fromisoformat(d)
    return t.year + (t - date(t.year, 1, 1)).days / 365.25


def run():
    (name,) = read("results")["admitted"]
    infrared = read("followup")[name]
    optical = read("optical-field")
    fig, (a, b, c) = plt.subplots(
        3, 1, figsize=(6.3, 8.0), height_ratios=(1, 1, 0.86), layout="constrained"
    )
    for band, color, shape in [("W1", "#50418c", "o"), ("W2", "#ce6324", "s")]:
        rows = infrared[band]["relaxed"]
        base = median(r["mag"] for r in rows if "2018" <= r["date"][:4] <= "2020")
        a.plot(
            [year(r["date"]) for r in rows],
            [r["mag"] - base for r in rows],
            color=color,
            marker=shape,
            ms=4,
            lw=1.3,
            label=band,
        )
    a.set_title(
        "J224136.29−125344.6 faded in both infrared bands",
        weight="bold",
        loc="left",
        fontsize=12,
    )
    a.legend(frameon=False, ncol=2, loc="upper right")
    a.set_xlim(2014, 2025.1)
    a.set_ylim(0.9, -0.32)
    for field, offset in [("392", -0.07), ("393", 0.07)]:
        for band, color, shape in [("g", "#007b68", "o"), ("r", "#a63f42", "s")]:
            rs = optical[field + band]["nights"]
            yearly = {
                y: [t - s for d, (t, s) in rs.items() if d.startswith(str(y))]
                for y in range(2018, 2026)
            }
            base = median(m for y, v in yearly.items() if 2018 <= y <= 2020 for m in v)
            b.plot(
                [y + offset for y in yearly],
                [median(v) - base for v in yearly.values()],
                marker=shape,
                ms=5,
                lw=1.15,
                ls="-" if field == "392" else "--",
                color=color,
                mfc=color if field == "392" else "white",
                label=f"{band}  {field}",
            )
    b.set_title(
        "Optical light fell most in the green band",
        weight="bold",
        loc="left",
        fontsize=12,
    )
    b.legend(frameon=False, ncol=2, loc="upper right", fontsize=9)
    b.set_xlim(2017.65, 2025.4)
    b.set_ylim(0.53, -0.20)
    b.xaxis.set_major_locator(MultipleLocator(1))
    for ax in (a, b):
        ax.set_ylabel("Fading (mag)")
        ax.axhline(0, color="#8893a4", ls=":", lw=1, zorder=-2)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=0.18)
        ax.spines[["top", "right"]].set_visible(False)
    colors = read("colors")
    v = [colors["w1_minus_w2"][name]["delta"]] + [
        colors["g_minus_r"][f]["relative"]["delta"] for f in ["392", "393"]
    ]
    c.set_title(
        "Color changes from 2018–20 to 2022–24", weight="bold", fontsize=12, loc="left"
    )
    c.barh([2, 1, 0], v, height=0.55, color=["#50418c", "#007b68", "#007b68"])
    c.set_yticks([2, 1, 0], ["W1 − W2", "g − r  392", "g − r  393"])
    for j, n in enumerate(v):
        c.text(
            n + (0.009 if n > 0 else -0.009),
            2 - j,
            f"{n:+.3f}",
            ha="left" if n > 0 else "right",
            va="center",
            fontsize=10,
        )
    c.axvline(0, color="#768494", lw=1)
    c.set_xlim(-0.316, 0.261)
    c.set_xlabel("Bluer    ←    Change in color (mag)    →    Redder")
    c.spines[["top", "left", "right"]].set_visible(False)
    c.tick_params(axis="y", length=0)
    fig.savefig(HERE / "fading.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    run()
