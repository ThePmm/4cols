"""V14: Abbildung «Endwert gegen Ringschranke» im Vergleich mit V12.

Aufruf: python3 v14_figures.py
"""
from fractions import Fraction
import glob
import json
import re

import matplotlib.pyplot as plt

import plotstyle as ps


def load(prefix):
    out = {}
    for path in glob.glob(f"../results/{prefix}_K*.json"):
        m = re.search(r"_K(\d+)\.json$", path)
        out[int(m.group(1))] = json.load(open(path))
    return dict(sorted(out.items()))


def frac(x):
    f = Fraction(x).limit_denominator(2000)
    return str(f) if abs(float(f) - x) < 1e-9 else f"{x:.4f}".replace(".", ",")


def fig_bound():
    v12 = load("v12_fast")
    v12p = load("v12_pub")
    own = load("v14_own")
    pub = load("v14_pub")
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    # Mehrere Serien fallen streckenweise zusammen. Die Serien aus V12 liegen
    # unten und sind breiter gezeichnet, damit beide Farben sichtbar bleiben.
    series = [
        ("V12, eigenes Orakel", {k: v for k, v in v12.items() if k >= 9}, 4.2, 10.5, 3),
        ("V14, eigenes Orakel", own, 1.7, 5.5, 6),
        ("V12, eigenes Orakel und veröffentlichte Listen", v12p, 2.6, 8.0, 4),
        ("V14, eigenes Orakel und veröffentlichte Listen", pub, 2.0, 7.0, 5),
    ]
    for i, (name, data, lw, ms, z) in enumerate(series):
        ks = list(data)
        ax.plot(ks, [data[k]["final_optimum"] for k in ks], color=ps.SERIES[i], marker="o", label=name,
                linewidth=lw, markersize=ms, zorder=z)
    ax.axhline(1 / 6, color=ps.TEXT2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=2)
    ax.text(16.4, 1 / 6 + 0.008, "untere Schranke von V12: 1/6", fontsize=9, color=ps.TEXT2, ha="right", va="bottom")
    for data in (own, pub):
        k = max(data)
        y = data[k]["final_optimum"]
        ax.annotate(frac(y), xy=(k, y), xytext=(0, -9), textcoords="offset points", fontsize=9,
                    color=ps.TEXT, ha="center", va="top")
    ax.annotate("bis K = 11 gleich wie V12", xy=(10, own[10]["final_optimum"]), xytext=(12, 4),
                textcoords="offset points", fontsize=9, color=ps.TEXT2, ha="left", va="bottom")
    ax.set_ylim(0, 0.31)
    ax.set_xlim(8.6, 16.5)
    ax.set_xticks(range(9, 17))
    ax.set_yticks([0, 0.1, 0.2, 0.3])
    ax.set_yticklabels(["0", "0,1", "0,2", "0,3"])
    ax.set_xlabel("Ringschranke K des Orakels")
    ax.set_ylabel("Endwert des LP")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="lower left", fontsize=9)
    ax.set_title("Endwert gegen Ringschranke: Mit getypten grossen Naben fällt der Endwert unter 1/6",
                 fontsize=10.5, pad=12)
    ps.save(fig, "../figures/v14_ringschranke")


if __name__ == "__main__":
    ps.setup()
    fig_bound()
    print("geschrieben: figures/v14_ringschranke")
