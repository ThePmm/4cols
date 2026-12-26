"""V12: Abbildungen aus results/v12_fast_K*.json und den Vergleichsläufen.

Aufruf: python3 v12_figures.py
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
    f = Fraction(x).limit_denominator(5000)
    return str(f) if abs(float(f) - x) < 1e-9 else f"{x:.4f}".replace(".", ",")


def fig_rounds(fast):
    """Optimum gegen Runde, eine Linie je Ringschranke."""
    ks = [k for k in (9, 10, 11, 12) if k in fast]
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    ends = []
    for i, k in enumerate(ks):
        r = fast[k]["rounds"]
        xs = [e["round"] for e in r]
        ys = [e["optimum"] for e in r]
        ax.plot(xs, ys, color=ps.SERIES[i], marker="o", label=f"Ring ≤ {k}", zorder=3 + len(ks) - i)
        ends.append((xs[-1], ys[-1], k))
    xmax = max(e[0] for e in ends)
    ax.set_xlim(-0.3, xmax + 2.4)
    ax.set_ylim(0, 0.42)
    ax.set_xticks(range(0, xmax + 1))
    ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    ax.set_yticklabels(["0", "0,1", "0,2", "0,3", "0,4"])
    ax.set_xlabel("Runde des Schnittebenenverfahrens")
    ax.set_ylabel("Optimum des LP")
    ax.grid(axis="x", visible=False)
    # Endwerte direkt beschriften. Fast gleiche Endwerte werden untereinander gesetzt.
    ends.sort(key=lambda e: -e[1])
    last = None
    for x, y, k in ends:
        yy = y if last is None or last - y > 0.024 else last - 0.024
        last = yy
        ax.text(x + 0.25, yy, f"Ring ≤ {k}: {frac(y)}", fontsize=9, color=ps.TEXT, va="center", ha="left")
    ax.legend(loc="upper right", ncol=4, fontsize=9, bbox_to_anchor=(1.0, 1.0))
    ax.set_title("Optimum je Runde: Die Schnitte senken den Wert, er bleibt positiv", fontsize=10.5, pad=12)
    ps.save(fig, "../figures/v12_runden")


def fig_bound(fast, pub):
    """Endwert gegen Ringschranke."""
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    ks = list(fast)
    series = [
        ("vor den Paar-Schnitten (Runde 0)", ks, [fast[k]["rounds"][0]["optimum"] for k in ks]),
        ("Endwert mit Paar-Schnitten des eigenen Orakels", ks, [fast[k]["final_optimum"] for k in ks]),
    ]
    if pub:
        pk = list(pub)
        series.append(("Endwert mit den veröffentlichten Listen als zweiter Quelle", pk,
                       [pub[k]["final_optimum"] for k in pk]))
    for i, (name, xs, ys) in enumerate(series):
        ax.plot(xs, ys, color=ps.SERIES[i], marker="o", label=name, zorder=6 - i)
    # Referenzlinie: untere Schranke des Modells.
    ax.axhline(1 / 6, color=ps.TEXT2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=2)
    ax.text(max(ks) + 0.5, 1 / 6 - 0.012, "untere Schranke des Modells: 1/6", fontsize=9, color=ps.TEXT2,
            ha="right", va="top")
    fin = series[1]
    for x, y in zip(fin[1], fin[2]):
        if x in (6, 8, 9):
            ax.annotate(frac(y), xy=(x, y), xytext=(-8, -8), textcoords="offset points", fontsize=9,
                        color=ps.TEXT, ha="right", va="top")
        elif x == 10:
            ax.annotate(frac(y), xy=(x, y), xytext=(8, 9), textcoords="offset points", fontsize=9,
                        color=ps.TEXT, ha="left", va="bottom")
    r0 = series[0]
    ax.annotate(frac(r0[2][-1]), xy=(r0[1][-1], r0[2][-1]), xytext=(0, 9), textcoords="offset points",
                fontsize=9, color=ps.TEXT, ha="center", va="bottom")
    ax.set_ylim(0, 0.74)
    ax.set_xlim(5.1, max(ks) + 0.6)
    ax.set_xticks(range(6, max(ks) + 1))
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_yticklabels(["0", "0,2", "0,4", "0,6"])
    ax.set_xlabel("Ringschranke K des Orakels")
    ax.set_ylabel("Optimum des LP")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right", fontsize=9)
    ax.set_title("Optimum gegen Ringschranke: Ab K = 12 ist die untere Schranke 1/6 erreicht", fontsize=10.5, pad=12)
    ps.save(fig, "../figures/v12_ringschranke")


if __name__ == "__main__":
    ps.setup()
    fast = load("v12_fast")
    pub = load("v12_pub")
    fig_rounds(fast)
    fig_bound(fast, pub)
    print("geschrieben: figures/v12_runden, figures/v12_ringschranke")
