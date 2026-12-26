"""V15: Abbildung «Endwert je Modellstufe» für eine feste Ringschranke und beide Quellen.

Aufruf: python3 v15_figures.py [K]

Die Stufen V5 bis V15b haben einen Endwert. Für V15c gibt es nur Schranken: Die
obere Schranke ist der Endwert von V15b. Die untere Schranke ist der grösste Wert
des Stern-LP mit Stern-Orakel über die gerechneten Typmengen. Die Abbildung zeigt
V15c deshalb als Intervall.
"""
from fractions import Fraction
import json
import os
import sys

import matplotlib.pyplot as plt

import plotstyle as ps

STAGES = ["V5\nTypen", "V12\nPaarmuster", "V14\ngrosse Naben", "V15a\nDreiecke", "V15b\nSterne", "V15c\nStern-Orakel"]


def frac(x):
    f = Fraction(x).limit_denominator(2000)
    return str(f) if abs(float(f) - x) < 1e-9 else f"{x:.4f}".replace(".", ",")


def final(name):
    path = f"../results/{name}.json"
    return json.load(open(path))["final_optimum"] if os.path.exists(path) else None


def stage_c(variant, k):
    """Untere und obere Schranke für Stufe c. Die untere Schranke stammt aus den konvergierten
    Läufen des Stern-LP auf Typmengen und ist mindestens 0 wert, wenn eine Typmenge den Typ
    (6; 6,6,6,6,6,6) enthält."""
    upper = final(f"v15_b_{variant}_K{k}")
    lower = None
    for tag in ("c", "cu", "cn"):
        path = f"../results/v15_{tag}_{variant}_K{k}.json"
        if os.path.exists(path):
            r = json.load(open(path))
            if r["converged"]:
                lower = r["final_optimum"] if lower is None else max(lower, r["final_optimum"])
    return lower, upper


def fig_stages(k):
    v5 = json.load(open("../results/v5_results.json"))["models"][0]["stages"]
    v5k = next(s["optimum"] for s in v5 if s["k_max"] == k)
    data = {
        "eigenes Orakel": [v5k, final(f"v12_fast_K{k}"), final(f"v14_own_K{k}"), final(f"v15_a_own_K{k}"),
                           final(f"v15_b_own_K{k}")],
        "eigenes Orakel und veröffentlichte Listen": [None, final(f"v12_pub_K{k}"), final(f"v14_pub_K{k}"),
                                                       final(f"v15_a_pub_K{k}"), final(f"v15_b_pub_K{k}")],
    }
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    for i, (name, vals) in enumerate(data.items()):
        xs = [j for j, v in enumerate(vals) if v is not None]
        ys = [vals[j] for j in xs]
        ax.plot(xs, ys, color=ps.SERIES[i], marker="o", linewidth=2.0, markersize=6.5, label=name, zorder=4)
        for j, y in zip(xs, ys):
            ax.annotate(frac(y), xy=(j, y), xytext=(0, 8), textcoords="offset points", fontsize=9, color=ps.TEXT,
                        ha="center", va="bottom")
        lower, upper = stage_c("own" if i == 0 else "pub", k)
        lo = 0.0 if lower is None else max(lower, 0.0)
        # Intervall für Stufe c: dicke Linie von der unteren zur oberen Schranke. Ein sehr
        # schmales Intervall bleibt über die Marke an der oberen Schranke sichtbar.
        ax.plot([5, 5], [lo, upper], color=ps.SERIES[i], linewidth=5.0, solid_capstyle="butt", zorder=4)
        ax.plot([5], [upper], color=ps.SERIES[i], marker="_", markersize=16, markeredgewidth=3.0,
                markeredgecolor=ps.SERIES[i], zorder=5)
        ax.plot([xs[-1], 5], [ys[-1], upper], color=ps.SERIES[i], linewidth=1.2, linestyle=(0, (2, 3)), zorder=3)
        dec = lambda v: f"{v:.4f}".replace(".", ",")
        text = f"{dec(lo)} bis {dec(upper)}" if lo > 0 else f"0 bis {dec(upper)}"
        ax.annotate(text, xy=(5, (lo + upper) / 2), xytext=(12, 0), textcoords="offset points", fontsize=9,
                    color=ps.TEXT, ha="left", va="center")
    ax.set_xticks(range(len(STAGES)))
    ax.set_xticklabels(STAGES, fontsize=9)
    ax.set_xlim(-0.4, 6.3)
    ax.set_ylim(0, 0.44)
    ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    ax.set_yticklabels(["0", "0,1", "0,2", "0,3", "0,4"])
    ax.set_xlabel("Modellstufe")
    ax.set_ylabel("Endwert des LP")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right", fontsize=9, title="Quelle der verbotenen Scheiben", title_fontsize=9)
    ax.set_title(f"Endwert je Modellstufe bei Ringschranke {k}: Die Stern-Bedingung senkt den Endwert wenig,\n"
                 "für das Stern-Orakel (V15c) sind nur Schranken bekannt", fontsize=10.5, pad=12)
    ps.save(fig, f"../figures/v15_modellstufen_K{k}")


if __name__ == "__main__":
    ps.setup()
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    fig_stages(k)
    print(f"geschrieben: figures/v15_modellstufen_K{k}")
