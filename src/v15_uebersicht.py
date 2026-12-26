"""Übersichtsabbildung: Endwert des LP je Modellstufe bei der grössten Ringschranke.

Liest die Endwerte aus den Ergebnisdateien von V12, V14 und V15. Für die Stufe
mit Stern-Orakel sind nur Schranken bekannt, sie erscheint als Intervall. Die
untere Schranke stammt aus V16.
"""
import json
from fractions import Fraction

import matplotlib.pyplot as plt

import plotstyle as ps


def final(path):
    return json.load(open(path))["final_optimum"]


def round0(path):
    return json.load(open(path))["rounds"][0]["optimum"]


STAGES = ["Typen\n(V5)", "Paarmuster\n(V12)", "grosse Naben\n(V14)", "Dreiecke\n(V15a)", "Sterne\n(V15b)"]
SERIES = {
    "eigenes Orakel": [round0("../results/v12_fast_K16.json"), final("../results/v12_fast_K16.json"),
                       final("../results/v14_own_K16.json"), final("../results/v15_a_own_K16.json"),
                       final("../results/v15_b_own_K16.json")],
    "eigenes Orakel und veröffentlichte Listen": [round0("../results/v12_pub_K12.json"),
                                                  final("../results/v12_pub_K12.json"),
                                                  final("../results/v14_pub_K16.json"),
                                                  final("../results/v15_a_pub_K16.json"),
                                                  final("../results/v15_b_pub_K16.json")],
}


def label(x):
    f = Fraction(x).limit_denominator(200)
    return str(f) if abs(float(f) - x) < 1e-9 else f"{x:.3f}".replace(".", ",")


def lower(variant):
    """Untere Schranke für die Stufe mit Stern-Orakel aus V16."""
    return json.load(open(f"../results/v16_grossnachbarn_{variant}_K16.json"))["lower_bound"]


LOWER = {"eigenes Orakel": lower("own"), "eigenes Orakel und veröffentlichte Listen": lower("pub")}

ps.setup()
fig, ax = plt.subplots(figsize=(8.8, 4.9))
xs = list(range(len(STAGES)))
for (name, vals), color, dy, dx in zip(SERIES.items(), ps.SERIES, (12, -17), (-0.09, 0.09)):
    ax.plot(xs, vals, marker="o", color=color, label=name, zorder=3)
    for x, v in zip(xs, vals):
        ax.annotate(label(v), (x, v), textcoords="offset points", xytext=(0, dy), ha="center",
                    fontsize=9, color=ps.TEXT)
    # Stufe mit Stern-Orakel: Der Wert liegt zwischen der unteren Schranke aus V16 und dem Wert der Sterne.
    xc = len(STAGES) + dx
    ax.plot([xc, xc], [LOWER[name], vals[-1]], color=color, linewidth=5, solid_capstyle="butt", zorder=3)
    ax.annotate(label(LOWER[name]), (xc, LOWER[name]), textcoords="offset points", xytext=(18 if dx > 0 else -18, -4),
                ha="center", fontsize=9, color=ps.TEXT)

ax.annotate("Wert liegt\nim Balken", (len(STAGES) + 0.24, 0.072), fontsize=9, color=ps.TEXT2, va="center", ha="left")
ax.axhline(0, color=ps.TEXT2, linewidth=1.2, zorder=2)
ax.annotate("0 wäre ein Beweis der Unvermeidbarkeit", (0, 0), textcoords="offset points", xytext=(0, 6),
            fontsize=9, color=ps.TEXT2)
ax.set_xticks(xs + [len(STAGES)])
ax.set_xticklabels(STAGES + ["Stern-Orakel\n(V15c, V16)"])
ax.set_xlim(-0.4, len(STAGES) + 1.0)
ax.set_ylim(-0.02, 0.36)
ax.set_yticks([0, 0.1, 0.2, 0.3])
ax.set_yticklabels(["0", "0,1", "0,2", "0,3"])
ax.xaxis.grid(False)
ax.set_ylabel("Endwert des LP")
ax.legend(loc="upper right", title="Quelle der verbotenen Scheiben", alignment="left")
fig.text(0.02, 0.975, "Endwert je Modellstufe: Jede Verfeinerung senkt den Wert, null erreicht das Modell nicht",
         ha="left", va="top", fontsize=12, fontweight="bold")
fig.text(0.02, 0.915, "Ringschranke 16 (Listen in V12: Ringschranke 12)", ha="left", va="top",
         fontsize=10, color=ps.TEXT2)
fig.subplots_adjust(top=0.84, left=0.09, right=0.98, bottom=0.13)
ps.save(fig, "../figures/v15_modellstufen_K16")
