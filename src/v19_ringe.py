"""Abbildung zu V19: Konfigurationen je Ringgrösse in den drei unvermeidbaren Mengen."""
import json

import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps

ps.setup()
v17 = json.load(open("../results/v17_m4.json"))["vergleich"]
v19 = json.load(open("../results/v19_s5_final.json"))["vergleich"]
rings = list(range(10, 17))
# Farben wie in der Abbildung zu V18: U' blau, Steinberger orange. U'' erhält eine eigene Farbe.
series = [("U' aus V17, 42 Regeln", v17["rings_U_prime"], ps.SERIES[0]),
          ("Liste von Steinberger, 42 Regeln", v17["rings_U_2822"], ps.SERIES[1]),
          ("U'' aus V19, 135 Regeln", v19["rings_U_prime"], ps.SERIES[3])]

fig, ax = plt.subplots(figsize=(8.6, 4.6))
w = 0.27
x = np.arange(len(rings))
for j, (name, data, color) in enumerate(series):
    vals = [data.get(str(r), 0) for r in rings]
    ax.bar(x + (j - 1) * w, vals, width=w, color=color, edgecolor=ps.SURFACE, linewidth=1.2, label=name, zorder=3)
    # Beschriftet werden nur die beiden grössten Ringe, weil dort der Unterschied liegt.
    for xi, r, val in zip(x, rings, vals):
        if r >= 15:
            ax.annotate(f"{val}", (xi + (j - 1) * w, val), textcoords="offset points", xytext=(0, 4), ha="center",
                        fontsize=9, color=ps.TEXT)
ax.set_xticks(x)
ax.set_xticklabels([str(r) for r in rings])
ax.xaxis.grid(False)
ax.set_xlabel("Ringgrösse (Ring 6 bis 9: je Liste 22 Konfigurationen, nicht gezeigt)")
ax.set_ylabel("Konfigurationen")
ax.set_ylim(0, 2650)
ax.legend(loc="upper left")
fig.text(0.02, 0.975, "Die Liste aus V19 enthält keine Konfiguration mit Ring 16", ha="left", va="top",
         fontsize=12, fontweight="bold")
fig.text(0.02, 0.915, f"Grösse der Listen: {v17['U_prime']}, {v17['U_2822']} und {v19['U_prime']} Konfigurationen",
         ha="left", va="top", fontsize=10, color=ps.TEXT2)
fig.subplots_adjust(top=0.84, left=0.1, right=0.98, bottom=0.14)
ps.save(fig, "../figures/v19_ringe")
