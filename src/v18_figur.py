"""Abbildung zu V18: Konfigurationen je Ringgrösse in U' und in der Liste von Steinberger."""
import json

import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps

ps.setup()
v = json.load(open("../results/v17_m4.json"))["vergleich"]
rings = list(range(6, 17))
series = [("U' aus V17", "rings_U_prime"), ("Liste von Steinberger", "rings_U_2822"), ("in beiden Listen", "rings_common")]

fig, ax = plt.subplots(figsize=(8.6, 4.4))
w = 0.27
x = np.arange(len(rings))
for j, ((name, key), color) in enumerate(zip(series, ps.SERIES)):
    vals = [v[key].get(str(r), 0) for r in rings]
    # 2 px Abstand zwischen benachbarten Balken über einen weissen Rand.
    ax.bar(x + (j - 1) * w, vals, width=w, color=color, edgecolor=ps.SURFACE, linewidth=1.2, label=name, zorder=3)
    if j == 0:
        for xi, val in zip(x, vals):
            if val >= 600:
                ax.annotate(f"{val}", (xi - w, val), textcoords="offset points", xytext=(0, 4), ha="center",
                            fontsize=9, color=ps.TEXT)
ax.set_xticks(x)
ax.set_xticklabels([str(r) for r in rings])
ax.xaxis.grid(False)
ax.set_xlabel("Ringgrösse")
ax.set_ylabel("Konfigurationen")
ax.set_ylim(0, 2050)
ax.legend(loc="upper left")
fig.text(0.02, 0.975, f"Zwei unvermeidbare Mengen zu denselben Regeln: {v['U_prime']} und {v['U_2822']} Konfigurationen",
         ha="left", va="top", fontsize=12, fontweight="bold")
fig.text(0.02, 0.915, f"{v['common']} Konfigurationen stehen in beiden Listen", ha="left", va="top",
         fontsize=10, color=ps.TEXT2)
fig.subplots_adjust(top=0.84, left=0.1, right=0.98, bottom=0.13)
ps.save(fig, "../figures/v18_ringe")
