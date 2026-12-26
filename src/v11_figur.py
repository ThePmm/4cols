"""Abbildung zu V11: kleinstes Verhältnis A_(j+1)/A_j je Schritt und Ringgrösse."""
import json
from fractions import Fraction

import matplotlib.pyplot as plt

import plotstyle as ps

ps.setup()
data = json.load(open("../results/v11_stufen.json"))

fig, ax = plt.subplots(figsize=(7.2, 4.2))
for color, k in zip(ps.SERIES, ("6", "7", "8")):
    js = sorted(int(j) for j in data[k])
    vals = [float(Fraction(data[k][str(j)]["min_ratio"])) for j in js]
    ax.plot(js, vals, marker="o", color=color, label=f"Ring {k}", zorder=3)

ax.axhline(0.5, color=ps.TEXT2, linewidth=1.5, linestyle=(0, (6, 4)), zorder=2)
ax.text(8.85, 0.545, "nötig für die schrittweise Fassung: 1/2", va="bottom", ha="right", fontsize=9, color=ps.TEXT2)

# Direkte Beschriftung nur für den grössten Ring, die Werte der anderen stehen in der Notiz.
k8 = data["8"]
for j in sorted(int(j) for j in k8):
    if j == 7:
        continue
    v = Fraction(k8[str(j)]["min_ratio"])
    ax.annotate(str(v), (j, float(v)), textcoords="offset points", xytext=(-6, -14), ha="right",
                fontsize=9, color=ps.TEXT)

ax.set_yscale("log", base=2)
ax.set_yticks([1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 32])
ax.set_yticklabels(["1/2", "1/4", "1/8", "1/16", "1/32"])
ax.set_ylim(1 / 40, 0.8)
ax.set_xlim(1.6, 8.9)
ax.set_xticks(range(2, 8))
ax.xaxis.grid(False)
ax.set_xlabel("Schritt j: Der neue Knoten erhält seine (j+1)-te Kante")
ax.set_ylabel("kleinstes Verhältnis A(j+1) / A(j)")
ax.legend(loc="lower left", ncol=3, handlelength=1.6, columnspacing=1.4)
fig.text(0.02, 0.98, "Einzelne Kanten kosten mehr als die Hälfte der Färbungen", ha="left", va="top",
         fontsize=12, fontweight="bold")
fig.subplots_adjust(top=0.88, left=0.12, right=0.97)
ps.save(fig, "../figures/v11_stufen")
