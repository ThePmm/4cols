"""Abbildung zu V13: flache Konfigurationen auf dem Dreiecksgitter.

Gezeichnet werden die vier kleinsten Kerne aus results/v13_flach.json. Der Kern
ist gefüllt, der Ring offen. Die Statusfarbe steht nie allein, jede Tafel trägt
das Ergebnis zusätzlich als Text.
"""
import json
import math

import matplotlib.pyplot as plt

import plotstyle as ps
from v13_flach import NB, closure

ps.setup()
rows = json.load(open("../results/v13_flach.json"))[:4]


def xy(p):
    return (p[0] + 0.5 * p[1], math.sqrt(3) / 2 * p[1])


fig, axes = plt.subplots(1, 4, figsize=(11.0, 3.7))
for ax, r in zip(axes, rows):
    inner = [tuple(p) for p in r["I"]]
    core = closure(inner)
    ring = {(i + di, j + dj) for (i, j) in core for di, dj in NB} - core
    pts = core | ring
    for (i, j) in pts:
        for di, dj in NB[:3]:
            q = (i + di, j + dj)
            if q not in pts:
                continue
            # Kanten zwischen zwei Ringknoten gehören nur zum Graphen, wenn sie auf dem Ring liegen.
            if (i, j) in ring and q in ring:
                shared = [c for c in core if c in {((i + a), (j + b)) for a, b in NB}
                          and c in {((q[0] + a), (q[1] + b)) for a, b in NB}]
                if not shared:
                    continue
            a, b = xy((i, j)), xy(q)
            on_ring = (i, j) in ring and q in ring
            ax.plot([a[0], b[0]], [a[1], b[1]], color=ps.TEXT2 if on_ring else ps.EDGE,
                    linewidth=1.6 if on_ring else 1.0, zorder=1, solid_capstyle="round")
    cx = [xy(p) for p in core]
    rx = [xy(p) for p in ring]
    ax.scatter([p[0] for p in rx], [p[1] for p in rx], s=42, facecolor=ps.SURFACE,
               edgecolor=ps.TEXT2, linewidth=1.2, zorder=3)
    ax.scatter([p[0] for p in cx], [p[1] for p in cx], s=70, color=ps.SERIES[0],
               edgecolor=ps.SURFACE, linewidth=1.5, zorder=4)
    ok = r["d_reducible"]
    ax.set_title(f"{r['n']} Kernknoten, Ring {r['k']}", fontsize=10.5)
    ax.text(0.16, -0.02, "D-reduzierbar" if ok else "nicht D-reduzierbar",
            transform=ax.transAxes, va="center", ha="left", fontsize=9.5, color=ps.TEXT)
    ax.scatter([0.1], [-0.02], s=60, marker="o" if ok else "X", transform=ax.transAxes, clip_on=False,
               color=ps.STATUS["good"] if ok else ps.STATUS["critical"], zorder=5)
    # Gleicher Massstab in allen Tafeln, damit die Kerne vergleichbar bleiben.
    allp = [xy(p) for p in pts]
    mx = (min(p[0] for p in allp) + max(p[0] for p in allp)) / 2
    my = (min(p[1] for p in allp) + max(p[1] for p in allp)) / 2
    ax.set_xlim(mx - 3.0, mx + 3.0)
    ax.set_ylim(my - 3.0, my + 3.0)
    ax.set_aspect("equal")
    ax.axis("off")

fig.text(0.02, 0.965, "Flache Konfigurationen: Alle Kernknoten haben Grad 6", ha="left", va="top",
         fontsize=12, fontweight="bold")
fig.text(0.02, 0.895, "Gefüllte Knoten gehören zum Kern, offene zum Ring.", ha="left", va="top",
         fontsize=10, color=ps.TEXT2)
fig.subplots_adjust(left=0.02, right=0.98, top=0.76, bottom=0.08, wspace=0.04)
ps.save(fig, "../figures/v13_flach")
