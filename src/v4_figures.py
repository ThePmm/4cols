"""V4: Abbildungen.

Aufruf: python3 v4_figures.py
Eingabe: results/v4_reducibility.json, results/v4_reducibility_k10.json,
         results/v4_pseudo.json, results/v4_rays.json
Ausgabe: figures/v4_stufen, figures/v4_pseudo_grad5, figures/v4_pseudo_kante55,
         figures/v4_strahlen (je .svg und .png)
"""
import json
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps
from configs import free_completion, named_examples
from ringlib import ring_types

FIG = "../figures/"


def fig_stufen():
    d = json.load(open("../results/v4_reducibility.json"))
    # Ring 10 stammt aus dem getrennten Lauf, dort sind nur die Stufen (S) und (B) gerechnet.
    k10 = json.load(open("../results/v4_reducibility_k10.json"))["summary"]
    star = set()
    if k10["gerechnet"] == k10["gesamt_im_zensus"]:
        d["summary"]["10"] = {"S": k10["S"], "nur B": k10["nur B"], "nur P": 0,
                              "keine": k10["keine"], "gesamt": k10["gerechnet"]}
        star.add(10)
    ks = sorted(int(k) for k in d["summary"])
    classes = ["S", "nur B", "nur P", "keine"]
    labels = {"S": "mengenbasiert reduzierbar (S)", "nur B": "nur über Kempe-Kegel (B)",
              "nur P": "nur mit NC-Raum (P)", "keine": "auf keiner Stufe reduzierbar"}
    colors = {"S": ps.SERIES[0], "nur B": ps.SERIES[1], "nur P": ps.SERIES[2], "keine": ps.EDGE}
    fig, ax = plt.subplots(figsize=(7.6, 0.62 * len(ks) + 0.6))
    y = np.arange(len(ks))[::-1]
    left = np.zeros(len(ks))
    totals = np.array([d["summary"][str(k)]["gesamt"] for k in ks])
    for c in classes:
        vals = np.array([d["summary"][str(k)][c] for k in ks]) / totals * 100
        ax.barh(y, vals, left=left, height=0.5, color=colors[c], edgecolor=ps.SURFACE,
                linewidth=2, label=f"{labels[c]}: {sum(d['summary'][str(k)][c] for k in ks)}")
        left += vals
    for yi, k in zip(y, ks):
        s = d["summary"][str(k)]
        share = s["S"] / s["gesamt"] * 100
        ax.text(share / 2, yi, f"{s['S']}", ha="center", va="center", color="#ffffff", fontsize=9)
        if s["keine"]:
            ax.text(share + (100 - share) / 2, yi, f"{s['keine']}", ha="center", va="center",
                    color=ps.TEXT, fontsize=9)
        ax.text(101.5, yi, f"{s['gesamt']} Konfig.", ha="left", va="center", color=ps.TEXT2, fontsize=9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"Ring {k}" + ("*" if k in star else "") for k in ks])
    if star:
        fig.text(0.125, -0.19, "* Ring 10: nur die Stufen (S) und (B) gerechnet.", fontsize=8.5,
                 color=ps.TEXT2, ha="left")
    ax.set_xlim(0, 100)
    ax.set_xlabel("Anteil der Konfigurationen in Prozent")
    ax.set_title("Drei Stufen der Reduzierbarkeit entscheiden im Zensus gleich")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=9)
    ps.save(fig, FIG + "v4_stufen")


def draw_ring(ax, cx, cy, t, r=0.32):
    k = len(t)
    pts = [(cx + r * np.cos(np.pi / 2 + 2 * np.pi * j / k), cy + r * np.sin(np.pi / 2 + 2 * np.pi * j / k))
           for j in range(k)]
    for j in range(k):
        a, b = pts[j], pts[(j + 1) % k]
        ax.plot([a[0], b[0]], [a[1], b[1]], color=ps.EDGE, linewidth=1.2, zorder=1,
                solid_capstyle="round")
    for (x, y), c in zip(pts, t):
        ax.scatter([x], [y], s=150, c=ps.MAPCOL[c], edgecolors=ps.SURFACE, linewidths=1.5, zorder=3)
        ax.text(x, y, str(c + 1), ha="center", va="center", fontsize=6.5, zorder=4,
                color=ps.TEXT if c in (1, 2) else "#ffffff")


def fig_pseudo(name, fname, title, cols):
    d = json.load(open("../results/v4_pseudo.json"))
    info = next(e for e in d["named"] if e["name"] == name)
    sol = info.get("unique_solution") or info["min_support_solution"]
    core, gamma = next((c, g) for n, c, g in named_examples() if n == name)
    comp = free_completion(core, gamma)
    types = ring_types(comp.k)
    nv = comp.nvec()
    key = lambda t: "".join(map(str, t))
    upper = [t for t in types if key(t) in sol]
    lower = [t for t, n in zip(types, nv) if n > 0]
    rest = [t for t, n in zip(types, nv) if n == 0 and key(t) not in sol]
    groups = [("Träger der Pseudo-Lösung (setzt sich nicht in die Konfiguration fort)", upper, "w"),
              ("Phi(K): setzt sich in die Konfiguration fort, Gewicht 0", lower, "n")]
    if rest:
        groups.append(("Setzt sich nicht fort, von den Kempe-Bedingungen ausgeschlossen, Gewicht 0",
                       rest, "x"))
    rows_needed = sum(-(-len(g[1]) // cols) for g in groups)
    fig, ax = plt.subplots(figsize=(cols * 1.25 + 0.4, rows_needed * 1.3 + 0.55 * len(groups) + 0.3))
    y = 0.0
    for label, lst, weighted in groups:
        ax.text(-0.5, y + 0.62, label, ha="left", va="center", fontsize=9.5, color=ps.TEXT,
                fontweight="bold")
        for j, t in enumerate(lst):
            cx, cy = (j % cols) * 1.0, y - (j // cols) * 1.15
            draw_ring(ax, cx, cy, t)
            txt = {"w": sol.get(key(t), ""), "n": f"{int(nv[types.index(t)])} Forts.", "x": "0"}[weighted]
            ax.text(cx, cy - 0.52, txt, ha="center", va="center", fontsize=8.5,
                    color=ps.TEXT if weighted == "w" else ps.TEXT2)
        y -= (-(-len(lst) // cols)) * 1.15 + 0.55
    ax.set_xlim(-0.6, cols - 0.4)
    ax.set_ylim(y + 0.95, 0.95)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, loc="left")
    ps.save(fig, FIG + fname)


def fig_strahlen():
    d = json.load(open("../results/v4_rays.json"))
    cone = next(c for c in d["cones"] if c["k"] == 6)
    sizes = [sum(1 for x in r if x) for r in cone["ray_list"]]
    vals, counts = np.unique(sizes, return_counts=True)
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.bar(vals, counts, width=0.55, color=ps.SERIES[0])
    for v, c in zip(vals, counts):
        ax.text(v, c + 1.2, str(int(c)), ha="center", va="bottom", fontsize=9, color=ps.TEXT)
    ax.set_xticks(range(int(vals.min()), int(vals.max()) + 1))
    ax.set_xlabel("Trägergrösse (Anzahl Ringtypen mit positivem Wert, von 31)")
    ax.set_ylabel("Anzahl Extremstrahlen")
    ax.set_title(f"Kempe-Kegel für den 6-Ring: {len(sizes)} Extremstrahlen nach Trägergrösse")
    ax.grid(axis="x", visible=False)
    ax.set_ylim(0, counts.max() * 1.15)
    ps.save(fig, FIG + "v4_strahlen")


if __name__ == "__main__":
    ps.setup()
    fig_stufen()
    fig_pseudo("Knoten Grad 5", "v4_pseudo_grad5",
               "Pseudo-Lösung für den Knoten vom Grad 5 (einzige Lösung im Kegel)", 5)
    fig_pseudo("Kante 5-5", "v4_pseudo_kante55",
               "Pseudo-Lösung für die Kante 5-5 (einzige Lösung im Kegel)", 8)
    fig_strahlen()
    print("Abbildungen geschrieben")
