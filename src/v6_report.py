"""V6: Auswertung und Abbildung zu results/v6_disks.json.

Schritt 1 fasst die Stichprobe je (Ringgrösse, Kernknoten) zusammen. Schritt 2
prüft für dicke, nicht D-reduzierbare Scheiben, ob eine Teilscheibe mit ein bis
drei Kernknoten weniger D-reduzierbar ist. Schritt 3 zeichnet die Abbildung.
"""
from __future__ import annotations

import itertools
import json

import numpy as np

import plotstyle as ps
from ringlib import NearTri, largest_consistent_subset
from v6_disks import K_REPORT_MAX, disk_of, phi_from_ops, shelling_ops


class DiskGraph:
    """Minimaler Ersatz für Triangulation, damit disk_of auf einer Scheibe arbeitet."""

    def __init__(self, g):
        self.tris = {tuple(sorted(t)) for t in g.tris}
        self.adj = g.adj
        self.n = g.n

    def deg(self, v):
        return len(self.adj[v])


def connected(S, adj):
    S = set(S)
    if not S:
        return False
    start = next(iter(S))
    seen = {start}
    stack = [start]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y in S and y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == len(S)


def has_reducible_subdisk(ops, max_remove=3):
    g = NearTri().apply([tuple(o) for o in ops])
    dg = DiskGraph(g)
    S = g.interior()
    for r in range(1, max_remove + 1):
        for rem in itertools.combinations(S, r):
            S2 = [v for v in S if v not in rem]
            if len(S2) < 2 or not connected(S2, g.adj):
                continue
            d = disk_of(dg, S2)
            if d is None:
                continue
            ring, tris = d
            if not 4 <= len(ring) <= K_REPORT_MAX:
                continue
            sh = shelling_ops(ring, tris)
            if sh is None:
                continue
            k, phi = phi_from_ops(sh[0])
            if not largest_consistent_subset(k, ~phi).any():
                return r
    return 0


def main():
    rows = json.load(open("../results/v6_disks.json"))
    # Jede Schälfolge nur einmal zählen. Isomorphe Scheiben mit verschiedener
    # Schälfolge bleiben getrennt, die Stichprobe ist also nicht frei von Dubletten.
    uniq = {}
    for r in rows:
        uniq.setdefault(json.dumps(r["ops"]), r)
    rows_u = list(uniq.values())
    print(f"{len(rows)} Stichproben, {len(rows_u)} verschiedene Schälfolgen")

    agg = {}
    for r in rows_u:
        a = agg.setdefault((r["k"], r["n_int"]), [0, 0, 0.0])
        a[0] += 1
        a[1] += r["d_reducible"]
        a[2] += r["phi"] / r["types"]

    # Übergang: kleinste Kernknotenzahl mit Anteil >= 0.5 je Ringgrösse.
    half = {}
    for k in sorted({k for k, _ in agg}):
        ns = sorted(n for kk, n in agg if kk == k and agg[(kk, n)][0] >= 5)
        half[k] = next((n for n in ns if agg[(k, n)][1] / agg[(k, n)][0] >= 0.5), None)
    print("kleinste Kernknotenzahl mit Anteil D-reduzierbar >= 0.5 je Ring:", half)

    fat = [r for r in rows_u if r["k"] - r["n_int"] <= 1]
    exc = [r for r in fat if not r["d_reducible"]]
    print(f"dicke Scheiben (k - n_int <= 1): {len(fat)}, davon nicht D-reduzierbar: {len(exc)}")
    legs = {}
    for r in exc:
        legs[r["max_legs"]] = legs.get(r["max_legs"], 0) + 1
    print("  Ausnahmen nach grösster Zahl von Ringnachbarn eines Kernknotens:", dict(sorted(legs.items())))
    sub = {0: 0, 1: 0, 2: 0, 3: 0}
    for r in exc:
        sub[has_reducible_subdisk(r["ops"])] += 1
    print("  Ausnahmen mit D-reduzierbarer Teilscheibe nach Entfernen von 1, 2, 3 Kernknoten:",
          {k: v for k, v in sub.items() if k}, "ohne Fund:", sub[0])

    thin = [r for r in rows_u if r["k"] - r["n_int"] >= 5]
    print(f"dünne Scheiben (k - n_int >= 5): {len(thin)}, davon D-reduzierbar: "
          f"{sum(r['d_reducible'] for r in thin)}")
    for diff in (4, 3, 2):
        band = [r for r in rows_u if r["k"] - r["n_int"] == diff]
        print(f"k - n_int = {diff}: {len(band)} Scheiben, D-reduzierbar "
              f"{sum(r['d_reducible'] for r in band) / max(1, len(band)):.3f}")

    summary = {
        "samples": len(rows),
        "distinct_ops": len(rows_u),
        "cells": [{"k": k, "n_int": n, "count": c, "share_d_reducible": d / c,
                   "mean_share_extendable": p / c} for (k, n), (c, d, p) in sorted(agg.items())],
        "half_point": half,
        "fat": len(fat),
        "fat_not_reducible": len(exc),
        "fat_exceptions_by_max_legs": legs,
        "fat_exceptions_with_reducible_subdisk": {str(k): v for k, v in sub.items()},
    }
    json.dump(summary, open("../results/v6_summary.json", "w"), indent=1)

    # Abbildung: Anteil D-reduzierbarer Scheiben in der Ebene (Ring, Kernknoten).
    ps.setup()
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle

    ks = list(range(6, K_REPORT_MAX + 1))
    n_max = 12
    cmap = LinearSegmentedColormap.from_list("seq", ps.SEQ)
    fig, ax = plt.subplots(figsize=(7.6, 5.6))
    fig.subplots_adjust(top=0.86)

    def fmt(share):
        if share == 0:
            return "0"
        if share == 1:
            return "1"
        if share > 0.995:
            return ">.99"
        if share < 0.005:
            return "<.01"
        return f"{share:.2f}"[1:]

    for (k, n), (c, d, _) in agg.items():
        if k not in ks or n > n_max or c < 5:
            continue
        share = d / c
        ax.add_patch(Rectangle((k - 0.46, n - 0.46), 0.92, 0.92, color=cmap(share), lw=0))
        ax.text(k, n, fmt(share), ha="center", va="center", fontsize=8.5,
                color="#ffffff" if share > 0.55 else ps.TEXT)
    # Faustregel k - n <= 4 als Treppenlinie auf den Zellgrenzen: Zellen auf oder
    # über der Linie erfüllen die Regel.
    sx, sy = [], []
    for k in ks:
        y = max(k - 4.5, 1.5)
        sx += [k - 0.5, k + 0.5]
        sy += [y, y]
    ax.plot(sx, sy, color=ps.TEXT2, lw=1.5, ls=(0, (6, 4)))
    ax.text(ks[-1] + 0.6, ks[-1] - 4.5, "Faustregel\nk − n ≤ 4:\noberhalb der Linie", color=ps.TEXT2,
            fontsize=8.5, va="center", ha="left")
    ax.set_xlim(5.5, K_REPORT_MAX + 2.3)
    ax.set_ylim(1.5, n_max + 0.5)
    ax.set_xticks(ks)
    ax.set_yticks(range(2, n_max + 1))
    ax.set_xlabel("Ringgrösse k")
    ax.set_ylabel("Kernknoten n")
    ax.grid(False)
    fig.text(0.125, 0.955, "Anteil der Scheiben, die als Ganzes D-reduzierbar sind",
             fontsize=11, fontweight="bold")
    fig.text(0.125, 0.915, "Zufällige Scheiben aus Triangulierungen mit Minimalgrad 5, "
             "Zellen ab 5 Stichproben. Hell = 0, dunkel = 1.", fontsize=8.5, color=ps.TEXT2)
    ps.save(fig, "../figures/v6_scheiben")
    print("Abbildung geschrieben: figures/v6_scheiben.svg und .png")


if __name__ == "__main__":
    main()
