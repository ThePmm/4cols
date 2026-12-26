"""Abbildungen zum Zensus. Aufruf nach v2_census.py und v2_analysis.py: python3 v2_figures.py"""
from __future__ import annotations

from collections import Counter
import json

from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import plotstyle as ps
from plotstyle import plt
from configs import free_completion
from ringlib import tutte_layout
from v2_analysis import OUT, leg_counts
from v2_census import CENSUS, ROOT, make_core

FIG = ROOT / "figures"
CMAP = LinearSegmentedColormap.from_list("seq", ps.SEQ)
MINUS = "\u2212"


def heatmap(recs):
    total = Counter((r["k"], r["n"]) for r in recs)
    red = Counter((r["k"], r["n"]) for r in recs if r["d_reducible"])
    fig, ax = plt.subplots(figsize=(7.4, 6.6))
    # Die Linie geht durch die Zellmitten. Sie wird nur zwischen den Zahlen
    # gezeichnet, damit diese lesbar bleiben.
    for j in range(7):
        for a, b in ((-0.17, -0.085), (-0.0425, 0.0425), (0.085, 0.17)):
            a, b = max(a, 0 if j == 0 else a), min(b, 0 if j == 6 else b)
            if a < b:
                ax.plot([4.5 + j + a, 4.5 + j + b], [0.5 + j + a, 0.5 + j + b],
                        color=ps.TEXT2, lw=1.8, solid_capstyle="butt", zorder=3)
    for (k, n), c in total.items():
        share = red[k, n] / c
        col = CMAP(share)
        ink = "#ffffff" if share > 0.6 else ps.TEXT
        ax.add_patch(Rectangle((k - 0.485, n - 0.485), 0.97, 0.97, fc=col, ec="none", zorder=2))
        pct = 100 * share
        txt = f"{pct:.0f} %" if pct in (0, 100) or 1 <= pct < 99 else f"{pct:.1f} %"
        ax.text(k, n + 0.10, txt, ha="center", va="center", fontsize=10.5, color=ink, zorder=5)
        ax.text(k, n - 0.19, f"{red[k, n]}/{c}", ha="center", va="center", fontsize=7.5,
                color=ink, zorder=5)
    ax.set_xlim(4.5, 10.5)
    ax.set_ylim(0.5, 8.5)
    ax.set_xticks(range(5, 11))
    ax.set_yticks(range(1, 9))
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel("Ringgrösse k")
    ax.set_ylabel("Anzahl Kernknoten n")
    ax.set_title("Anteil D-reduzierbarer Konfigurationen", pad=30)
    ax.legend(handles=[Line2D([], [], color=ps.TEXT2, lw=1.5, dashes=(4, 2.7),
                              label=f"Faustregel k {MINUS} n ≤ 4 (Haken, nach Cohen und Miller 1987)")],
              loc="lower left", bbox_to_anchor=(-0.01, 1.0), borderaxespad=0.2, handlelength=3)
    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 100))
    cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.03, ticks=[0, 25, 50, 75, 100])
    cb.outline.set_visible(False)
    cb.set_label("Anteil D-reduzierbar in %")
    ps.save(fig, FIG / "v2_heatmap")


def legs_figure(recs):
    """Anteil D-reduzierbarer je k - n, getrennt nach grösster Zahl Ringnachbarn."""
    groups = [("höchstens 3 Ringnachbarn", lambda m: m <= 3),
              ("genau 4 Ringnachbarn", lambda m: m == 4),
              ("5 oder mehr Ringnachbarn", lambda m: m >= 5)]
    tot, red = Counter(), Counter()
    for r in recs:
        m = max(leg_counts(r))
        g = next(j for j, x in enumerate(groups) if x[1](m))
        d = r["k"] - r["n"]
        tot[g, d] += 1
        red[g, d] += r["d_reducible"]
    fig, axes = plt.subplots(1, 3, figsize=(10.4, 3.5), sharey=True, sharex=True)
    ds = range(-3, 9)
    for g, (ax, (name, _)) in enumerate(zip(axes, groups)):
        for d in ds:
            if not tot[g, d]:
                continue
            h = 100 * red[g, d] / tot[g, d]
            ax.bar(d, h, width=0.72, color=ps.SERIES[0], zorder=2)
            ax.text(d, h + 2, str(tot[g, d]), ha="center", va="bottom", fontsize=7.5,
                    color=ps.TEXT2, bbox=dict(fc=ps.SURFACE, ec="none", pad=0.6))
        ax.set_title(name, fontsize=10)
        ax.set_xticks(range(-3, 9))
        ax.set_xticklabels([str(d).replace("-", MINUS) for d in ds])
        ax.set_xlabel(f"k {MINUS} n")
        ax.grid(axis="x", visible=False)
        ax.set_ylim(0, 110)
        ax.set_yticks([0, 25, 50, 75, 100])
    axes[0].set_ylabel("Anteil D-reduzierbar in %")
    fig.suptitle("D-Reduzierbarkeit nach k " + MINUS + " n und grösster Zahl Ringnachbarn eines Kernknotens", x=0.065, ha="left",
                 fontsize=11, fontweight="bold", y=1.02)
    fig.text(0.065, 0.905, "Zahl über dem Balken: Anzahl Konfigurationen", fontsize=9,
             color=ps.TEXT2)
    fig.tight_layout()
    ps.save(fig, FIG / "v2_ringnachbarn")


def catalogue(recs, minimal, count=12):
    red = [(r["n"], r["k"], j) for j, r in enumerate(recs) if r["d_reducible"]]
    chosen = sorted(red)[:count]
    fig, axes = plt.subplots(3, 4, figsize=(10.4, 9.6))
    for ax, (n, k, j) in zip(axes.flat, chosen):
        r = recs[j]
        comp = free_completion(make_core(r["core"]), tuple(r["gamma"]))
        pos = tutte_layout(comp.n, comp.edges(), comp.ring)
        rs = set(comp.ring)
        for u, v in comp.edges():
            inner = u not in rs and v not in rs
            both = u in rs and v in rs
            ax.plot(*zip(pos[u], pos[v]), color=ps.SERIES[0] if inner else ps.TEXT2 if both else ps.EDGE,
                    lw=2.0 if inner else 1.4 if both else 1.0, zorder=2 if inner else 1,
                    solid_capstyle="round")
        ring = pos[comp.ring]
        ax.scatter(ring[:, 0], ring[:, 1], s=34, c=ps.EDGE, edgecolors=ps.SURFACE, lw=1.2, zorder=3)
        core = pos[:comp.n_core]
        ax.scatter(core[:, 0], core[:, 1], s=250, c=ps.SERIES[0], edgecolors=ps.SURFACE, lw=2, zorder=4)
        for v in range(comp.n_core):
            ax.text(*pos[v], str(comp.gamma[v]), ha="center", va="center_baseline", fontsize=9,
                    color="#ffffff", fontweight="bold", zorder=5)
        ax.set_title(f"n = {n}, k = {k}" + (", minimal" if j in minimal else ""),
                     loc="center", fontsize=10, pad=12)
        ax.text(0, -1.2, f"|Φ| = {r['phi_size']} von {r['types']}", ha="center", va="top",
                fontsize=8.5, color=ps.TEXT2)
        ax.set_xlim(-1.12, 1.12)
        ax.set_ylim(-1.38, 1.1)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.suptitle(f"Die {count} kleinsten D-reduzierbaren Konfigurationen des Zensus",
                 x=0.13, ha="left", fontsize=12, fontweight="bold", y=0.985)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=ps.SERIES[0], ms=11,
                               label="Kernknoten mit Sollgrad"),
                        Line2D([], [], marker="o", ls="", color=ps.EDGE, ms=6, label="Ringknoten")],
               loc="upper left", bbox_to_anchor=(0.12, 0.968), ncols=2)
    ps.save(fig, FIG / "v2_katalog")
    return chosen


def main():
    ps.setup()
    recs = json.loads(CENSUS.read_text())
    ana = json.loads(OUT.read_text())
    heatmap(recs)
    legs_figure(recs)
    for n, k, j in catalogue(recs, set(ana["minimal"]["indizes"])):
        print(j, n, k, recs[j]["gamma"], recs[j]["phi_size"])


if __name__ == "__main__":
    main()
