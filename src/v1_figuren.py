"""Zeichnet die Abbildungen zu V1 aus results/v1_minimal.json und results/v1_messung.json."""
import json

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MultipleLocator, NullLocator

import plotstyle as ps
from ringlib import tutte_layout

XY, XZ, RY = ps.TEXT, ps.SERIES[6], ps.SERIES[1]
FAM = {"min5": ("Minimalgrad 5", ps.SERIES[0], "o"),
       "zufall": ("ohne Gradbedingung", ps.SERIES[1], "s")}


def edges_of(tris):
    return sorted({tuple(sorted(e)) for a, b, c in tris for e in ((a, b), (a, c), (b, c))})


def beispiel():
    inst = json.load(open("../results/v1_minimal.json"))["smallest"][0]["instance"]
    v, w, n = inst["critical"], inst["w"], inst["n"]
    edges = edges_of(inst["tris"])
    outer = [u for u in range(n) if u != v and u not in w]
    assert sorted(outer) in [sorted(t) for t in inst["tris"]]
    pos = tutte_layout(n, edges, outer)
    solid = [e for e in edges if v not in e]
    spokes = [e for e in edges if v in e]

    def path(p, c):
        return {tuple(sorted(e)): c for e in zip(p, p[1:])}

    panels = [
        ("Vor dem Tausch", "color_before",
         {**path(inst["path_xy"], XY), **path(inst["path_xz"], XZ)}, []),
        ("Nach dem ersten Tausch (1 und 4)", "color_after_first",
         path(inst["path_ry_after_first"], RY), inst["swap1_rz"]),
        ("Nach dem zweiten Tausch (1 und 3)", "color_after_second", {}, inst["swap2_ry"]),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.2))
    for j, (ax, (title, key, hl, swapped)) in enumerate(zip(axes, panels)):
        for a, b in spokes:
            ax.plot(*zip(pos[a], pos[b]), color=ps.EDGE, lw=1, ls=(0, (3, 3)), zorder=1)
        col = {u: c for u, c in enumerate(inst[key]) if c is not None}
        if j == 2:
            col[v] = inst["color_before"][w[0]]     # Kempes Behauptung: r ist frei
        ps.draw_graph(ax, pos, solid, colors=col, labels={v: "v"}, highlight_edges=hl)
        if swapped:
            ax.scatter(*zip(*[pos[u] for u in swapped]), s=520, facecolors="none",
                       edgecolors=ps.TEXT, linewidths=1.3, zorder=3)
        if j == 2:
            bad = w[3]
            assert inst[key][bad] == inst["color_before"][w[0]]
            ax.plot(*zip(pos[v], pos[bad]), color=ps.STATUS["critical"], lw=3.6, zorder=3)
        ax.set_title(title, loc="center")
        ax.margins(0.08)
    fig.legend(handles=[
        Line2D([], [], color=XY, lw=3.2, label="Kette 2–3"),
        Line2D([], [], color=XZ, lw=3.2, label="Kette 2–4"),
        Line2D([], [], color=RY, lw=3.2, label="Kette 1–3, erst nach dem ersten Tausch"),
        Line2D([], [], color=ps.STATUS["critical"], lw=3.6, label="verletzte Kante bei v = Farbe 1"),
        Line2D([], [], color=ps.TEXT, lw=0, marker="o", mfc="none", mec=ps.TEXT, mew=1.3, ms=13,
               label="soeben umgefärbt")],
        loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02), columnspacing=1.8)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    ps.save(fig, "../figures/v1_beispiel")


def _axis(ax, sizes):
    ax.set_xscale("log")
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Knotenzahl n")
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{100 * y:.0f} %"))
    ax.grid(axis="x", visible=False)


def _line(ax, rows, val, ci, label, color, marker, dodge=1.0):
    xs = [r["n"] * dodge for r in rows]
    ys = [val(r) for r in rows]
    err = None
    if ci:
        err = [[y - ci(r)[0] for y, r in zip(ys, rows)], [ci(r)[1] - y for y, r in zip(ys, rows)]]
    ax.errorbar(xs, ys, yerr=err, color=color, marker=marker, label=label, elinewidth=1.3)


def raten():
    P = json.load(open("../results/v1_messung.json"))["points"]
    sizes = sorted({p["n"] for p in P.values()})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    for j, (fam, (label, color, marker)) in enumerate(FAM.items()):
        # Leichter Versatz auf der x-Achse, damit sich die Fehlerbalken nicht verdecken.
        dodge = (0.97, 1.03)[j]
        rows = [P[f"{fam}/{n}/zufall"] for n in sizes]
        _line(a, rows, lambda r: r["fail_rate"], lambda r: r["fail_ci"], label, color, marker,
              dodge)
        _line(b, rows, lambda r: r["double_fail_rate"], lambda r: r["double_fail_ci"],
              label, color, marker, dodge)
    a.set_title("Läufe mit Fehlschlag")
    a.set_ylabel("Anteil der Läufe")
    b.set_title("Gescheiterte Doppeltausche")
    b.set_ylabel("Anteil der Doppeltausche")
    for ax in (a, b):
        _axis(ax, sizes)
        ax.set_ylim(0, 0.25)
        ax.yaxis.set_major_locator(MultipleLocator(0.05))
    a.legend(loc="upper left")
    b.legend(loc="lower left")
    fig.tight_layout(w_pad=3)
    ps.save(fig, "../figures/v1_raten")


def lesarten():
    P = json.load(open("../results/v1_messung.json"))["points"]
    sizes = sorted({p["n"] for p in P.values()})
    rows = [P[f"min5/{n}/zufall"] for n in sizes]
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for key, label, color, marker in (
            ("sim_fail", "beide Ketten vor dem ersten Tausch bestimmt", ps.SERIES[2], "D"),
            ("double_fail", "nacheinander, feste Reihenfolge", ps.SERIES[0], "o"),
            ("double_fail_both", "nacheinander, beide Reihenfolgen scheitern", ps.SERIES[6], "^")):
        _line(ax, rows, lambda r: r["totals"][key] / r["totals"]["double"], None,
              label, color, marker)
    ax.set_title("Gescheiterte Doppeltausche nach Lesart, Minimalgrad 5")
    ax.set_ylabel("Anteil der Doppeltausche")
    _axis(ax, sizes)
    ax.set_ylim(0, 0.62)
    ax.legend(loc="upper left")
    ps.save(fig, "../figures/v1_lesarten")


if __name__ == "__main__":
    ps.setup()
    beispiel()
    raten()
    lesarten()
