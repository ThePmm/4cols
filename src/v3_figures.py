"""V3: Abbildungen aus results/v3_*.json."""
from __future__ import annotations

import json
import os

import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps
from ringlib import NearTri, tutte_layout

RES = "../results"
FIG = "../figures"

# Feste Farbe je Ringschranke K, in beiden Feldern der Wachstumsabbildung gleich.
K_COLOR = {5: ps.SERIES[0], 6: ps.SERIES[1], 7: ps.SERIES[2], 8: ps.SERIES[3],
           9: ps.SERIES[4], 10: ps.SERIES[5]}


def load(name):
    path = f"{RES}/{name}"
    if not os.path.exists(path):
        return None
    return json.load(open(path))


def graph_from_steps(steps):
    g = NearTri()
    for (op, i, f, r) in steps:
        (g.E if op == 'E' else g.C)(i)
        g.transform_ring(f, r)
    return g


# ---------------------------------------------------------------------------

def fig_growth(R, full8, anti10):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
    ax = axes[0]
    ends = []
    for K in (5, 6, 7):
        c = R["full"][str(K)]["counts"]
        ks = sorted(int(k) for k in c)
        ys = [c[str(k)] for k in ks]
        ax.plot(ks, ys, marker="o", color=K_COLOR[K], zorder=3 + K)
        ends.append((ks[-1], ys[-1], f"K = {K}", K_COLOR[K]))
    if full8:
        c = full8["counts"]
        ks = sorted(int(k) for k in c)
        ys = [c[str(k)] for k in ks]
        ax.plot(ks, ys, marker="o", color=K_COLOR[8], linestyle=(0, (4, 2)), zorder=3)
        txt = "K = 8" if full8["complete"] else "K = 8 (abgebrochen,\nuntere Schranke)"
        ends.append((ks[-1], ys[-1], txt, K_COLOR[8]))
    for (x, y, txt, col) in ends:
        ax.annotate(txt, (x, y), xytext=(8, 0), textcoords="offset points", va="center",
                    fontsize=9, color=ps.TEXT)
    ax.set_title("Alle erreichbaren Mengen")
    ax.set_xlabel("Ringgrösse k")
    ax.set_ylabel("Anzahl Mengen bis auf Diedersymmetrie")
    ax.set_yscale("log")
    ax.set_xlim(2.7, 11.9)
    ax.set_xticks(range(3, 11))

    ax = axes[1]
    ends = []
    for K in (5, 6, 7, 8, 9):
        if str(K) not in R["antichain"]:
            continue
        c = R["antichain"][str(K)]["counts"]
        ks = sorted(int(k) for k in c)
        ys = [c[str(k)] for k in ks]
        ax.plot(ks, ys, marker="o", color=K_COLOR[K], zorder=3 + K)
        ends.append((ks[-1], ys[-1], f"K = {K}", K_COLOR[K]))
    if anti10 and anti10["complete"]:
        # Lauf ohne oberste Ebene: Werte nur für k < 10.
        c = anti10["counts"]
        ks = sorted(int(k) for k in c)
        ys = [c[str(k)] for k in ks]
        ax.plot(ks, ys, marker="o", color=K_COLOR[10], zorder=2)
        ends.append((ks[-1], ys[-1], "K = 10 (ohne k = 10)", K_COLOR[10]))
    for (x, y, txt, col) in ends:
        ax.annotate(txt, (x, y), xytext=(8, 0), textcoords="offset points", va="center",
                    fontsize=9, color=ps.TEXT)
    ax.set_title("Nur inklusionsminimale Mengen (Antichain)")
    ax.set_xlabel("Ringgrösse k")
    ax.set_xlim(2.7, 11.9)
    ax.set_xticks(range(3, 11))
    fig.suptitle("Zustandsraum der Fortsetzungsmengen je Ringschranke K", x=0.01, ha="left",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    ps.save(fig, f"{FIG}/v3_wachstum")


def draw_witness(ax, entry, k, show_types):
    g = graph_from_steps(entry["ops"])
    pos = tutte_layout(g.n, g.edges(), g.ring)
    labels = {v: j for j, v in enumerate(g.ring)}
    ps.draw_graph(ax, pos, g.edges(), colors=None, labels=labels, ring=g.ring, node_size=150)
    inner = entry["interior"]
    word = "innerer Knoten" if inner == 1 else "innere Knoten"
    ax.set_title(f"{entry['size']} von {entry['types_total']} Typen, {inner} {word}",
                 fontsize=9, fontweight="normal", loc="center", color=ps.TEXT)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    if show_types:
        txt = "  ".join(entry["types"])
        ax.text(0, -1.42, txt, ha="center", va="top", fontsize=7.5, color=ps.TEXT2,
                family="monospace")


def fig_witnesses(M):
    # k = 4 und k = 5 gemeinsam.
    sets4, sets5 = M["sets"]["4"], M["sets"]["5"]
    n = len(sets4) + len(sets5)
    fig, axes = plt.subplots(1, n, figsize=(2.9 * n, 3.6))
    j = 0
    for k, sets in ((4, sets4), (5, sets5)):
        for e in sorted(sets, key=lambda e: (e["size"], e["interior"])):
            draw_witness(axes[j], e, k, True)
            axes[j].text(0, 1.52, f"Ring k = {k}", ha="center", va="bottom", fontsize=9,
                         color=ps.TEXT2)
            j += 1
    fig.suptitle("Minimale Fortsetzungsmengen für den 4- und den 5-Ring mit je einem kleinsten Zeugen",
                 x=0.01, ha="left", fontsize=12, fontweight="bold", y=1.04)
    fig.text(0.01, -0.04, "Ringknoten tragen ihre Position. Unter jedem Graphen stehen die Typen "
             "der Menge (Farben nach erstem Auftreten nummeriert).", fontsize=8.5, color=ps.TEXT2)
    ps.save(fig, f"{FIG}/v3_zeugen_k4_k5")

    sets6 = sorted(M["sets"]["6"], key=lambda e: (e["size"], e["interior"]))[:14]
    cols = 5
    rows = (len(sets6) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(2.6 * cols, 2.9 * rows))
    axes = np.array(axes).reshape(-1)
    for j, ax in enumerate(axes):
        if j < len(sets6):
            draw_witness(ax, sets6[j], 6, False)
        else:
            ax.axis("off")
    fig.suptitle("Die minimalen Fortsetzungsmengen des 6-Rings mit je einem kleinsten Zeugen",
                 x=0.01, ha="left", fontsize=12, fontweight="bold", y=1.0)
    fig.tight_layout()
    ps.save(fig, f"{FIG}/v3_zeugen_k6")


def fmt(n):
    return f"{n:,}".replace(",", "'")


def fig_classes(R, cons6):
    panels = []
    for k in ("4", "5"):
        c = R["classes"][k]
        sup = c["undecided_superset_of_realizable"]
        panels.append((f"Ring k = {k}", c["consistent_orbits"],
                       [c["realizable_orbits"], sup, c["pseudo_disjoint"], c["undecided"] - sup]))
    if cons6 and "undecided_other" in cons6:
        panels.append(("Ring k = 6", cons6["consistent_orbits"],
                       [cons6["realizable_orbits_K7"], cons6["undecided_superset_of_realizable"],
                        cons6["pseudo_disjoint_orbits"], cons6["undecided_other"]]))
    cats = ["von einem Graphen realisiert\n(Suche mit Ring bis 7)",
            "nicht realisiert, enthält\naber eine realisierte Menge",
            "Pseudo-Gegenbeispiel\n(disjunkt zu einer\nrealisierten Menge)",
            "übrige"]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.0 * len(panels), 3.6), sharey=True)
    for ax, (title, tot, vals) in zip(axes, panels):
        ax.barh(range(len(vals)), vals, height=0.42, color=ps.SERIES[0])
        mx = max(vals)
        for r, v in enumerate(vals):
            ax.text(v + 0.03 * mx, r, fmt(v), va="center", fontsize=9.5, color=ps.TEXT)
        ax.set_xlim(0, mx * 1.3)
        ax.set_yticks(range(len(vals)))
        ax.set_yticklabels(cats)
        ax.invert_yaxis()
        ax.grid(axis="y", visible=False)
        ax.set_title(f"{title}: {fmt(tot)} konsistente Mengen", fontsize=10)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4, integer=True))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: fmt(int(x))))
        ax.set_xlabel("Anzahl Mengen bis auf Diedersymmetrie")
    fig.suptitle("Kempe-konsistente Mengen von Ringfärbungen: echte Graphen gegen Pseudo-Objekte",
                 x=0.01, ha="left", fontsize=12, fontweight="bold", y=1.06)
    fig.tight_layout()
    ps.save(fig, f"{FIG}/v3_klassen")


def fig_density(R):
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    rng = np.random.default_rng(1)
    ks = [k for k in sorted(int(x) for x in R["density"]) if k >= 4]
    for k in ks:
        d = R["density"][str(k)]
        y = np.array(d["sizes"]) / d["types"]
        x = k + rng.uniform(-0.16, 0.16, size=len(y))
        alpha = float(min(0.55, max(0.12, 25.0 / len(y))))
        ax.scatter(x, y, s=22, color=ps.SERIES[0], alpha=alpha, edgecolors="none", zorder=3)
    ref = [2 ** (k - 3) / R["density"][str(k)]["types"] for k in ks]
    ax.plot(ks, ref, color=ps.TEXT2, linestyle=(0, (6, 4)), linewidth=1.5, zorder=2)
    ax.text(3.85, 0.062, "Gestrichelt: 2^(k−3) Typen. So viele Typen hat die Menge\n"
            "eines triangulierten k-Ecks ohne innere Knoten.", ha="left", va="bottom",
            fontsize=9, color=ps.TEXT2)
    ax.set_yscale("log")
    ax.set_ylim(0.055, 1.0)
    ax.set_yticks([0.1, 0.2, 0.5, 1.0])
    ax.set_yticklabels(["10 %", "20 %", "50 %", "100 %"])
    ax.minorticks_off()
    ax.set_xticks(ks)
    ax.set_xlim(3.6, ks[-1] + 0.4)
    ax.set_xlabel("Ringgrösse k")
    ax.set_ylabel("Anteil der Ringtypen in der Menge")
    ax.set_title(f"Grösse der minimalen Fortsetzungsmengen (Ringschranke K = {R['params']['K_ANTI_MAX']})")
    fig.text(0.01, -0.03, "Ein Punkt je minimaler Menge, horizontal leicht gestreut.",
             fontsize=8.5, color=ps.TEXT2)
    ps.save(fig, f"{FIG}/v3_dichte")


def fig_majority(R):
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    ks = sorted(int(k) for k in R["majority"])
    vs = [R["majority"][str(k)]["v"] for k in ks]
    ax.plot(ks, vs, marker="o", color=ps.SERIES[0], zorder=3)
    ax.axhline(0.5, color=ps.TEXT2, linestyle=(0, (6, 4)), linewidth=1.5, zorder=2)
    ax.annotate("Schwelle 1/2: darüber wären je zwei Mengen nicht disjunkt", (ks[-1], 0.5),
                xytext=(0, 5), textcoords="offset points", ha="right", va="bottom", fontsize=9,
                color=ps.TEXT2)
    for k, v in zip(ks, vs):
        if k in (4, 5, ks[-1]):
            lab = R["majority"][str(k)]["fraction_guess"] if k <= 6 else f"{v:.3f}"
            ax.annotate(lab, (k, v), xytext=(7, 6), textcoords="offset points", fontsize=9,
                        color=ps.TEXT)
    ax.set_ylim(0, 0.75)
    ax.set_xticks(ks)
    ax.set_xlabel("Ringgrösse k")
    ax.set_ylabel("v_k: bestes garantiertes Mass")
    ax.set_title("Mehrheitsmass: grösstes Mass, das jede minimale Menge mindestens erhält")
    ps.save(fig, f"{FIG}/v3_mehrheit")


if __name__ == "__main__":
    ps.setup()
    R = load("v3_reach.json")
    M = load("v3_minimal_sets.json")
    full8 = load("v3_full8.json")
    anti10 = load("v3_anti10_elided.json")
    cons6 = load("v3_consistent6.json")
    fig_growth(R, full8, anti10)
    fig_witnesses(M)
    fig_classes(R, cons6)
    fig_density(R)
    fig_majority(R)
    print("Abbildungen geschrieben")
