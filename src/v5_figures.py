"""V5: Abbildungen aus results/v5_results.json.

Aufruf: python3 v5_figures.py
"""
from fractions import Fraction
import json

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, PathPatch
from matplotlib.path import Path
import numpy as np

import plotstyle as ps

RES = json.load(open("../results/v5_results.json"))
M8 = next(m for m in RES["models"] if m["D"] == 8)

# Ordinale Stufen für die Gradklassen (ein Farbton, hell nach dunkel).
DEG_COL = {5: ps.SEQ[2], 6: ps.SEQ[3], 7: ps.SEQ[5], 8: ps.SEQ[6]}
DEG_TXT = {5: ps.TEXT, 6: "#ffffff", 7: "#ffffff", 8: "#ffffff"}


def rounded_barh(ax, y, v, h, color, r_px=4.0):
    """Waagrechter Balken von 0 bis v mit gerundetem Datenende und eckiger Basis."""
    if v == 0:
        return
    fig = ax.figure
    fig.canvas.draw()
    p0 = ax.transData.transform((0, 0))
    p1 = ax.transData.transform((1, 1))
    sx, sy = abs(p1[0] - p0[0]), abs(p1[1] - p0[1])
    rx = min(r_px / sx, abs(v))
    ry = min(r_px / sy, h / 2)
    s = 1 if v > 0 else -1
    y0, y1 = y - h / 2, y + h / 2
    verts = [(0, y0), (v - s * rx, y0), (v, y0), (v, y0 + ry), (v, y1 - ry), (v, y1), (v - s * rx, y1), (0, y1), (0, y0)]
    codes = [Path.MOVETO, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3,
             Path.LINETO, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color, edgecolor="none", zorder=3))


def fig_optimum():
    w, f = M8["wernicke"], M8["franklin"]
    rows = [
        ("ohne Verbote", "0 verbotene Typen", Fraction(1)),
        ("Wernicke: Kanten 5-5 und 5-6", f"{w['forbidden_hub']} verbotene Typen", Fraction(0)),
        ("Franklin: 5-Knoten mit zwei Nachbarn vom Grad ≤ 6", f"{f['forbidden_hub']} verbotene Typen", Fraction(0)),
    ]
    for st in M8["stages"]:
        rows.append((f"F({st['k_max']}): D-reduzierbare Fächer bis Ring {st['k_max']}",
                     f"{st['forbidden_types']} verbotene Typen", Fraction(st["exact_charge"])))
    fig, ax = plt.subplots(figsize=(8.6, 4.5))
    n = len(rows)
    ax.set_xlim(0, 1.12)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows], color=ps.TEXT)
    ax.grid(axis="y", visible=False)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "0,25", "0,5", "0,75", "1"])
    ax.set_xlabel("Optimum des LP (grösste mittlere Ladung je Einheit)")
    fig.subplots_adjust(left=0.46, right=0.97, top=0.84, bottom=0.16)
    for i, (_, sub, v) in enumerate(rows):
        rounded_barh(ax, i, float(v), 0.36, ps.SERIES[0])
        lab = str(v) if v.denominator != 1 else str(v.numerator)
        ax.text(float(v) + 0.015, i, lab, va="center", ha="left", color=ps.TEXT, fontsize=10)
        ax.text(-0.02, i + 0.36, sub, va="center", ha="right", color=ps.TEXT2, fontsize=8,
                transform=ax.get_yaxis_transform())
    ax.axvline(0, color=ps.TEXT2, linewidth=1.0, zorder=2)
    ax.set_title("Optimum 0 beweist Unvermeidbarkeit, ein positives Optimum lässt ein Pseudo-Gegenbeispiel zu",
                 fontsize=10.5, x=-0.82, pad=12)
    ps.save(fig, "../figures/v5_optimum")


def draw_wheel(ax, d, seq, radius=1.0, node=330, fontsize=9):
    ang = [np.pi / 2 - 2 * np.pi * i / d for i in range(d)]
    pts = [(radius * np.cos(a), radius * np.sin(a)) for a in ang]
    for i in range(d):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % d]
        ax.plot([x0, x1], [y0, y1], color=ps.EDGE, linewidth=1.0, zorder=1)
        ax.plot([0, x0], [0, y0], color=ps.EDGE, linewidth=1.0, zorder=1)

    def nodept(x, y, c):
        ax.scatter([x], [y], s=node, c=DEG_COL[c], edgecolors=ps.SURFACE, linewidths=2.0, zorder=3)
        ax.text(x, y, "8+" if c == 8 else str(c), ha="center", va="center", fontsize=fontsize,
                color=DEG_TXT[c], zorder=4)

    nodept(0, 0, d)
    for (x, y), c in zip(pts, seq):
        nodept(x, y, c)
    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.35, 1.35)
    ax.set_aspect("equal")
    ax.axis("off")


def fig_pseudo():
    first, last = M8["stages"][0], M8["stages"][-1]
    ncol = max(len(first["support"]), len(last["support"]))
    fig, axes = plt.subplots(2, ncol, figsize=(1.75 * ncol, 4.7))
    for r, st in enumerate((first, last)):
        for c in range(ncol):
            ax = axes[r][c]
            if c >= len(st["support"]):
                ax.axis("off")
                continue
            e = st["support"][c]
            draw_wheel(ax, e["d"], e["seq"])
            ax.set_title(f"Gewicht {e['weight_exact']}", fontsize=9.5, loc="center", fontweight="normal",
                         color=ps.TEXT, pad=2)
        fig.text(0.012, 0.93 - 0.47 * r,
                 f"Stufe F({st['k_max']}): Optimum {st['exact_charge']}, {len(st['support'])} Typen mit positivem Gewicht",
                 fontsize=10.5, fontweight="bold", color=ps.TEXT, ha="left", va="center")
    fig.text(0.012, 0.015,
             "Zahl im Knoten: Grad. Die Mitte ist die Nabe, aussen stehen ihre Nachbarn in zyklischer Reihenfolge. "
             "8+ steht für Grad 8 oder mehr.",
             fontsize=8.5, color=ps.TEXT2, ha="left", va="bottom")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.86, bottom=0.07, hspace=0.42, wspace=0.05)
    ps.save(fig, "../figures/v5_pseudo")


def fig_rules():
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.5), gridspec_kw={"width_ratios": [1.0, 1.1, 1.1]})
    # Skizze der Regel.
    ax = axes[0]
    seq = (7, 7, 8, 7, 8)
    draw_wheel(ax, 5, seq, node=420, fontsize=10)
    for i in range(5):
        a = np.pi / 2 - 2 * np.pi * i / 5
        x0, y0 = 0.26 * np.cos(a), 0.26 * np.sin(a)
        x1, y1 = 0.72 * np.cos(a), 0.72 * np.sin(a)
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=11,
                                     color=ps.TEXT, linewidth=1.4, zorder=5))
        ax.text(0.5 * np.cos(a) + 0.13 * np.cos(a + np.pi / 2), 0.5 * np.sin(a) + 0.13 * np.sin(a + np.pi / 2),
                "w", fontsize=9.5, color=ps.TEXT, ha="center", va="center", zorder=6)
    ax.set_title("Regel: Ein 5-Knoten gibt w an jeden\nNachbarn vom Grad 7 oder mehr", fontsize=10, pad=6)

    def frac_label(s):
        return s.replace("-", "−")

    for ax, key, amount in ((axes[1], "wernicke", "1/5"), (axes[2], "franklin", "1/4")):
        r = M8[key]
        res = r["textbook_residual_by_class"]
        names = list(res)
        labels = [f"Grad {k}" if not k.endswith(")") else "Grad 8+\n(je Kantenende)" for k in names]
        vals = [Fraction(res[k]) for k in names]
        ax.set_xlim(-0.5, 0.13)
        ax.set_ylim(len(names) - 0.5, -0.5)
        ax.set_yticks(range(len(names)))
        ax.set_yticklabels(labels, color=ps.TEXT)
        ax.set_xticks([-0.4, -0.2, 0])
        ax.set_xticklabels(["−0,4", "−0,2", "0"])
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("grösste Restladung nach der Umverteilung")
        iv = r["rule_interval_full"]
        rng_txt = f"w = {iv['lo']}" if iv["lo"] == iv["hi"] else f"{iv['lo']} ≤ w ≤ {iv['hi']}"
        ax.set_title(f"{r['name']} mit w = {amount}\nzulässig: {rng_txt}", fontsize=10, pad=6)
        fig.canvas.draw()
        for i, v in enumerate(vals):
            rounded_barh(ax, i, float(v), 0.42, ps.SERIES[0])
            ax.text(0.012, i, frac_label(str(v)), va="center", ha="left", color=ps.TEXT, fontsize=10)
        ax.axvline(0, color=ps.TEXT2, linewidth=1.0, zorder=2)
    fig.subplots_adjust(left=0.01, right=0.985, top=0.80, bottom=0.17, wspace=0.55)
    ps.save(fig, "../figures/v5_rules")


if __name__ == "__main__":
    ps.setup()
    fig_optimum()
    fig_pseudo()
    fig_rules()
    print("geschrieben: figures/v5_optimum, v5_pseudo, v5_rules")
