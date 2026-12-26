"""Abbildungen zu V7 aus results/v7_*.json."""
import json
import math
from collections import defaultdict

import numpy as np

import plotstyle as ps
from v7_analyse import load_classes
import matplotlib.pyplot as plt

ps.setup()
R, F = "../results/", "../figures/"
_, data = load_classes()
summ = json.load(open(R + "v7_summary.json"))
geo = json.load(open(R + "v7_geodesic.json"))
ann = json.load(open(R + "v7_anneal.json"))["daten"]
bound = json.load(open(R + "v7_bound.json"))
BLUE, ORANGE, GREEN, YELLOW = ps.SERIES[:4]


def ref(ax, x=None, y=None):
    kw = dict(color=ps.TEXT2, linewidth=1.5, linestyle=(0, (4, 2.7)), zorder=2)
    ax.axvline(x, **kw) if x is not None else ax.axhline(y, **kw)


def ann_min(mode):
    d = defaultdict(list)
    for r in ann:
        if r["best"] is not None and r["mode"] in (mode, mode + "z"):
            d[r["n"]].append(r["best"])
    ns = sorted(d)
    return ns, [min(d[n]) for n in ns]


def growth():
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    rng = np.random.default_rng(0)
    xs = np.array([r["n"] for r in data]) + rng.uniform(-0.35, 0.35, len(data))
    ax.scatter(xs, [math.log10(r["c"]) for r in data], s=5, color=ps.SEQ[1], alpha=0.5,
               linewidths=0, zorder=2, rasterized=True, label="Zufällige Triangulierung")
    w = summ["wachstum"]
    ns = [r["n"] for r in w]
    ax.plot(ns, [r["lg_median"] for r in w], color=BLUE, zorder=4, label="Median je n")
    ax.plot(ns, [r["lg_min"] for r in w], color=ORANGE, zorder=4, label="Minimum je n")
    a, b = ann_min("c")
    ax.plot(a, [math.log10(x) for x in b], color=GREEN, marker="o", zorder=5, label="Minimum der gezielten Suche")
    tw = sorted((r["n"], r["c"]) for r in bound["turm"])
    ax.plot([n for n, _ in tw], [math.log10(c) for _, c in tw], color=ps.SERIES[4], zorder=4,
            label="Turmfamilie mit Minimalgrad 5")
    ax.text(tw[-1][0], 2.15, "c(T) = 100", ha="right", va="bottom", color=ps.TEXT2, fontsize=9)
    g = [x for x in geo if x["n"] <= 100]
    ax.scatter([x["n"] for x in g], [math.log10(x["c"]) for x in g], s=75, marker="D", color=YELLOW,
               edgecolors=ps.SURFACE, linewidths=1.5, zorder=6, label="Geodätische Kugel (f = 1, 2, 3)")
    ax.set_xlabel("Knotenzahl n")
    ax.set_ylabel("log10 c(T)")
    ax.set_title("Anzahl der 4-Färbungen bei Minimalgrad 5")
    leg = ax.legend(loc="upper left")
    leg.legend_handles[0].set_sizes([30])
    leg.legend_handles[0].set_alpha(1)
    ps.save(fig, F + "v7_wachstum")


def hist(ax, vals, lo, hi, step, xlabel):
    e = np.arange(lo, hi + step / 2, step)
    h, _ = np.histogram(vals, e)
    assert h.sum() == len(vals)
    ax.bar(e[:-1] + step / 2, 100 * h / len(vals), width=step, color=BLUE,
           edgecolor=ps.SURFACE, linewidth=1.2, zorder=3)
    ax.set_xlim(lo, hi)
    ax.set_xlabel(xlabel)
    ax.xaxis.grid(False)


def fhist():
    f5 = [sum(y) / (sum(x) + sum(y)) for r in data for _, x, y in r["r5"]]
    f6 = [g / t for r in data for _, g, t in r["r6"]]
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 3.9), sharey=True)
    for ax, f, k in zip(axs, (f5, f6), (5, 6)):
        hist(ax, f, 0, 0.8, 0.02, "Anteil F der fortsetzbaren Färbungen")
        m = min(f)
        ax.annotate(f"Minimum {m:.3f}", (m, 0.3), (m, 6), ha="center", color=ps.TEXT2, fontsize=9,
                    arrowprops=dict(arrowstyle="-", color=ps.TEXT2, linewidth=1))
        num = f"{len(f):,}".replace(",", "'")
        ax.set_title(f"Knoten vom Grad {k} ({num} Messungen)")
    axs[0].set_ylabel("Anteil der Messungen in %")
    ref(axs[0], x=2 / 3)
    top = axs[0].get_ylim()[1]
    axs[0].text(2 / 3 + 0.01, top * 0.97, "F = 2/3\n(γ = 0)", va="top", color=ps.TEXT2, fontsize=9)
    fig.tight_layout()
    ps.save(fig, F + "v7_F_histogramm")


def fmin():
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.1), sharey=True)
    for ax, k in zip(axs, (5, 6)):
        d = {int(n): v for n, v in summ[f"F{k}"]["je_n"].items()}
        ns = sorted(d)
        ax.plot(ns, [d[n]["median"] for n in ns], color=BLUE, label="Median der Stichprobe")
        ax.plot(ns, [d[n]["min"] for n in ns], color=ORANGE, label="Minimum der Stichprobe")
        a, b = ann_min(f"F{k}")
        ax.plot(a, b, color=GREEN, marker="o", label="Minimum der gezielten Suche")
        ref(ax, y=2.0 ** (3 - k))
        ax.text(60, 2.0 ** (3 - k) - 0.012, f"kleinster Wert für n ≤ 12: 1/{2 ** (k - 3)}", ha="right",
                va="top", color=ps.TEXT2, fontsize=9)
        ax.set_ylim(0, 0.72)
        ax.set_xlabel("Knotenzahl n")
        ax.set_title(f"Knoten vom Grad {k}")
    axs[0].set_ylabel("Anteil F der fortsetzbaren Färbungen")
    axs[1].legend(loc="upper right")
    fig.tight_layout()
    ps.save(fig, F + "v7_F_minimum")


def gamma():
    r = [(x[0] + x[1] - y[0]) / sum(x) for q in data for _, x, y in q["r5"]]
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    hist(ax, r, -0.12, 0.44, 0.01, "γ_virt geteilt durch die Summe der N(x_i)")
    ax.set_ylabel("Anteil der Messungen in %")
    ax.set_title("Virtueller Zählwert γ_virt am 5-Ring")
    ref(ax, x=0)
    ref(ax, x=0.4)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    top = ax.get_ylim()[1]
    ax.text(-0.005, top * 0.97, "γ = 0\n(F = 2/3)", ha="right", va="top", color=ps.TEXT2, fontsize=9)
    ax.text(0.395, top * 0.97, "Gegenbeispiel\nbei 2/5 (F = 0)", ha="right", va="top", color=ps.TEXT2, fontsize=9)
    ax.annotate("Maximum 1/3", (max(r), 0.1), (max(r), top * 0.3), ha="center", color=ps.TEXT2, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=ps.TEXT2, linewidth=1))
    ps.save(fig, F + "v7_gamma")


def parity():
    fig, ax = plt.subplots(figsize=(7.6, 3.9))
    d = {int(n): v for n, v in summ["gerade_je_n"].items() if v[1] >= 20}
    ns = sorted(d)
    p = np.array([d[n][0] / d[n][1] for n in ns])
    m = np.array([d[n][1] for n in ns])
    z = 1.96
    mid = (p + z * z / (2 * m)) / (1 + z * z / m)
    half = z * np.sqrt(p * (1 - p) / m + z * z / (4 * m * m)) / (1 + z * z / m)
    ax.fill_between(ns, 100 * (mid - half), 100 * (mid + half), color=BLUE, alpha=0.12, linewidth=0)
    ax.plot(ns, 100 * p, color=BLUE, marker="o")
    ref(ax, y=50)
    ax.text(ns[0], 48.8, "Gleichverteilung 50 %", ha="left", va="top", color=ps.TEXT2, fontsize=9)
    ax.set_ylim(30, 100)
    ax.set_xlabel("Knotenzahl n")
    ax.set_ylabel("Anteil gerader c(T) in %")
    ax.set_title("Gerade Werte von c(T), mit 95-%-Intervall")
    ps.save(fig, F + "v7_paritaet")


for fn in (growth, fhist, fmin, gamma, parity):
    fn()
