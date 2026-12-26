"""Zwei Abbildungen zu den Suchgrenzen in V21 und V22, ohne neuen LP-Lauf."""
import json
from pathlib import Path
import re

from plotstyle import plt, setup

ROOT = Path(__file__).resolve().parents[1]
INK = "#15243c"
BLUE = "#254bd1"
GREEN = "#047b5d"
GREY = "#516379"
GRID = "#d9e0e5"
RED = "#b33446"


def sheet(label, title, subtitle):
    fig = plt.figure(figsize=(10, 5.35))
    fig.text(.05, .933, label, color=BLUE, weight="bold", fontsize=10)
    fig.text(.05, .848, title, color=INK, weight="bold", fontsize=17)
    fig.text(.05, .789, subtitle, color=GREY, fontsize=11)
    return fig


def axes(fig, bottom, height, ticks, labels):
    ax = fig.add_axes((.119, bottom, .816, height))
    ax.set_yticks(ticks, labels)
    ax.xaxis.grid(False)
    ax.yaxis.grid(color=GRID, linewidth=.8)
    ax.tick_params(axis="both", colors=GREY, pad=6)
    ax.spines["left"].set_visible(False)
    return ax


def save(fig, name):
    fig.savefig(ROOT / "figures" / (name + ".svg"), metadata={"Date": None})
    plt.close(fig)


def rounds():
    # Ein abgebrochener Anlauf kann vor derselben Rundennummer stehen.
    text = (ROOT / "results/v21_work/t1/log.txt").read_text()
    rows = []
    for entry in re.split("^Runde ", text, flags=re.M)[1:]:
        done = re.search(r"^  Runde (\d+): ", entry, re.M)
        if not done:
            continue
        i = int(done[1])
        lp = re.search(r"(\d+) Fälle, .*?Regeln mit Gewicht (\d+),", entry)
        hits = re.search(r"Grad 7: \d+ Funde, (\d+) neu", entry)
        if i != len(rows) + 1 or not entry.startswith(str(i)) or not lp or not hits:
            raise ValueError(f"Protokoll unvollständig bei Runde {i}")
        rows.append((i, int(lp[1]), int(lp[2]), int(hits[1])))
    return rows


def v21():
    x, cases, rules, hits = zip(*rounds())
    if len(x) != 46 or sum(h > 4000 for h in hits) != 35:
        raise ValueError("Die Aussage zur Zahl der Runden passt nicht mehr.")
    fig = sheet("V21    /    REGELSUCHE", "Mehr Regeln, immer neue Fälle",
                "In 35 von 46 Runden fand die Suche bei Grad 7 über 4 000 neue Fälle.")
    ticks = [1, 8, 16, 24, 32, 40, 46]
    for j, (series, top, text, axis_labels, color) in enumerate([
        (cases, 220000, "Bekannte Fälle zu Beginn der Runde", ["0", "110 000", "220 000"], BLUE),
        (rules, 1400, "Regeln mit positivem Gewicht", ["0", "700", "1 400"], GREEN),
        (hits, 13000, "Neue Funde bei Grad 7 vor der Auswahl", ["0", "6 500", "13 000"], GREY)
    ]):
        ax = axes(fig, .563 - j * .227, .14, [0, top / 2, top], axis_labels)
        ax.set_xlim(.3, 46.7)
        ax.set_ylim(0, top)
        ax.set_xticks(ticks)
        ax.tick_params(labelbottom=j == 2)
        ax.set_title(text, color=INK, pad=6, fontsize=10)
        if j < 2:
            ax.plot(x, series, color=color, linewidth=2.1)
            ax.plot(x[-1], series[-1], "o", color=color, markersize=6)
        else:
            ax.bar(x, series, width=.75, color=color)
            ax.axhline(4000, color=RED, linestyle=(0, (4, 3)), linewidth=1.5)
            ax.set_xlabel("Runde", color=GREY)
    save(fig, "v21_verlauf")


def v22():
    rows = json.loads((ROOT / "results/v22_staerker.json").read_text())["B"]
    values = sorted((round(x["q_without"], 9), round(x["q_with"], 9)) for x in rows)
    changes = [(i, b - a) for i, (a, b) in enumerate(values, 1) if b - a > 1e-7]
    if (len(rows) != 256 or len(changes) != 76 or
            any(b < a - 1e-7 or a < .25 <= b for a, b in values)):
        raise ValueError("Der Vergleich mit der Schranke hat sich geändert.")
    fig = sheet("V22    /    GRAD 5", "76 Verbesserungen, kein neuer Ausschluss",
                "Mit den Zusatzbedingungen steigt die Untergrenze q in 76 Fällen. Keiner erreicht dadurch neu ¼.")
    ax = axes(fig, .372, .331, [0, .125, .25, .375], ["0", "⅛", "¼", "⅜"])
    x = range(1, len(values) + 1)
    old, new = zip(*values)
    ax.set_xlim(0, 257)
    ax.set_ylim(0, .406)
    ax.set_xticks([])
    ax.axhline(.25, linestyle=(0, (4, 3)), color=RED, linewidth=1.7)
    ax.text(2, .263, "Ausschlussschwelle", color=RED, fontsize=10)
    ax.plot(x, old, color=BLUE, linewidth=2.3, label="ohne Zusatzbedingungen")
    ax.vlines([i for i, _ in changes], [old[i-1] for i, _ in changes],
              [new[i-1] for i, _ in changes], color=GREEN, linewidth=1)
    ax.scatter([i for i, _ in changes], [new[i-1] for i, _ in changes],
               color=GREEN, s=10, zorder=4, label="höherer Wert mit Zusatzbedingungen")
    ax.legend(loc="upper left", fontsize=9.6, borderaxespad=0, labelspacing=.25)
    ax = axes(fig, .123, .152, [0, .03, .06], ["0", "0,03", "0,06"])
    ax.set_title("Zuwachs von q", color=INK, fontsize=10, pad=6)
    ax.set_xlim(0, 257)
    ax.set_ylim(0, .065)
    ax.set_xticks([1, 32, 64, 96, 128, 160, 192, 224, 256])
    ax.bar(*zip(*changes), width=.9, color=GREEN)
    ax.set_xlabel("256 Knoten, sortiert nach q ohne Zusatzbedingungen", color=GREY)
    save(fig, "v22_schranke")


if __name__ == "__main__":
    setup()
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "4cols"})
    v21()
    v22()
