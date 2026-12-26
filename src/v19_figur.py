"""V19: Abbildung zum Verlauf der Schleife.

Zeigt die Zahl der offenen Fälle für den Grad 7 nach jedem Durchgang. Die
Zahlen stammen aus results/v19_work/schleife.jsonl. Die Beschriftung nennt
die Zahl der neuen Regeln, die nach dem Kürzen des Durchgangs bleiben.

Aufruf:  python3 v19_figur.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt

import plotstyle as ps

ROOT = Path(__file__).resolve().parent.parent


def main():
    rows = [json.loads(line) for line in
            (ROOT / "results" / "v19_work" / "schleife.jsonl").read_text().split("\n") if line.strip()]
    rows.sort(key=lambda r: r["durchgang"])
    xs = [0] + [r["durchgang"] for r in rows]
    ys = [rows[0]["offen_vorher"]] + [r["offen_nachher"] for r in rows]
    ps.setup()
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ax.plot(xs, ys, marker="o", color=ps.SERIES[0], zorder=3)
    for x, y in zip(xs, ys):
        ax.annotate(str(y), (x, y), textcoords="offset points", xytext=(7, 7), ha="left",
                    fontsize=9, color=ps.TEXT)
    # Zahl der neuen Regeln je Durchgang in einer Zeile über der Kurve, damit
    # die Beschriftung die Linie nicht kreuzt.
    top = max(ys) * 1.17
    for r in rows:
        ax.annotate(f"+{r['regeln_neu']} " + ("Regel" if r["regeln_neu"] == 1 else "Regeln"), (r["durchgang"] - 0.5, top), ha="center",
                    va="center", fontsize=8.5, color=ps.TEXT2)
    ax.set_xticks(xs)
    ax.set_xticklabels(["L_42"] + [f"Durchgang {x}" for x in xs[1:]])
    ax.set_ylim(0, max(ys) * 1.24)
    ax.set_ylabel("offene Fälle, Grad 7, Ring bis 15")
    ax.set_title("Offene Fälle nach jedem Durchgang der Regelsuche")
    ax.grid(axis="x", visible=False)
    ps.save(fig, str(ROOT / "figures" / "v19_schleife"))


if __name__ == "__main__":
    main()
