"""V17: Abbildung der Zeilenzahlen je Nabengrad.

Vergleicht die Länge der eigenen Fallunterscheidungen (M3 mit U_2822 und, wenn
vorhanden, M4 mit der eigenen Liste U') mit den veröffentlichten Beweisskripten
von Steinberger. Die Zahlen stammen aus results/v17_m3.json und
results/v17_m4.json.

Aufruf:  python3 v17_figur.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt

import plotstyle as ps

ROOT = Path(__file__).resolve().parent.parent
PUBLISHED = {5: 96, 6: 1656, 7: 76098, 8: 69592, 9: 14240, 10: 3118, 11: 442}


def fmt(n):
    return f"{n:,}".replace(",", " ")


def main():
    m3 = json.loads((ROOT / "results" / "v17_m3.json").read_text())
    degs = list(range(5, 12))
    series = [("Steinberger, veröffentlicht", [PUBLISHED[d] for d in degs]),
              ("V17 mit U_2822 (M3)", [m3[str(d)]["lines"] for d in degs])]
    m4_path = ROOT / "results" / "v17_m4.json"
    if m4_path.exists():
        r2 = json.loads(m4_path.read_text()).get("runde2", {})
        vals = [r2.get(str(d), {}).get("lines") for d in degs]
        if all(vals):
            series.append(("V17 mit eigener Liste U' (M4)", vals))

    ps.setup()
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    for (name, vals), color in zip(series, ps.SERIES):
        ax.plot(degs, vals, marker="o", color=color, label=name, zorder=3)
    # Zahlen stehen nur am Grad 7 (grösste Fallzahl) und am Grad 11 (Ende der
    # Reihen). Alle Werte stehen in der Tabelle der Notiz.
    offsets = ((0, 10), (0, 10), (30, -16))
    for (name, vals), off in zip(series, offsets):
        ax.annotate(fmt(vals[2]), (degs[2], vals[2]), textcoords="offset points",
                    xytext=off, ha="center", fontsize=9, color=ps.TEXT)
        ax.annotate(fmt(vals[-1]), (degs[-1], vals[-1]), textcoords="offset points",
                    xytext=(9, -3), ha="left", fontsize=9, color=ps.TEXT)
    ax.set_yscale("log")
    ax.set_ylim(40, 250000)
    ax.set_xlim(4.7, 11.6)
    ax.set_xticks(degs)
    ax.set_xlabel("Grad der Nabe")
    ax.set_ylabel("Zeilen der Fallunterscheidung")
    ax.set_title("Länge der Fallunterscheidung je Nabengrad")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right")
    ps.save(fig, str(ROOT / "figures" / "v17_zeilen"))


if __name__ == "__main__":
    main()
