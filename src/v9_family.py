"""V9: Die Doppelpyramiden-Familie am 4-Ring.

Ring (v0, u_1, v2, u_m), im Inneren der Pfad u_2 .. u_(m-1), jeder u_j mit v0
und v2 verbunden. Das Skript baut die Graphen mit den Schäl-Operatoren, vergleicht
die Zählvektoren mit der geschlossenen Formel und misst zwei Anteile:

- Anteil der Färbungen, die eine zusätzliche Sehne v0-v2 überleben,
- Anteil der Färbungen, die sich auf einen Knoten an allen vier Ringknoten fortsetzen.
"""
import json
from fractions import Fraction

import matplotlib.pyplot as plt

import plotstyle as ps
from ringlib import NearTri, run_ops


def family_ops(m):
    """Operatorfolge für die Doppelpyramide mit Pfadlänge m.

    Start: Ring [0, 1, 2] = (v0, u_1, u_2). E_1 setzt v2 auf die Kante (u_1, u_2),
    der Ring ist dann (v0, u_1, v2, u_2). Jeder weitere Schritt setzt u_(j+1) auf
    die Kante (v2, u_j) und schliesst danach die Ecke u_j mit der Kante (u_(j+1), v0).
    """
    ops = [('E', 1)]
    for _ in range(m - 2):
        ops += [('E', 2), ('C', 4)]
    return ops


def main():
    rows = []
    for m in range(2, 31):
        ops = family_ops(m)
        k, v = run_ops(ops, dtype=object)
        assert k == 4
        a, b, c, d = [int(x) for x in v]
        sign = (-1) ** (m - 1)
        assert a == (2 ** (m - 1) + 2 * sign) // 3 and b == (2 ** (m - 1) - sign) // 3, (m, a, b)
        assert (c, d) == ((1, 0) if m % 2 else (0, 1))
        if m <= 9:
            g = NearTri().apply(ops)
            assert not g.multi and [int(x) for x in g.nvec()] == [a, b, c, d]
            inner = g.interior()
            v0, v2 = g.ring[0], g.ring[2]
            assert all(v0 in g.adj[u] and v2 in g.adj[u] for u in inner)
        total = 12 * a + 24 * (b + c + d)
        chord = Fraction(24 * (c + d), total)
        apex = Fraction(12 * a + 24 * (b + c), total)
        rows.append({"m": m, "vector": [a, b, c, d], "chord": float(chord), "apex": float(apex),
                     "chord_exact": str(chord), "apex_exact": str(apex)})
    json.dump(rows, open("../results/v9_family.json", "w"), indent=1)
    print("Formel bestätigt für m = 2 bis 30, Graph geprüft bis m = 9")
    for r in rows[:6] + rows[-1:]:
        print(r["m"], r["vector"] if r["m"] < 12 else "…", r["chord_exact"], r["apex_exact"])

    ps.setup()
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    fig.subplots_adjust(top=0.82)
    ms = [r["m"] for r in rows if r["m"] <= 24]
    ax.plot(ms, [r["apex"] for r in rows if r["m"] <= 24], color=ps.SERIES[0], marker="o", ms=5,
            label="zusätzlicher Knoten an allen vier Ringknoten")
    ax.plot(ms, [r["chord"] for r in rows if r["m"] <= 24], color=ps.SERIES[1], marker="o", ms=5,
            label="zusätzliche Sehne zwischen den beiden Polen")
    ax.plot([2, 24], [0.5, 0.5], color=ps.TEXT2, lw=1.5, ls=(0, (6, 4)))
    ax.text(24.6, 0.5, "bewiesene Schranke 1/2\nfür den Knoten", color=ps.TEXT2, fontsize=8.5, va="center")
    ax.set_yscale("log")
    ax.set_xlim(1.5, 30)
    ax.set_xticks(range(2, 25, 2))
    ax.set_xlabel("Länge m des Pfads zwischen den Polen")
    ax.set_ylabel("Anteil der Färbungen, die sich fortsetzen")
    ax.legend(loc="lower left", fontsize=9)
    fig.text(0.125, 0.93, "Eine Sehne kann fast alle Färbungen verlieren, ein Knoten nicht",
             fontsize=11, fontweight="bold")
    fig.text(0.125, 0.88, "Doppelpyramiden am 4-Ring. Der Anteil für die Sehne halbiert sich mit jedem Schritt.",
             fontsize=8.5, color=ps.TEXT2)
    ps.save(fig, "../figures/v9_familie")


if __name__ == "__main__":
    main()
