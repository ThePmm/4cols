"""V11: Schrittweise Fassung der Ungleichung aus V7.

Der zusätzliche Knoten a wird Kante für Kante an den Ring gehängt. A_j ist die
Anzahl der Färbungen, wenn a mit den Ringknoten r_0 .. r_(j-1) verbunden ist:
    A_j(N) = Summe über Ringfärbungen c von N(c) * (4 - Anzahl Farben auf r_0..r_(j-1)).
Es gilt A_2 = 2 P und A_k = M. Die Vermutung aus V7 lautet A_k >= 2^(2-k) A_2.

Stärkere Frage: Gilt A_(j+1) >= A_j / 2 für jedes j von 2 bis k-1 und jede Lage
des Anfangs auf dem Ring? Dann folgte die Vermutung durch Multiplikation.
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np

from ringlib import dihedral_perms, ring_types
from v9_inner_cone import enumerate_vectors


def avail_weights(k, j):
    """Gewichte w[t] = mult(t) * (4 - Farben auf den ersten j Positionen), für alle Lagen.

    Rückgabe: Liste von Vektoren, einer je Diederbild (Duplikate entfernt)."""
    types = ring_types(k)
    out = {}
    for f, r, _ in dihedral_perms(k):
        w = []
        for t in types:
            nc = max(t) + 1
            mult = math.factorial(4) // math.factorial(4 - nc)
            first = {t[(f * p + r) % k] for p in range(j)}
            w.append(mult * (4 - len(first)))
        out[tuple(w)] = np.array(w, dtype=object)
    return list(out.values())


def main():
    max_ops = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    found = enumerate_vectors(max_ops, 8)
    res = {}
    for k in range(4, 9):
        W = {j: avail_weights(k, j) for j in range(2, k + 1)}
        worst = {j: None for j in range(2, k)}
        viol = {j: 0 for j in range(2, k)}
        for v, ops in found.get(k, []):
            for j in range(2, k):
                # Lagen von A_j und A_(j+1) gehören zusammen: gleiche Liste, gleicher Index
                for wj, wj1 in zip(W[j], W[j + 1]):
                    a = int((wj * v).sum())
                    b = int((wj1 * v).sum())
                    if a == 0:
                        continue
                    q = Fraction(b, a)
                    if worst[j] is None or q < worst[j][0]:
                        worst[j] = (q, [list(o) for o in ops])
                    if 2 * b < a:
                        viol[j] += 1
        res[k] = {str(j): {"min_ratio": str(worst[j][0]) if worst[j] else None, "violations": viol[j],
                           "ops": worst[j][1] if worst[j] else None} for j in range(2, k)}
        print(f"Ring {k}: {len(found.get(k, []))} Vektoren; kleinstes A_(j+1)/A_j je j: "
              + ", ".join(f"j={j}: {worst[j][0]} ({viol[j]} Verletzungen)" for j in range(2, k)))
    json.dump(res, open("../results/v11_stufen.json", "w"), indent=1)


if __name__ == "__main__":
    main()
