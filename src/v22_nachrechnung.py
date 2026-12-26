"""V22, Teil A: Nachrechnung der Linearisierung an kleinen Triangulierungen.

Die Dualitätsaussage beruht darauf, dass die Anzahl der Färbungen einer
Triangulierung T = R u K linear im Zählvektor a des Rests ist:

    c(T) = sum_t mult_t * a_t * N_K[t] = a . (mult * N_K).

Dabei ist a = N_R der Zählvektor des Rests und N_K der Zählvektor der
Konfiguration K. Dieses Skript prüft die Formel an Triangulierungen, die aus
zwei Scheiben mit gemeinsamem Ring zusammengesetzt sind, durch vollständiges
Aufzählen der Färbungen: für T und für T - v, wobei v ein innerer Knoten des
Rests ist, also b = N_(R - v) die Rolle des Zählvektors ohne v spielt.

Geprüft wird zusätzlich das Verhältnis von a und b. Es gilt a_t <= 4 b_t, weil
jede Färbung von R - v höchstens vier Fortsetzungen auf v hat. Die in
`notes/fortsetzung.md` diskutierte Bedingung a <= b gilt dagegen nicht: zwei
Färbungen von R, die sich nur in der Farbe von v unterscheiden, haben dieselbe
Einschränkung auf R - v. Das Skript zählt die Ausnahmen und nennt das kleinste
Beispiel.

Aufruf aus `src`:  python3 v22_nachrechnung.py
Schreibt results/v22_nachrechnung.json.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

from v10_induktiv import weights
from v22_staerker import counts, degree, discs


def relabel(edges):
    """Knoten in sortierter Reihenfolge neu benennen, damit die Zählung lückenlos läuft."""
    vs = sorted({u for e in edges for u in e})
    name = {v: i for i, v in enumerate(vs)}
    return frozenset(tuple(sorted((name[a], name[b]))) for a, b in edges), len(vs)


def count_colorings(edges):
    """Anzahl der eigentlichen 4-Färbungen eines Graphen, vollständig aufgezählt."""
    edges, n = relabel(edges)
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    order = sorted(range(n), key=lambda v: -len(adj[v]))
    col = [-1] * n

    def rec(i):
        if i == n:
            return 1
        v = order[i]
        used = {col[u] for u in adj[v] if col[u] >= 0}
        total = 0
        for c in range(4):
            if c not in used:
                col[v] = c
                total += rec(i + 1)
                col[v] = -1
        return total

    return rec(0)


def ring_edges(k):
    return frozenset(tuple(sorted((i, (i + 1) % k))) for i in range(k))


def linear(k, m1, m2, verbose=True):
    """Vergleicht die gezählten Färbungen mit der linearen Formel."""
    re = ring_edges(k)
    n = k + m1 + m2
    mult, _ = weights(k)
    rows = []
    for e1 in discs(k, m1):
        for e2 in discs(k, m2):
            if e1 & e2 != re:
                continue
            # Innere Knoten der zweiten Scheibe verschieben, sonst fallen sie zusammen.
            shift = {v: v + m1 for v in range(k, k + m2)}
            e2s = frozenset(tuple(sorted((shift.get(a, a), shift.get(b, b)))) for a, b in e2)
            edges = e1 | e2s
            if len(edges) != 3 * n - 6:
                continue
            N1, _ = counts(k, m1, e1)
            a, minus = counts(k, m2, e2)
            c_direct = count_colorings(edges)
            c_formel = int(round(float(np.dot(mult, a.astype(float) * N1.astype(float)))))
            rec = {"k": k, "m1": m1, "m2": m2, "vertices": n,
                   "colorings": c_direct, "formula": c_formel,
                   "matches": c_direct == c_formel, "rest_vertices": []}
            for j in range(m2):
                v = k + m1 + j              # innerer Knoten der zweiten Scheibe, schon verschoben
                b = minus[j]
                c_v = count_colorings(frozenset(e for e in edges if v not in e))
                f_v = int(round(float(np.dot(mult, b.astype(float) * N1.astype(float)))))
                rec["rest_vertices"].append(
                    {"degree": degree(e2, k + j), "index": j,
                     "colorings_minus_v": c_v, "formula_minus_v": f_v,
                     "matches": c_v == f_v,
                     "a_le_4b": bool(np.all(a <= 4 * b)),
                     "a_le_b": bool(np.all(a <= b)),
                     "rest_vector_with_v": [int(x) for x in a],
                     "rest_vector_without_v": [int(x) for x in b]})
            rows.append(rec)
            if verbose:
                ok = rec["matches"] and all(r["matches"] for r in rec["rest_vertices"])
                print(f"  k {k}, m {m1}/{m2}: c(T) {c_direct} = Formel {c_formel}, "
                      f"c(T-v) {[r['colorings_minus_v'] for r in rec['rest_vertices']]} "
                      f"{'ok' if ok else 'ABWEICHUNG'}", flush=True)
    return rows


def main():
    plan = [(4, 0, 1), (4, 1, 1), (5, 0, 1), (5, 1, 1), (5, 1, 2),
            (6, 0, 1), (6, 1, 1), (7, 0, 1), (7, 1, 1)]
    out = []
    t0 = time.time()
    for k, m1, m2 in plan:
        print(f"Ring {k}, Scheiben mit {m1} und {m2} inneren Knoten", flush=True)
        out.append({"k": k, "m1": m1, "m2": m2, "cases": linear(k, m1, m2)})
    cases = [c for g in out for c in g["cases"]]
    rest = [r for c in cases for r in c["rest_vertices"]]
    ok = all(c["matches"] and all(r["matches"] for r in c["rest_vertices"]) for c in cases)
    le_b = [r for r in rest if not r["a_le_b"]]
    le_4b = [r for r in rest if not r["a_le_4b"]]
    print(f"{len(cases)} Triangulierungen und {len(rest)} Knoten v geprüft.")
    print(f"Formel c(T) und c(T-v) stimmen überall: {ok}")
    print(f"a <= 4 b gilt überall: {not le_4b}")
    print(f"a <= b verletzt in {len(le_b)} von {len(rest)} Fällen")
    if le_b:
        r = le_b[0]
        print(f"  kleinstes Beispiel: Ring {4}, Rad auf vier Ringknoten, v = Nabe;")
        print(f"  a = {r['rest_vector_with_v']}, b = {r['rest_vector_without_v']}")
    json.dump({"ok": bool(ok), "cases": len(cases), "rest_vertices": len(rest),
               "a_le_4b_violations": len(le_4b), "a_le_b_violations": len(le_b),
               "groups": out}, open("../results/v22_nachrechnung.json", "w"), indent=1)
    print(f"{time.time() - t0:.0f} s")
    return 0 if ok and not le_4b else 1


if __name__ == "__main__":
    sys.exit(main())
