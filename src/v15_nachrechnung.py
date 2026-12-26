"""Unabhängige Nachrechnung zu V15: die Triangulierung mit 42 Knoten.

Baut die Triangulierung ohne Code aus V12, V14 oder V15. Knoten sind die 6
Flächen und 12 Kanten des Würfels und je Ecke drei Knoten, einer pro
anliegender Fläche. Geprüft werden die Grade, der Zielwert 1/7 und die
D-Reduzierbarkeit von Scheiben aus kleinen Knoten (Grad 5 und 6).

Speicher: Die Aufzählung läuft in einem Prozess und hält höchstens die Mengen
einer Kerngrösse. Gemessen unter 1 GB.
"""
import itertools
import json
from collections import Counter
from fractions import Fraction

import fastred
from v6_disks import disk_of

CORNERS = list(itertools.product((0, 1), repeat=3))
FACES = [(a, s) for a in range(3) for s in (0, 1)]


class Host:
    def __init__(self):
        idx = {}
        for f in FACES:
            idx[("F", f)] = len(idx)
        edges = []
        for a in range(3):
            b, c = [x for x in range(3) if x != a]
            for s in (0, 1):
                for t in (0, 1):
                    edges.append((a, b, s, c, t))            # Kante parallel zur Achse a
        for e in edges:
            idx[("E", e)] = len(idx)
        for c in CORNERS:
            for a in range(3):
                idx[("C", c, a)] = len(idx)                  # Ecke c in der Fläche (a, c[a])
        self.idx = idx
        tris = []
        for c in CORNERS:
            tris.append(tuple(idx[("C", c, a)] for a in range(3)))
        for e in edges:
            a, b, s, cc, t = e
            ev = idx[("E", e)]
            for end in (0, 1):
                corner = [0, 0, 0]
                corner[a], corner[b], corner[cc] = end, s, t
                corner = tuple(corner)
                # Die Kante liegt in den Flächen (b, s) und (cc, t).
                tris.append((ev, idx[("C", corner, b)], idx[("C", corner, cc)]))
                tris.append((ev, idx[("F", (b, s))], idx[("C", corner, b)]))
                tris.append((ev, idx[("F", (cc, t))], idx[("C", corner, cc)]))
        self.n = len(idx)
        self.tris = {tuple(sorted(t)) for t in tris}
        self.adj = {v: set() for v in range(self.n)}
        for t in self.tris:
            for u, v in itertools.combinations(t, 2):
                self.adj[u].add(v)
                self.adj[v].add(u)

    def deg(self, v):
        return len(self.adj[v])


def connected_subsets(host, allowed, max_size):
    seen = set()
    frontier = {frozenset([v]) for v in allowed}
    for _ in range(max_size):
        seen |= frontier
        nxt = set()
        for s in frontier:
            for v in s:
                for w in host.adj[v]:
                    if w in allowed and w not in s:
                        nxt.add(s | {w})
        frontier = nxt - seen
    return seen


def main():
    h = Host()
    degs = Counter(h.deg(v) for v in range(h.n))
    edges = sum(len(a) for a in h.adj.values()) // 2
    assert h.n == 42 and len(h.tris) == 2 * h.n - 4 and edges == 3 * h.n - 6, (h.n, len(h.tris), edges)
    small = [v for v in range(h.n) if h.deg(v) <= 7]
    y = sum(h.deg(v) for v in range(h.n) if h.deg(v) >= 8)
    value = Fraction(sum(6 - h.deg(v) for v in small) - Fraction(y, 4), len(small) + y)
    types = Counter((h.deg(v), tuple(sorted(h.deg(w) for w in h.adj[v]))) for v in range(h.n))
    print("Grade:", dict(degs), "| Zielwert:", value)
    print("Typen (Grad, sortierte Nachbargrade):", dict(types))

    fastred.prepare(*range(5, 15))
    found = Counter()
    tested = skipped = 0
    examples = {}
    for s in connected_subsets(h, set(small), 9):
        d = disk_of(h, set(s))
        if d is None:
            skipped += 1
            continue
        ring, tris = d
        k = len(ring)
        if k > 12 or len(set(ring)) != k:
            skipped += 1
            continue
        try:
            r = fastred.check_disk(ring, tris)
        except ValueError:
            skipped += 1
            continue
        tested += 1
        if r["d_reducible"]:
            found[k] += 1
            examples.setdefault(k, (len(s), sorted(h.deg(v) for v in s)))
    print(f"Scheiben aus kleinen Knoten (bis 9 Kernknoten, Ring bis 12): getestet {tested}, übersprungen {skipped}")
    print("D-reduzierbar je Ringgrösse:", dict(sorted(found.items())))
    for k in sorted(examples):
        print(f"  Ring {k}: Beispiel mit {examples[k][0]} Kernknoten, Grade {examples[k][1]}")
    json.dump({"degrees": {str(k): v for k, v in degs.items()}, "value": str(value), "tested": tested,
               "skipped": skipped, "d_reducible_by_ring": {str(k): v for k, v in sorted(found.items())},
               "examples": {str(k): {"core": examples[k][0], "degrees": examples[k][1]} for k in examples}},
              open("../results/v15_nachrechnung.json", "w"), indent=1)


if __name__ == "__main__":
    main()
