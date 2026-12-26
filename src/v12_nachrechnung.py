"""Unabhängige Nachrechnung der unteren Schranke 1/6 aus V12.

Baut die Triangulierung des abgestumpften Würfels mit einem Knoten in jedem
Achteck ohne Code aus V12 und prüft drei Aussagen: die Grade, den Typ der Knoten
vom Grad 5 und die D-Reduzierbarkeit der Scheiben aus zusammenhängenden
Knotenmengen.
"""
import itertools
import json
from collections import Counter
from fractions import Fraction

import fastred
from v6_disks import disk_of


class Host:
    def __init__(self):
        self.idx = {}
        for c in itertools.product((0, 1), repeat=3):
            for a in range(3):
                self.idx[(c, a)] = len(self.idx)
        tris = []
        for c in itertools.product((0, 1), repeat=3):
            tris.append(tuple(self.idx[(c, a)] for a in range(3)))
        self.centers = []
        for f in range(3):
            for s in (0, 1):
                z = len(self.idx) + len(self.centers)
                self.centers.append(z)
                a, b = [x for x in range(3) if x != f]
                for c in itertools.product((0, 1), repeat=3):
                    if c[f] != s:
                        continue
                    tris.append((z, self.idx[(c, a)], self.idx[(c, b)]))
                    for x in (a, b):
                        c2 = list(c)
                        c2[x] ^= 1
                        c2 = tuple(c2)
                        if c < c2:
                            tris.append((z, self.idx[(c, x)], self.idx[(c2, x)]))
        self.n = len(self.idx) + len(self.centers)
        self.tris = {tuple(sorted(t)) for t in tris}
        self.adj = {v: set() for v in range(self.n)}
        for t in self.tris:
            for u, v in itertools.combinations(t, 2):
                self.adj[u].add(v)
                self.adj[v].add(u)

    def deg(self, v):
        return len(self.adj[v])


def connected_subsets(host, allowed, max_size):
    """Alle zusammenhängenden Teilmengen von allowed bis max_size Knoten."""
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
    assert len(h.tris) == 2 * h.n - 4
    small = [v for v in range(h.n) if h.deg(v) == 5]
    # Typ jedes Knotens vom Grad 5 als Multimenge der Nachbargrade.
    types = Counter(tuple(sorted(h.deg(w) for w in h.adj[v])) for v in small)
    y = sum(h.deg(v) for v in range(h.n) if h.deg(v) >= 8)
    value = Fraction(sum(6 - h.deg(v) for v in small) - Fraction(y, 4), len(small) + y)
    print("Grade:", dict(degs), "| Nachbargrade der Knoten vom Grad 5:", dict(types), "| Zielwert:", value)

    fastred.prepare(*range(5, 15))
    out = {"degrees": {str(k): v for k, v in degs.items()}, "value": str(value), "runs": []}
    for label, allowed, max_size, need_big in (("nur Grad 5", set(small), 8, False),
                                               ("mit Grad 8", set(range(h.n)), 7, True)):
        tested = red = skipped = 0
        keys = {}
        for s in connected_subsets(h, allowed, max_size):
            big = [v for v in s if h.deg(v) == 8]
            if need_big and len(big) != 1:
                continue
            d = disk_of(h, set(s))
            if d is None:
                skipped += 1
                continue
            ring, tris = d
            if len(ring) > 14 or len(set(ring)) != len(ring):
                skipped += 1
                continue
            try:
                r = fastred.check_disk(ring, tris)
            except ValueError:
                skipped += 1
                continue
            tested += 1
            if r["d_reducible"]:
                red += 1
                key = (r["k"], len(s), tuple(sorted(h.deg(v) for v in s)))
                keys[key] = keys.get(key, 0) + 1
        smallest = sorted(keys)[:3]
        print(f"{label}: getestet {tested}, D-reduzierbar {red}, übersprungen {skipped}, kleinste: {smallest}")
        out["runs"].append({"label": label, "max_size": max_size, "tested": tested, "d_reducible": red,
                            "skipped": skipped, "smallest": [list(map(str, k)) for k in smallest]})
    json.dump(out, open("../results/v12_nachrechnung.json", "w"), indent=1)


if __name__ == "__main__":
    main()
