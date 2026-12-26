"""V13: Flache Konfigurationen (alle Kernknoten vom Grad 6) mit dem schnellen Prüfer.

Der Kern ist die Vereinigung der abgeschlossenen Nachbarschaften einer Menge I
von Punkten des Dreiecksgitters. Alle Kernknoten haben Grad 6, der Ring besteht
aus den Gitternachbarn des Kerns. Laut Literatur ist der Fall mit einem Punkt
(Ring 12) C-reduzierbar, aber nicht D-reduzierbar, und eine grössere flache
Konfiguration ist D-reduzierbar.
"""
import itertools
import json
import time

import fastred
from v6_disks import disk_of

NB = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


class Lattice:
    """Ausschnitt des Dreiecksgitters als Wirt für disk_of."""

    def __init__(self, r=9):
        pts = [(i, j) for i in range(-r, r + 1) for j in range(-r, r + 1)]
        self.idx = {p: n for n, p in enumerate(pts)}
        self.n = len(pts)
        self.tris = set()
        self.adj = {n: set() for n in range(self.n)}
        for (i, j) in pts:
            for tri in (((i, j), (i + 1, j), (i, j + 1)), ((i + 1, j), (i, j + 1), (i + 1, j + 1))):
                if all(p in self.idx for p in tri):
                    t = tuple(sorted(self.idx[p] for p in tri))
                    self.tris.add(t)
                    for a, b in itertools.combinations(t, 2):
                        self.adj[a].add(b)
                        self.adj[b].add(a)

    def deg(self, v):
        return len(self.adj[v])


def closure(I):
    core = set()
    for (i, j) in I:
        core.add((i, j))
        for di, dj in NB:
            core.add((i + di, j + dj))
    return core


def canon(I):
    """Kanonische Form einer Punktmenge unter Verschiebung, Drehung und Spiegelung."""
    best = None
    pts = list(I)
    for refl in (False, True):
        cur = [(j, i) if refl else (i, j) for i, j in pts]
        for _ in range(6):
            cur = [(-j, i + j) for i, j in cur]          # Drehung um 60 Grad
            mi = min(cur)
            key = tuple(sorted((i - mi[0], j - mi[1]) for i, j in cur))
            if best is None or key < best:
                best = key
    return best


def animals(n_max):
    """Zusammenhängende Punktmengen bis n_max Punkte, je eine pro Symmetrieklasse."""
    seen = {canon([(0, 0)])}
    level = [((0, 0),)]
    out = [list(level)]
    for _ in range(n_max - 1):
        nxt = []
        for I in level:
            s = set(I)
            for (i, j) in I:
                for di, dj in NB:
                    p = (i + di, j + dj)
                    if p not in s:
                        c = canon(list(I) + [p])
                        if c not in seen:
                            seen.add(c)
                            nxt.append(c)
        level = nxt
        out.append(list(level))
    return out


def main():
    host = Lattice()
    fastred.prepare(*range(10, 19))
    rows = []
    for size, group in enumerate(animals(6), start=1):
        for I in group:
            core = closure(I)
            d = disk_of(host, {host.idx[p] for p in core})
            if d is None:
                continue
            ring, tris = d
            k = len(ring)
            if k > 18:
                continue
            t0 = time.time()
            try:
                r = fastred.check_disk(ring, tris)
            except ValueError as err:
                # Für manche Scheiben findet die Anbindung keine Schälfolge mit Zwischenring bis 18.
                print(f"|I| = {size}, Kern {len(core):2d}, Ring {k:2d}: übersprungen ({err})", flush=True)
                continue
            rows.append({"I": [list(p) for p in I], "inner_points": size, "n": len(core), "k": k, "ops": r.get("ops"),
                         "types": r["types"], "phi": r["phi"], "rest": r["rest"],
                         "d_reducible": r["d_reducible"], "seconds": round(time.time() - t0, 2)})
            print(f"|I| = {size}, Kern {len(core):2d}, Ring {k:2d}, k-n = {k - len(core):+d}, "
                  f"Phi {r['phi']}/{r['types']}, Rest {r['rest']}, "
                  f"D-reduzierbar: {'ja' if r['d_reducible'] else 'nein'}  ({rows[-1]['seconds']} s)", flush=True)
    json.dump(rows, open("../results/v13_flach.json", "w"), indent=1)


if __name__ == "__main__":
    main()
