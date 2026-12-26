"""Triangulierungen der Sphäre: Ikosaeder, Zufallserzeugung, Minimalgrad 5.

Eine Triangulierung wird als Liste von Dreiecken (Tripel von Knotennummern)
gehalten. Zufällige Triangulierungen entstehen als konvexe Hülle zufälliger
Punkte auf der Sphäre. Kantenflips heben anschliessend den Minimalgrad auf 5,
weil ein minimales Gegenbeispiel zum Vierfarbensatz keinen Knoten mit Grad
unter 5 enthält.
"""
from __future__ import annotations

import random

import numpy as np
from scipy.spatial import ConvexHull


class Triangulation:
    def __init__(self, n, tris):
        self.n = n
        self.tris = {tuple(sorted(t)) for t in tris}
        self.adj = {v: set() for v in range(n)}
        self.opp = {}   # Kante (u<w) -> Menge der gegenüberliegenden Knoten
        for t in self.tris:
            self._add(t)

    def _add(self, t):
        a, b, c = t
        for u, w, x in ((a, b, c), (a, c, b), (b, c, a)):
            self.adj[u].add(w)
            self.adj[w].add(u)
            self.opp.setdefault((min(u, w), max(u, w)), set()).add(x)

    def deg(self, v):
        return len(self.adj[v])

    def degrees(self):
        return [len(self.adj[v]) for v in range(self.n)]

    def edges(self):
        return sorted(self.opp)

    def flip(self, u, w):
        """Ersetzt die Kante (u, w) durch die Kante zwischen den beiden
        gegenüberliegenden Knoten. Gibt False zurück, wenn diese schon existiert."""
        e = (min(u, w), max(u, w))
        v, x = tuple(self.opp[e])
        if x in self.adj[v]:
            return False
        tris = set(self.tris)
        tris.discard(tuple(sorted((u, w, v))))
        tris.discard(tuple(sorted((u, w, x))))
        tris.add(tuple(sorted((v, x, u))))
        tris.add(tuple(sorted((v, x, w))))
        self.__init__(self.n, tris)
        return True

    def check(self):
        """Prüft die Euler-Formel und dass jede Kante an genau zwei Dreiecken liegt."""
        e = len(self.opp)
        assert all(len(o) == 2 for o in self.opp.values())
        assert self.n - e + len(self.tris) == 2
        return True

    def link(self, v):
        """Nachbarn von v in zyklischer Reihenfolge."""
        nb = {}
        for t in self.tris:
            if v in t:
                a, b = [x for x in t if x != v]
                nb.setdefault(a, []).append(b)
                nb.setdefault(b, []).append(a)
        start = next(iter(nb))
        order = [start]
        prev, cur = None, start
        while True:
            nxt = [x for x in nb[cur] if x != prev]
            nx = nxt[0]
            if nx == start:
                break
            order.append(nx)
            prev, cur = cur, nx
            if len(order) > len(nb):
                raise ValueError("Link ist kein Kreis")
        return order


def icosahedron():
    tris = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 1),
            (1, 6, 2), (2, 7, 3), (3, 8, 4), (4, 9, 5), (5, 10, 1),
            (1, 10, 6), (2, 6, 7), (3, 7, 8), (4, 8, 9), (5, 9, 10),
            (11, 6, 7), (11, 7, 8), (11, 8, 9), (11, 9, 10), (11, 10, 6)]
    t = Triangulation(12, tris)
    t.check()
    return t


def random_triangulation(n, rng):
    """Konvexe Hülle von n zufälligen Punkten auf der Sphäre."""
    seed = rng.randrange(2 ** 31)
    g = np.random.default_rng(seed)
    pts = g.normal(size=(n, 3))
    pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    hull = ConvexHull(pts)
    t = Triangulation(n, [tuple(int(x) for x in s) for s in hull.simplices])
    t.check()
    return t


def raise_min_degree(t, rng, target=5, max_steps=200000):
    """Hebt den Minimalgrad durch Kantenflips auf `target`.

    Ein Flip der Kante (u, w) im Link eines Knotens v erhöht den Grad von v und
    senkt die Grade von u und w. Gewählt werden Flips, die das Defizit
    sum(max(0, target - grad)) nicht erhöhen. Gibt False zurück, wenn die
    Schrittgrenze erreicht wird."""
    def deficit():
        return sum(max(0, target - d) for d in t.degrees())

    cur = deficit()
    steps = 0
    while cur > 0 and steps < max_steps:
        steps += 1
        low = [v for v in range(t.n) if t.deg(v) < target]
        v = rng.choice(low)
        lk = t.link(v)
        cands = []
        for j in range(len(lk)):
            u, w = lk[j], lk[(j + 1) % len(lk)]
            x = [y for y in t.opp[(min(u, w), max(u, w))] if y != v][0]
            if x in t.adj[v]:
                continue
            new = cur
            new -= 1                                    # v gewinnt einen Grad
            new += (1 if t.deg(u) <= target else 0)
            new += (1 if t.deg(w) <= target else 0)
            new -= (1 if t.deg(x) < target else 0)
            cands.append((new, rng.random(), u, w))
        if not cands:
            e = rng.choice(t.edges())
            t.flip(*e)
            cur = deficit()
            continue
        cands.sort()
        new, _, u, w = cands[0]
        if new <= cur or rng.random() < 0.1:
            t.flip(u, w)
            cur = deficit()
    return cur == 0


def random_min5(n, rng, tries=50):
    """Zufällige Triangulierung mit n Knoten und Minimalgrad 5."""
    for _ in range(tries):
        t = random_triangulation(n, rng)
        if raise_min_degree(t, rng):
            t.check()
            return t
    raise RuntimeError(f"keine Triangulierung mit Minimalgrad 5 für n = {n} gefunden")


def four_color(t, order=None):
    """Exakte 4-Färbung durch Backtracking (DSATUR-Reihenfolge). None, wenn keine existiert."""
    col = {}

    def pick():
        best, bk = None, None
        for v in range(t.n):
            if v in col:
                continue
            used = {col[u] for u in t.adj[v] if u in col}
            key = (len(used), len(t.adj[v]))
            if bk is None or key > bk:
                best, bk = v, key
        return best

    def rec():
        if len(col) == t.n:
            return True
        v = pick()
        used = {col[u] for u in t.adj[v] if u in col}
        for c in range(4):
            if c not in used:
                col[v] = c
                if rec():
                    return True
                del col[v]
        return False

    return dict(col) if rec() else None


if __name__ == "__main__":
    rng = random.Random(7)
    ico = icosahedron()
    print("Ikosaeder: Grade", sorted(set(ico.degrees())), "färbbar:", four_color(ico) is not None)
    for n in (14, 20, 40, 80):
        t = random_min5(n, rng)
        d = t.degrees()
        print(f"n = {n:3d}: Minimalgrad {min(d)}, Maximalgrad {max(d)}, "
              f"Anzahl Grad 5: {d.count(5)}, färbbar: {four_color(t) is not None}")
