"""Hilfsfunktionen für V7: Stichproben, Ringgrössen, geodätische Kugeln, Isomorphie.

Für einen Knoten v vom Grad 5 liefert `ring5` die Fortsetzungszahlen N(x_i) und
N(y_i) der Fast-Triangulierung T - v. Die Indizes folgen der Aufgabenstellung:
x_i hat vier Farben, nur die Ringknoten i und i+2 sind gleich. y_i hat drei
Farben, i und i+2 sowie i+1 und i+3 sind gleich.
"""
from __future__ import annotations

import random
from itertools import combinations

from ringlib import canon
from triangulations import Triangulation, icosahedron, random_min5
from v7_count import ring_vector


def sample(n, i):
    """Stichprobe i zur Grösse n. Der Seed hängt nur von n und i ab."""
    return random_min5(n, random.Random(f"v7-{n}-{i}"))


def _ring_type(pairs):
    """Muster auf C_5, bei dem genau die angegebenen Paare gleich gefärbt sind."""
    lab = list(range(5))
    for a, b in pairs:
        lab[b % 5] = lab[a % 5]
    return canon(lab)


XT = [_ring_type([(i, i + 2)]) for i in range(5)]
YT = [_ring_type([(i, i + 2), (i + 1, i + 3)]) for i in range(5)]


def ring5(t, v, link=None):
    """(N(x_0..4), N(y_0..4)) für den Knoten v vom Grad 5."""
    _, d = ring_vector(t, v, link)
    assert set(d) <= set(XT) | set(YT)
    return [d.get(x, 0) for x in XT], [d.get(y, 0) for y in YT]


def gammas(x, y):
    return [x[i] + x[(i + 1) % 5] - y[i] for i in range(5)]


def ring6(t, v):
    """(fortsetzbare, alle) Färbungen von T - v, geteilt durch 24, und c(T)."""
    _, d = ring_vector(t, v)
    good = sum(a for k, a in d.items() if max(k) <= 2)
    # Bei zwei Ringfarben gibt es für v zwei Farben, bei drei genau eine.
    c = sum(a * (3 - max(k)) for k, a in d.items() if max(k) <= 2)
    return good, sum(d.values()), c


def separating(t):
    """Anzahl der trennenden Dreiecke und Anzahl der sehnenlosen 4-Kreise."""
    s3 = 0
    for u, w in t.edges():
        for x in t.adj[u] & t.adj[w]:
            if x > w and tuple(sorted((u, w, x))) not in t.tris:
                s3 += 1
    s4 = 0
    for a, b in combinations(range(t.n), 2):
        if b not in t.adj[a]:
            for x, y in combinations(t.adj[a] & t.adj[b], 2):
                if y not in t.adj[x]:
                    s4 += 1
    return s3, s4 // 2


def canonical_code(t, with_order=False):
    """Kanonischer Code der Triangulierung bis auf Isomorphie (mit Spiegelung).

    Mit with_order=True wird zusätzlich die Ordnung der Automorphismengruppe
    zurückgegeben, also die Anzahl der Startfahnen mit minimalem Code."""
    links = {v: t.link(v) for v in range(t.n)}
    # Orientierung konsistent machen: folgt w auf u im Link von v,
    # so folgt v auf w im Link von u.
    todo, seen = [0], {0}
    while todo:
        v = todo.pop()
        lk = links[v]
        for j, u in enumerate(lk):
            if u in seen:
                continue
            w = lk[(j + 1) % len(lk)]
            lu = links[u]
            if lu[(lu.index(w) + 1) % len(lu)] != v:
                lu.reverse()
            seen.add(u)
            todo.append(u)
    deg = t.degrees()
    rare = min(set(deg), key=lambda d: (deg.count(d), d))
    best, hits = None, 0
    for sgn in (1, -1):
        nxt = {v: {u: lk[(j + sgn) % len(lk)] for j, u in enumerate(lk)}
               for v, lk in links.items()}
        for a in range(t.n):
            if deg[a] != rare:
                continue
            for b in links[a]:
                num, ref, code = {a: 0, b: 1}, [b, a], []
                order = [a, b]
                for v in order:
                    u = ref[num[v]]
                    for _ in range(deg[v]):
                        if u not in num:
                            num[u] = len(num)
                            order.append(u)
                            ref.append(v)
                        code.append(num[u])
                        u = nxt[v][u]
                    code.append(-1)
                if best is None or code < best:
                    best, hits = code, 0
                hits += code == best
    return (tuple(best), hits) if with_order else tuple(best)


def geodesic(f):
    """Ikosaederkugel mit f^2 Dreiecken pro Fläche.

    Rückgabe: (Triangulation, Schlüsselliste). Ein Schlüssel beschreibt den
    Knoten durch seine baryzentrischen Gewichte bezüglich der Ikosaederecken."""
    ids, keys, tris = {}, [], []

    def node(face, w):
        k = tuple(sorted((v, x) for v, x in zip(face, w) if x))
        if k not in ids:
            ids[k] = len(keys)
            keys.append(k)
        return ids[k]

    for face in sorted(icosahedron().tris):
        for i in range(f):
            for j in range(f - i):
                k = f - 1 - i - j
                tris.append([node(face, w) for w in ((i + 1, j, k), (i, j + 1, k), (i, j, k + 1))])
                if k > 0:
                    tris.append([node(face, w) for w in
                                 ((i + 1, j + 1, k - 1), (i + 1, j, k), (i, j + 1, k))])
    t = Triangulation(len(keys), tris)
    t.check()
    d = t.degrees()
    assert t.n == 10 * f * f + 2 and d.count(5) == 12 and d.count(6) == t.n - 12
    return t, keys


def distances(t, s):
    d = {s: 0}
    todo = [s]
    for v in todo:
        for u in t.adj[v]:
            if u not in d:
                d[u] = d[v] + 1
                todo.append(u)
    return d
