"""V14: Auszählung echter Triangulierungen für das Modell mit getypten grossen Naben
und gezielte Erzeugung von Triangulierungen mit grossen Graden.
"""
from __future__ import annotations

import numpy as np

from triangulations import Triangulation, random_min5
from v12_model import cls_of
from v12_real import oriented_links, vertex_states
from v14_model import UNTYPED_FROM


def counts14(model, t):
    """Zählwerte: x (dict kleiner Typ), xb (dict (D, Typindex)), y (dict), Z (dict (h, h'))."""
    m = model.m
    links, otris = oriented_links(t)
    info = vertex_states(m, t, links)
    x, xb, y, Z = {}, {}, {}, {}
    for v in range(t.n):
        d = t.deg(v)
        if v in info:
            ti, st = info[v]
            x[ti] = x.get(ti, 0) + 1
            for u, h in st.items():
                if u in info:
                    h2 = info[u][1][v]
                    Z[(h, h2)] = Z.get((h, h2), 0) + 1
        elif d < UNTYPED_FROM:
            word = [cls_of(t.deg(u)) for u in links[v]]
            key = (d, model.big_index(d, word))
            xb[key] = xb.get(key, 0) + 1
        else:
            lk = links[v]
            for j in range(d):
                key = (cls_of(t.deg(lk[j])), cls_of(t.deg(lk[j - 1])), cls_of(t.deg(lk[(j + 1) % d])))
                y[key] = y.get(key, 0) + 1
    return x, xb, y, Z, links, otris


def lp_vector(model, lp, pidx, x, xb, y, Z):
    """Zählwerte als Vektor in der Spaltenordnung von lp (alle Spalten erlaubt)."""
    m = model.m
    z = np.zeros(lp["A"].shape[1])
    for ti, c in x.items():
        z[ti] = c
    for key, c in y.items():
        z[lp["nx"] + m.y_index[key]] = c
    for (h, h2), c in Z.items():
        if h <= h2:
            z[lp["nx"] + lp["ny"] + pidx[(h, h2)]] = c
    for (D, ti), c in xb.items():
        z[lp["boff"][D] + ti] = c
    return z


def boost_degree(t, v, target, rng, max_steps=400):
    """Erhöht den Grad von v durch Flips von Kanten seines Links auf `target`.

    Ein Flip der Link-Kante (u, w) ersetzt sie durch die Kante von v zum
    gegenüberliegenden Knoten. Die Grade von u und w sinken um 1 und bleiben
    mindestens 5. Gibt False zurück, wenn kein zulässiger Flip mehr existiert."""
    steps = 0
    while t.deg(v) < target and steps < max_steps:
        steps += 1
        lk = t.link(v)
        cands = []
        for j in range(len(lk)):
            u, w = lk[j], lk[(j + 1) % len(lk)]
            if t.deg(u) <= 5 or t.deg(w) <= 5:
                continue
            x = [z for z in t.opp[(min(u, w), max(u, w))] if z != v][0]
            if x in t.adj[v]:
                continue
            cands.append((u, w))
        if not cands:
            return False
        t.flip(*rng.choice(cands))
    return t.deg(v) >= target


def big_degree_triangulation(n, targets, rng):
    """Triangulierung mit Minimalgrad 5, in der einige Knoten gezielt auf die
    Grade in `targets` gebracht werden."""
    t = random_min5(n, rng)
    for target in targets:
        v = rng.randrange(t.n)
        boost_degree(t, v, target, rng)
    t.check()
    assert min(t.degrees()) >= 5
    return t


def capped_antiprism(D):
    """Triangulierung mit zwei Knoten vom Grad D, deren Nachbarn alle den Grad 5 haben.

    Zwei Ringe aus je D Knoten bilden ein Antiprisma, jeder Ring bekommt einen
    Pol. Für D = 5 ist das der Ikosaeder. Die Triangulierung enthält das volle
    Rad (D; 5, ..., 5), das in zufälligen Triangulierungen für D >= 10 kaum vorkommt."""
    north, south = 2 * D, 2 * D + 1
    tris = []
    for i in range(D):
        a, b = i, (i + 1) % D
        c, d = D + i, D + (i + 1) % D
        tris += [(north, a, b), (a, c, b), (b, c, d), (south, d, c)]
    t = Triangulation(2 * D + 2, tris)
    t.check()
    return t


def plant(D, items, rng, n=110, steps=20000):
    """Echte Triangulierung mit einer Nabe vom Grad D, deren Link das Teilwort `items` enthält.

    items: Liste (Position, Grad) relativ zum Link der Nabe. Das Verfahren bringt
    einen Knoten einer Zufallstriangulierung auf den Grad D und ändert dann die
    Grade der Link-Knoten durch Flips von Kanten, die weder an der Nabe liegen
    noch im Link. Ein Flip wird nur behalten, wenn alle Grade mindestens 5
    bleiben und der Abstand zu den Zielgraden nicht wächst. Zufällige Flips
    ausserhalb des Links lösen Blockaden. Die Umgebung bleibt sonst zufällig.
    Rückgabe: (Triangulierung, Nabe) oder None, wenn die Zielgrade nicht erreicht werden."""
    t = random_min5(n, rng)
    cands = [v for v in range(t.n) if t.deg(v) <= D]
    h = rng.choice(cands)
    if not boost_degree(t, h, D, rng):
        return None
    link = t.link(h)
    target = {link[o]: c for o, c in items}

    def cost():
        return sum(abs(t.deg(v) - c) for v, c in target.items())

    def try_flip(u, w, cur):
        e = (min(u, w), max(u, w))
        if h in e or h in t.opp[e]:
            return cur
        x1, x2 = tuple(t.opp[e])
        if x2 in t.adj[x1] or t.deg(u) <= 5 or t.deg(w) <= 5:
            return cur
        t.flip(u, w)
        new = cost()
        if new > cur:
            t.flip(x1, x2)
            return cur
        return new

    cur = cost()
    edges = None
    for step in range(steps):
        if cur == 0:
            break
        if step % 3 == 2:
            # Zufälliger Flip, der die Zielgrade nicht verschlechtert.
            if edges is None or step % 300 == 2:
                edges = t.edges()
            u, w = rng.choice(edges)
            if (min(u, w), max(u, w)) in t.opp:
                cur = try_flip(u, w, cur)
            continue
        v = rng.choice([v for v, c in target.items() if t.deg(v) != c])
        if t.deg(v) > target[v]:
            # Grad senken: Kante von v nach aussen flippen.
            ws = [w for w in t.adj[v] if w != h]
            cur = try_flip(v, rng.choice(ws), cur)
        else:
            # Grad erhöhen: Kante gegenüber von v flippen.
            es = [e for e, o in ((e, t.opp[e]) for e in ((min(a, b), max(a, b)) for a in t.adj[v] for b in t.adj[v]
                                                          if a < b and b in t.adj[a])) if v in o]
            if es:
                cur = try_flip(*rng.choice(es), cur)
    if cur != 0:
        return None
    # Die Flips berühren weder die Kanten der Nabe noch die Kanten des Links.
    assert t.deg(h) == D and t.adj[h] == set(link) and all(link[i - 1] in t.adj[link[i]] for i in range(D))
    t.check()
    assert min(t.degrees()) >= 5
    return t, h
