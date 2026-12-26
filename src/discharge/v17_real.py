"""Regeln und Cartwheels in echten Triangulierungen (Meilenstein M1).

Zwei getrennte Rechenwege für die Endladung eines Knotens:

- `global_charge` wendet jede Regel direkt in der Triangulierung an. Der
  Regelknoten v_i ist der dritte Knoten des Dreiecks über einer gerichteten
  Kante zweier früherer Regelknoten (Tabellen U und V der Regeldatei).
- `cartwheel_charge` liest das Cartwheel eines Knotens ab (Grade an den
  Positionen 0..5d) und wertet die Outlets des Grades d aus.

Beide Wege verlangen nicht, dass die abgelaufenen Knoten verschieden sind. In
einer Triangulierung mit kurzen trennenden Kreisen kann eine Position des
Cartwheel deshalb zweimal denselben Knoten treffen. `cartwheel` meldet das im
Feld `honest`.
"""
from __future__ import annotations

from . import v17_base as B


def orient(t):
    """Gerichtete Dreiecke einer Triangulierung der Sphäre.

    Liefert nxt mit nxt[(u, v)] = w für jedes Dreieck u, v, w in einheitlichem
    Umlaufsinn. Jede gerichtete Kante liegt in genau einem Dreieck."""
    by_edge = {}
    for tr in t.tris:
        a, b, c = tr
        for u, v in ((a, b), (b, c), (a, c)):
            by_edge.setdefault((min(u, v), max(u, v)), []).append(tr)
    nxt = {}
    first = next(iter(t.tris))
    todo = [first]
    seen = {first}
    a, b, c = first
    for u, v, w in ((a, b, c), (b, c, a), (c, a, b)):
        nxt[(u, v)] = w
    while todo:
        tr = todo.pop()
        a, b, c = tr
        if nxt.get((a, b)) != c:            # tr ist als (a, c, b) orientiert
            b, c = c, b
        for u, v in ((a, b), (b, c), (c, a)):
            for other in by_edge[(min(u, v), max(u, v))]:
                if other in seen:
                    continue
                seen.add(other)
                w = [x for x in other if x != u and x != v][0]
                # Das Nachbardreieck durchläuft die gemeinsame Kante umgekehrt.
                nxt[(v, u)] = w
                nxt[(u, w)] = v
                nxt[(w, v)] = u
                todo.append(other)
    assert len(nxt) == 3 * len(t.tris)
    return nxt


def global_flows(t, nxt, rules):
    """Ladung, die die Regeln über jede gerichtete Kante schicken."""
    deg = t.degrees()
    flow = {}
    for (s, tt) in list(nxt):
        total = 0
        for number, mirrored, ent in rules:
            v = {0: s, 1: tt}
            ok = True
            for z, lo, up in ent:
                if z >= 2:
                    a, b = (B.V[z], B.U[z]) if mirrored else (B.U[z], B.V[z])
                    v[z] = nxt[(v[a], v[b])]
                dz = deg[v[z]]
                if dz < lo or (up < B.INF and dz > up):
                    ok = False
                    break
            if ok:
                total += 1
        if total:
            flow[(s, tt)] = total
    return flow


def global_charge(t, nxt, rules):
    """Endladung jedes Knotens: 10 * (6 - Grad) plus Zufluss minus Abfluss."""
    deg = t.degrees()
    ch = [10 * (6 - dv) for dv in deg]
    for (s, tt), q in global_flows(t, nxt, rules).items():
        ch[s] -= q
        ch[tt] += q
    return ch


def cartwheel(t, nxt, v):
    """Liest das Cartwheel mit Nabe v ab.

    Liefert (d, gamma, vert, honest). `gamma[p]` ist der Grad an der Position
    p (auf 12 begrenzt) oder None, wenn es die Position nicht gibt. Fächer
    werden für jede Speiche abgelaufen, eine Position erhalten sie nur bei
    Speichengrad bis 8. `honest` sagt, ob alle Knoten der zweiten Nachbarschaft
    verschieden sind."""
    deg = t.degrees()
    d = deg[v]
    vert = [None] * (5 * d + 1)
    vert[0] = v
    s = min(t.adj[v])
    for i in range(1, d + 1):
        vert[i] = s
        s = nxt[(v, s)]
    assert s == vert[1]
    allv = [v] + vert[1:d + 1]
    for i in range(1, d + 1):
        h = d if i == 1 else i - 1
        vert[d + h] = nxt[(vert[i], vert[h])]
    allv += vert[d + 1:2 * d + 1]
    for i in range(1, d + 1):
        a = vert[2 * d if i == 1 else d + i - 1]
        b = vert[d + i]
        k = deg[vert[i]]
        x = a
        for j in range(k - 5):
            x = nxt[(vert[i], x)]
            allv.append(x)
            if k <= 8:
                vert[(j + 2) * d + i] = x
        assert nxt[(vert[i], x)] == b
    gamma = [None if x is None else min(deg[x], B.INF) for x in vert]
    return d, gamma, vert, len(set(allv)) == len(allv)


def cartwheel_charge(d, gamma, outs):
    """Endladung der Nabe aus den Outlets des Grades d."""
    n = 10 * (6 - d)
    for x in range(d):
        for t in outs:
            ok = True
            for p, lo, up in zip(t.pos, t.low, t.upp):
                g = gamma[B.rot(p, x, d)]
                if g is None or g < lo or g > up:
                    ok = False
                    break
            if ok:
                n += t.value
    return n


def exact_axle(d, gamma):
    """Axle, mit dem genau dieses Cartwheel verträglich ist. Grade ab 9
    unterscheidet ein Axle ausserhalb der Nabe nicht."""
    low, upp = B.trivial_axle(d)
    for p in range(1, 5 * d + 1):
        g = gamma[p]
        if g is None:
            continue
        if g <= 8:
            low[p] = upp[p] = g
        else:
            low[p] = 9
    return low, upp
