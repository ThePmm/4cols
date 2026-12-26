"""Kempes Färbungsverfahren von 1879 auf ebenen Triangulierungen.

Das Verfahren entfernt wiederholt einen Knoten mit aktuellem Grad höchstens 5
und setzt die Knoten in umgekehrter Reihenfolge wieder ein. Fehlt beim Einsetzen
eine freie Farbe, tauscht es Farben entlang von Kempe-Ketten.

Geometrie des Doppeltauschs
---------------------------
Der Knoten v hat fünf Nachbarn w0..w4 in zyklischer Reihenfolge mit den Farben
r, x, r, y, z. Die Farbe x steht zwischen den beiden r-Nachbarn.

- Verläuft eine x-y-Kette von w1 nach w3, bildet sie mit v eine geschlossene
  Kurve. Auf der einen Seite liegt w2, auf der anderen liegen w4 und w0. Die
  r-z-Kette von w2 erreicht den z-Nachbarn w4 deshalb nicht.
- Verläuft eine x-z-Kette von w1 nach w4, bildet auch sie mit v eine
  geschlossene Kurve. Auf der einen Seite liegt w0, auf der anderen liegen w2
  und w3. Die r-y-Kette von w0 erreicht den y-Nachbarn w3 deshalb nicht.

Kempe tauscht zuerst r-z an w2 und danach r-y an w0. Beide Trennaussagen gelten
für die Färbung vor dem ersten Tausch. Der erste Tausch verändert z-Knoten und
kann die x-z-Kette unterbrechen. Dann kann die r-y-Kette von w0 den Nachbarn w3
erreichen. Der zweite Tausch gibt w3 in diesem Fall die Farbe r, und r wird
nicht frei.

Sind Nachbarn von v bereits entfernt, können zwei aufeinanderfolgende Nachbarn
nicht adjazent sein und dieselbe Farbe tragen (Muster r, r, x, y, z). Dieser
Fall lässt sich wie Grad 4 mit einem Tausch korrekt lösen.
"""
from __future__ import annotations


def links(t):
    """Zyklische Nachbarlisten aller Knoten, berechnet in einem Durchlauf.

    Gleiches Ergebnis wie `Triangulation.link` bis auf Startpunkt und
    Umlaufsinn. `link` durchsucht pro Aufruf alle Dreiecke."""
    nb = [{} for _ in range(t.n)]
    for a, b, c in t.tris:
        for v, p, q in ((a, b, c), (b, a, c), (c, a, b)):
            nb[v].setdefault(p, []).append(q)
            nb[v].setdefault(q, []).append(p)
    out = []
    for v in range(t.n):
        start = min(nb[v])
        order, prev, cur = [start], None, start
        while True:
            p, q = nb[v][cur]
            nx = q if p == prev else p
            if nx == start:
                break
            order.append(nx)
            prev, cur = cur, nx
        assert len(order) == len(nb[v])
        out.append(order)
    return out


def chain(adj, col, s, a, b):
    """Knotenmenge der a-b-Kette durch s. Ungefärbte Knoten fehlen in `col`."""
    assert col[s] in (a, b)
    seen = {s}
    stack = [s]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in seen and col.get(w) in (a, b):
                seen.add(w)
                stack.append(w)
    return seen


def chain_path(adj, col, s, e, a, b):
    """Kürzester Weg von s nach e in der a-b-Kette, None ohne Verbindung."""
    par = {s: None}
    queue = [s]
    for u in queue:
        if u == e:
            path = []
            while u is not None:
                path.append(u)
                u = par[u]
            return path[::-1]
        for w in sorted(adj[u]):
            if w not in par and col.get(w) in (a, b):
                par[w] = u
                queue.append(w)
    return None


def swap(col, ch, a, b):
    for u in ch:
        col[u] = b if col[u] == a else a


def is_proper(adj, col):
    return all(col[u] != col[w] for u in col for w in adj[u] if w in col)


def elimination_order(t, rng):
    """Entfernt zufällige Knoten mit aktuellem Grad höchstens 5."""
    deg = t.degrees()
    alive = [True] * t.n
    cand = [v for v in range(t.n) if deg[v] <= 5]
    in_cand = set(cand)
    order = []
    while cand:
        j = rng.randrange(len(cand))
        cand[j], cand[-1] = cand[-1], cand[j]
        v = cand.pop()
        alive[v] = False
        order.append(v)
        for u in sorted(t.adj[v]):
            if alive[u]:
                deg[u] -= 1
                if deg[u] <= 5 and u not in in_cand:
                    in_cand.add(u)
                    cand.append(u)
    assert len(order) == t.n    # folgt aus der Euler-Formel
    return order


def normal_form(nbrs, col):
    """Dreht fünf Nachbarn so, dass die Farben r, x, r, y, z lauten.

    Gibt None zurück, wenn die doppelte Farbe auf zwei aufeinanderfolgenden
    Nachbarn liegt."""
    for s in range(5):
        w = nbrs[s:] + nbrs[:s]
        if col[w[0]] == col[w[2]]:
            return w
    return None


def double_swap(adj, col, w):
    """Kempes Doppeltausch in Normalform w0..w4. Verändert `col` nicht.

    Setzt voraus, dass die x-y-Kette w1-w3 und die x-z-Kette w1-w4 existieren.
    Rückgabe: dict mit den Färbungen nach dem ersten und dem zweiten Tausch und
    den Zusatzbefunden für die umgekehrte Reihenfolge und für die gleichzeitige
    Lesart. Bei der gleichzeitigen Lesart stammen beide Ketten aus der Färbung
    vor dem ersten Tausch. Sie scheitert, wenn danach eine Kante gleichfarbige
    Enden hat (`sim_bad`) oder ein r-Knoten in beiden Ketten liegt (`overlap`)."""
    r, x, y, z = col[w[0]], col[w[1]], col[w[3]], col[w[4]]
    A = chain(adj, col, w[2], r, z)
    B = chain(adj, col, w[0], r, y)
    # Trennaussagen aus dem Modul-Docstring (Jordanscher Kurvensatz).
    assert w[4] not in A and w[0] not in A
    assert w[3] not in B and w[2] not in B

    c1 = dict(col)
    swap(c1, A, r, z)
    B1 = chain(adj, c1, w[0], r, y)
    c2 = dict(c1)
    swap(c2, B1, r, y)

    d1 = dict(col)
    swap(d1, B, r, y)
    A1 = chain(adj, d1, w[2], r, z)

    # Gleichzeitige Lesart: Ein r-Knoten in A und B müsste zugleich z und y werden.
    overlap = sorted(A & B)
    bad = []
    if not overlap:
        sim = dict(col)
        swap(sim, A, r, z)
        swap(sim, B, r, y)
        bad = sorted({(min(u, q), max(u, q)) for u in A | B for q in adj[u]
                      if q in sim and sim[u] == sim[q]})
    fail, fail_rev = w[3] in B1, w[4] in A1
    # Ohne Konflikt in der gleichzeitigen Lesart gilt B1 = B, der Doppeltausch gelingt.
    assert bad or overlap or not (fail or fail_rev)
    return dict(r=r, x=x, y=y, z=z, A=A, B=B, B1=B1, c1=c1, c2=c2,
                fail=fail, fail_rev=fail_rev, sim_bad=bad, overlap=overlap,
                xz_broken=chain_path(adj, c1, w[1], w[4], x, z) is None)


def kempe_color(t, order, pick, lk=None, on_double=None):
    """Führt Kempes Verfahren mit gegebener Eliminationsreihenfolge aus.

    pick(freie Farben) wählt bei mehreren freien Farben. Das Verfahren bricht
    beim ersten Fehlschlag ab. `on_double(info)` wird bei jedem Doppeltausch
    aufgerufen.

    Rückgabe: (col, stat, fehler). `fehler` ist None oder ein dict mit Knoten,
    Nachbarn, Farben und beiden Ketten."""
    lk = lk or links(t)
    adj = t.adj
    col = {}
    stat = dict(free=0, deg4=0, deg5_adjacent=0, deg5_single=0, double=0, double_fail=0,
                double_fail_rev=0, double_fail_both=0, sim_fail=0,
                sim_overlap=0)
    for v in reversed(order):
        nbrs = [u for u in lk[v] if u in col]
        assert len(nbrs) <= 5
        used = {col[u] for u in nbrs}
        if len(used) < 4:
            col[v] = pick([c for c in range(4) if c not in used])
            stat["free"] += 1
            continue
        touched = set()
        if len(nbrs) == 4:
            stat["deg4"] += 1
            w = nbrs
            touched = _single(adj, col, w[0], w[2], w[1], w[3])
        else:
            w = normal_form(nbrs, col)
            if w is None:
                # Muster r, r, x, y, z: x-z-Kette trennt y von beiden r.
                stat["deg5_adjacent"] += 1
                s = next(s for s in range(5) if col[nbrs[s]] == col[nbrs[(s + 1) % 5]])
                w = nbrs[s:] + nbrs[:s]
                touched = _single(adj, col, w[2], w[4], w[3], w[0])
            else:
                r, x, y, z = (col[w[j]] for j in (0, 1, 3, 4))
                xy = chain(adj, col, w[1], x, y)
                if w[3] not in xy:
                    stat["deg5_single"] += 1
                    swap(col, xy, x, y)
                    touched = xy
                else:
                    xz = chain(adj, col, w[1], x, z)
                    if w[4] not in xz:
                        stat["deg5_single"] += 1
                        swap(col, xz, x, z)
                        touched = xz
                    else:
                        d = double_swap(adj, col, w)
                        size = len(col) + 1
                        stat["double"] += 1
                        stat["double_fail"] += d["fail"]
                        stat["double_fail_rev"] += d["fail_rev"]
                        stat["double_fail_both"] += d["fail"] and d["fail_rev"]
                        stat["sim_fail"] += bool(d["sim_bad"] or d["overlap"])
                        stat["sim_overlap"] += bool(d["overlap"])
                        if on_double:
                            on_double(size, d)
                        before = dict(col)
                        col.update(d["c2"])
                        touched = d["A"] | d["B1"]
        # Unabhängige Kontrolle: Färbung eigentlich und Farbe frei?
        proper = all(col[u] != col[q] for u in touched for q in adj[u] if q in col)
        free = [c for c in range(4) if c not in {col[u] for u in nbrs}]
        assert proper
        if not free:
            assert len(nbrs) == 5 and d["fail"]
            return col, stat, dict(
                node=v, size=size, nbrs=w, colors_before=[before[u] for u in w],
                colors_after=[col[u] for u in w],
                chain_xy=chain_path(adj, before, w[1], w[3], x, y),
                chain_xz=chain_path(adj, before, w[1], w[4], x, z),
                chain_ry_after_first=chain_path(adj, d["c1"], w[0], w[3], r, y),
                before=before)
        col[v] = pick(free)
    assert len(col) == t.n and is_proper(adj, col)
    return col, stat, None


def _single(adj, col, a, c, b, d):
    """Ein Tausch für vier Farben an a, b, c, d (zyklisch). Gibt die Kette zurück.

    Erreicht die Kette von a den Knoten c, trennt sie b von d."""
    ca, cc, cb, cd = col[a], col[c], col[b], col[d]
    ch = chain(adj, col, a, ca, cc)
    if c not in ch:
        swap(col, ch, ca, cc)
        return ch
    ch = chain(adj, col, b, cb, cd)
    assert d not in ch
    swap(col, ch, cb, cd)
    return ch
