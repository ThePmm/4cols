"""V12: Auszählung echter Triangulierungen für das Modell der Stufe 1.5.

Liefert zu einer Triangulierung die orientierten Links, die Typen, die Zustände
und die Zählwerte x, y und w des LP.
"""
from __future__ import annotations

from v12_model import BIG, cls_of, necklace


def oriented_links(t):
    """Nachbarn jedes Knotens gegen den Uhrzeigersinn (global einheitlich orientiert)."""
    tris = [tuple(x) for x in t.tris]
    by_edge = {}
    for idx, (a, b, c) in enumerate(tris):
        for e in ((a, b), (b, c), (a, c)):
            by_edge.setdefault((min(e), max(e)), []).append(idx)
    orient = {0: tris[0]}
    stack = [0]
    while stack:
        i = stack.pop()
        a, b, c = orient[i]
        for u, v in ((a, b), (b, c), (c, a)):
            for j in by_edge[(min(u, v), max(u, v))]:
                if j in orient:
                    continue
                w = [x for x in tris[j] if x != u and x != v][0]
                orient[j] = (v, u, w)      # Nachbardreieck durchläuft die Kante umgekehrt
                stack.append(j)
    assert len(orient) == len(tris)
    succ = {v: {} for v in range(t.n)}
    for a, b, c in orient.values():
        succ[a][b] = c
        succ[b][c] = a
        succ[c][a] = b
    links = {}
    for v in range(t.n):
        start = min(succ[v])
        lst = [start]
        cur = succ[v][start]
        while cur != start:
            lst.append(cur)
            cur = succ[v][cur]
        assert len(lst) == len(t.adj[v])
        links[v] = lst
    return links, list(orient.values())


def vertex_states(model, t, links):
    """Für jeden kleinen Knoten: Typindex und Abbildung Nachbar -> Zustandsindex."""
    info = {}
    for v in range(t.n):
        d = t.deg(v)
        if d >= BIG:
            continue
        seq = tuple(cls_of(t.deg(u)) for u in links[v])
        nk = necklace(seq)
        r = next(r for r in range(d) if seq[r:] + seq[:r] == nk)
        ti = model.type_index[(d, nk)]
        p = model.t_period[ti]
        st = {u: model.state_index[(ti, ((m - r) % d) % p)] for m, u in enumerate(links[v])}
        info[v] = (ti, st)
    return info


def counts(model, t):
    """Zählwerte einer echten Triangulierung: x (dict Typ), y (dict), Z (dict (h, h'))."""
    links, _ = oriented_links(t)
    info = vertex_states(model, t, links)
    x, y, Z = {}, {}, {}
    for v in range(t.n):
        d = t.deg(v)
        if v in info:
            ti, st = info[v]
            x[ti] = x.get(ti, 0) + 1
            for u, h in st.items():
                if u in info:
                    h2 = info[u][1][v]
                    Z[(h, h2)] = Z.get((h, h2), 0) + 1
        else:
            lk = links[v]
            for j in range(d):
                key = (cls_of(t.deg(lk[j])), cls_of(t.deg(lk[j - 1])), cls_of(t.deg(lk[(j + 1) % d])))
                y[key] = y.get(key, 0) + 1
    return x, y, Z, links, info
