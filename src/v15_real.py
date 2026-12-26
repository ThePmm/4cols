"""V15: Sterne echter Triangulierungen und ihr Punkt im LP der Fluss-Form.

`stars` liefert für jeden kleinen Knoten den Typ und die Zustände seiner kleinen
Nachbarn in der kanonischen Reihenfolge des Typs. `check_conventions` prüft die
Annahmen des Modells an der Triangulierung selbst. `lp_point` setzt die
Zählwerte in ein LP aus `Model15.build_flow` ein.
"""
from __future__ import annotations

import numpy as np

from v12_model import BIG, cls_of
from v12_real import oriented_links, vertex_states
from v14_model import UNTYPED_FROM


def stars(model, t):
    """Rückgabe: (Liste (Knoten, Typ, Nachbarn je kanonischer Position, Partnerzustände), Zustände, Links).
    Der Partnerzustand ist -1 für grosse Nachbarn."""
    m = model.m
    links, _ = oriented_links(t)
    info = vertex_states(m, t, links)
    out = []
    for v, (ti, _) in info.items():
        d, nk = m.types[ti]
        seq = tuple(cls_of(t.deg(u)) for u in links[v])
        r = next(r for r in range(d) if seq[r:] + seq[:r] == nk)
        nb = [links[v][(i + r) % d] for i in range(d)]
        out.append((v, ti, nb, tuple(info[u][1][v] if u in info else -1 for u in nb)))
    return out, info, links


def check_conventions(model, t, star_list, info):
    """Prüft an jeder Ecke (u; v_i, v_{i+1}) mit drei kleinen Knoten:
    - Der gedrehte Zustand von v_i (Position j-1) ist der Zustand von v_i mit Blick auf v_{i+1}.
    - Der gedrehte Zustand von v_{i+1} (Position j'+1) ist der Zustand von v_{i+1} mit Blick auf v_i.
    - Die Klasse an Position j-2 von v_i und an Position j'+2 von v_{i+1} ist die Klasse von w_i.
    Rückgabe: Zahl der geprüften Ecken."""
    n = 0
    for v, ti, nb, partners in star_list:
        d = len(nb)
        for i in range(d):
            u1, u2 = nb[i], nb[(i + 1) % d]
            h1, h2 = partners[i], partners[(i + 1) % d]
            if h1 < 0 or h2 < 0:
                continue
            assert model.s_next[h1] == info[u1][1][u2] and model.s_prev[h2] == info[u2][1][u1]
            w = [x for x in t.opp[(min(u1, u2), max(u1, u2))] if x != v]
            assert len(w) == 1
            c = cls_of(t.deg(w[0]))
            assert model.gam[h1] == c == model.dlt[h2]
            n += 1
    return n


def lp_point(model, lp, t, star_list, info, links):
    """Zählwerte der Triangulierung als Vektor in der Spaltenordnung von lp.
    Voraussetzung: Alle Typen und Paarmuster der Triangulierung sind in lp erlaubt,
    und alle ihre kleinen Typen sind verfeinert."""
    m = model.m
    S = lp["S"]
    nx = lp["nx"]
    z = np.zeros(lp["A"].shape[1])
    arrow = {}
    for a, b, na, nb_ in zip(S.pa.tolist(), S.pb.tolist(), S.n_ab.tolist(), S.n_ba.tolist()):
        arrow[(a, b)] = na
        arrow[(b, a)] = nb_
    wcol = {(int(a), int(b)): j for j, (a, b) in enumerate(zip(S.w_ra, S.w_rb))}
    off_w = lp["n1"]
    for v, ti, nb, partners in star_list:
        d = len(nb)
        p = m.t_period[ti]
        hub = [int(model.t_base[ti] + i % p) for i in range(d)]
        nodes = [arrow[(hub[i], partners[i])] if partners[i] >= 0 else -1 for i in range(d)]
        first_small = next((i for i in range(d) if nodes[i] >= 0), None)
        key = (ti, None)
        if first_small is not None and all(n >= 0 for n in nodes):
            # Typ ohne grossen Nachbarn: bedingte Kopie, falls der Typ markiert ist.
            start = next((idx[1] for k_, idx in lp["copy_index"].items() if k_[0] == ti), None)
            if start is not None:
                key = (ti, nodes[start])
        if key in lp["copy_index"]:
            xa, start, first, arc_first = lp["copy_index"][key]
            z[xa] += 1
            for k in range(d):
                i, i2 = (start + k) % d, (start + k + 1) % d
                if k >= 1:
                    z[first[k] + nodes[i] - S.hub_lo[hub[i]]] += 1
                arcmap = lp["jarc"][hub[i]][1]
                a = arcmap.get((int(S.node_qa[nodes[i]]), int(S.node_qb[nodes[i2]])))
                if a is not None:
                    z[arc_first[k] + a] += 1
        else:
            z[lp["t_new"][ti]] += 1
            for i in range(d):
                if nodes[i] < 0:
                    continue
                z[nx + nodes[i]] += 1
                n2 = nodes[(i + 1) % d]
                if n2 >= 0 and hub[i] in lp["jarc"]:
                    first_arc, arcmap = lp["jarc"][hub[i]]
                    a = arcmap.get((int(S.node_qa[nodes[i]]), int(S.node_qb[n2])))
                    if a is not None:
                        z[first_arc + a] += 1
        # Transportspalten: jeder Pfeil zählt einmal in seiner Klassenzeile.
        for i in range(d):
            if nodes[i] < 0:
                continue
            back = arrow[(partners[i], hub[i])]
            ra, rb = int(S.R[nodes[i]]), int(S.R[back])
            if ra == rb:
                z[off_w + wcol[(ra, rb)]] += 1          # W(R, R) zählt die Pfeile innerhalb der Klasse
            elif ra < rb:
                z[off_w + wcol[(ra, rb)]] += 1          # W(R, R') zählt die Kanten zwischen den Klassen
    # Grosse Knoten.
    off_y = lp["n1"] + lp["nW"]
    for v in range(t.n):
        d = t.deg(v)
        if d < BIG:
            continue
        lk = links[v]
        if d < UNTYPED_FROM:
            word = [cls_of(t.deg(u)) for u in lk]
            ti = model.big_index(d, word)
            pos = int(np.searchsorted(lp["bcols"][d], ti))
            assert lp["bcols"][d][pos] == ti
            z[lp["boff"][d] + pos] += 1
        else:
            for j in range(d):
                z[off_y + m.y_index[(cls_of(t.deg(lk[j])), cls_of(t.deg(lk[j - 1])), cls_of(t.deg(lk[(j + 1) % d])))]] += 1
    return z
