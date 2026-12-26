"""V14: Suche nach echten Triangulierungen, die einen Endwert realisieren.

Eine echte Triangulierung, deren Typen und Paarmuster im Endzustand erlaubt
sind, ist ein zulässiger Punkt des LP. Erreicht sie den Endwert, dann ist sie
eine optimale Lösung. Ihre Typen liegen deshalb im grössten Träger, den eine
optimale Lösung haben kann. Das Skript bestimmt diesen Träger mit einer Folge
von LP und sucht dann Triangulierungen der Sphäre, in denen jeder Knoten einen
Typ und jede Kante ein Paarmuster aus diesem Träger hat. Ohne grosse Knoten hat
eine Triangulierung mit n Knoten den Wert 12 / n. Die Suche läuft deshalb nur
bis n = 12 / Endwert. Findet sie nichts, dann erreicht keine echte
Triangulierung den Endwert.

Verfahren der Suche: Ein Flicken wächst Dreieck für Dreieck. Jeder Knoten bekommt bei
seiner Erzeugung einen Zielgrad. Der Flicken ist eine ebene Karte mit
Rotationssystem (Nachbarn gegen den Uhrzeigersinn) und einer Markierung je
Ecke, ob dort schon ein Dreieck liegt. Bearbeitet wird immer der Knoten mit dem
kleinsten Index, der noch eine offene Ecke hat. An seiner ersten offenen Ecke
zwischen den Nachbarn a und b entsteht das Dreieck (f, a, w). Der dritte Knoten
w ist ein neuer Knoten oder ein Knoten auf dem Rand derselben offenen Fläche.
Damit ist jede Triangulierung erreichbar, die den Startknoten enthält. Ein
Zweig endet, sobald die bekannten Nachbarn eines Knotens zu keinem erlaubten
Typ mehr passen.

Aufruf: python3 v14_floor.py [variant] [K] [n_max] [node_limit]
Schreibt results/v14_floor_<variant>_K<K>.json.
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

import fastred
import v12_frag
from triangulations import Triangulation, four_color
from v6_disks import disk_of
from v12_floor import connected_sets
from v12_frag import key_of_disk
from v12_model import cls_of, necklace
from v12_run import key_hash, load_published
from v14_model import Model14
from v14_real import counts14

TOL = 1e-9
NODE_LIMIT = 3_000_000
K_SEARCH = 14
SIZE_MAX = 8


class Patch:
    __slots__ = ("deg", "rot", "closed")

    def __init__(self, deg, rot, closed):
        self.deg = deg
        self.rot = rot
        self.closed = closed

    def copy(self):
        return Patch(self.deg[:], [r[:] for r in self.rot], [c[:] for c in self.closed])


def wheel(d, seq):
    """Startflicken: Knoten 0 mit vollständigem Link, Nachbargrade nach seq."""
    deg = [d] + list(seq)
    rot = [list(range(1, d + 1))]
    closed = [[True] * d]
    for i in range(1, d + 1):
        nxt = i % d + 1
        prv = (i - 2) % d + 1
        rot.append([nxt, 0, prv])
        closed.append([True, True, False])
    return Patch(deg, rot, closed)


def face_walk(P, v, i):
    """Ecken (Knoten, Eckenindex) der offenen Fläche, beginnend bei der Ecke (v, i)."""
    out = []
    cv, ci = v, i
    while True:
        out.append((cv, ci))
        nxt = P.rot[cv][(ci + 1) % len(P.rot[cv])]
        ci = P.rot[nxt].index(cv)
        cv = nxt
        if cv == v and ci == i:
            return out


class Search:
    def __init__(self, types, n_max, pair_ok=None):
        """types: erlaubte Typen (Grad, Nachbargrade gegen den Uhrzeigersinn).
        pair_ok(d_u, seq_u, i, d_v, seq_v, j): Ist das Paarmuster der Kante erlaubt,
        wenn v an Position i von u steht und u an Position j von v? None: keine Prüfung."""
        self.n_max = n_max
        self.pair_ok = pair_ok
        self.degrees = sorted({d for d, _ in types})
        self.arcs = set()
        for d, seq in types:
            for r in range(d):
                rot = seq[r:] + seq[:r]
                for length in range(1, d + 1):
                    self.arcs.add((d, rot[:length]))
        self.nodes = 0
        self.max_vertices = 0
        self.max_focus = 0
        self.radius = 0
        self.dead_by_size = 0
        self.solutions = []

    def vertex_ok(self, P, v):
        rot, cl = P.rot[v], P.closed[v]
        r = P.deg[v] - len(rot)
        if r < 0:
            return False
        n_open = cl.count(False)
        if n_open == 0:
            return r == 0 and (P.deg[v], tuple(P.deg[u] for u in rot)) in self.arcs
        if n_open == 1:
            j = cl.index(False)
            arc = rot[j + 1:] + rot[:j + 1]
            return (P.deg[v], tuple(P.deg[u] for u in arc)) in self.arcs
        return True

    def accept(self, P, verts):
        """Prüft die geänderten Knoten: Typ, und für vollständige Knoten die Paarmuster
        zu vollständigen Nachbarn."""
        for v in verts:
            if not self.vertex_ok(P, v):
                return False
        if self.pair_ok is None:
            return True
        for v in verts:
            if False in P.closed[v]:
                continue
            rot = P.rot[v]
            seq = tuple(P.deg[u] for u in rot)
            for i, u in enumerate(rot):
                if False in P.closed[u]:
                    continue
                ru = P.rot[u]
                if not self.pair_ok(P.deg[v], seq, i, P.deg[u], tuple(P.deg[x] for x in ru), ru.index(v)):
                    return False
        return True

    def moves(self, P, f, i):
        """Alle Nachfolger: Dreieck (f, a, w) an der offenen Ecke i von f."""
        walk = face_walk(P, f, i)
        L = len(walk)
        a, ja = walk[-1]
        b, jb = walk[1]
        rf = P.deg[f] - len(P.rot[f])
        ra = P.deg[a] - len(P.rot[a])
        out = []
        if L == 3:
            Q = P.copy()
            Q.closed[f][i] = Q.closed[b][jb] = Q.closed[a][ja] = True
            if self.accept(Q, (f, a, b)):
                out.append(Q)
        else:
            # w = b: Die Ecke wird geschlossen, die Kante a-b ist neu.
            if ra >= 1 and P.deg[b] - len(P.rot[b]) >= 1 and a not in P.rot[b]:
                Q = P.copy()
                Q.closed[f][i] = True
                Q.rot[b].insert(jb + 1, a)
                Q.closed[b][jb] = True
                Q.closed[b].insert(jb + 1, False)
                Q.rot[a].insert(ja + 1, b)
                Q.closed[a].insert(ja + 1, True)
                if self.accept(Q, (f, a, b)):
                    out.append(Q)
            # w = p: Die Kante a-p liegt schon auf dem Rand, die Kante f-p ist neu.
            p, jp = walk[L - 2]
            if rf >= 1 and P.deg[p] - len(P.rot[p]) >= 1 and f not in P.rot[p]:
                Q = P.copy()
                Q.rot[f].insert(i + 1, p)
                Q.closed[f][i] = True
                Q.closed[f].insert(i + 1, False)
                Q.closed[a][ja] = True
                Q.rot[p].insert(jp + 1, f)
                Q.closed[p].insert(jp + 1, True)
                if self.accept(Q, (f, a, p)):
                    out.append(Q)
        if rf >= 1 and ra >= 1:
            # w neu. Die Summe der Ladungen 6 - Grad muss am Ende 12 sein. Flicken, die
            # das mit höchstens n_max Knoten nicht mehr erreichen, entfallen.
            total = sum(6 - d for d in P.deg)
            if len(P.deg) < self.n_max:
                rest = self.n_max - len(P.deg) - 1
                lo, hi = rest * min(0, 6 - self.degrees[-1]), rest * (6 - self.degrees[0])
                for d in self.degrees:
                    if not lo <= 12 - (total + 6 - d) <= hi:
                        self.dead_by_size += 1
                        continue
                    Q = P.copy()
                    w = len(Q.deg)
                    Q.deg.append(d)
                    Q.rot.append([f, a])
                    Q.closed.append([True, False])
                    Q.rot[f].insert(i + 1, w)
                    Q.closed[f][i] = True
                    Q.closed[f].insert(i + 1, False)
                    Q.rot[a].insert(ja + 1, w)
                    Q.closed[a].insert(ja + 1, True)
                    if self.accept(Q, (f, a, w)):
                        out.append(Q)
            else:
                self.dead_by_size += 1
            # w liegt auf dem Rand derselben Fläche, ohne Kante zu f oder a.
            for t in range(2, L - 2):
                w, jw = walk[t]
                if w == f or w == a or P.deg[w] - len(P.rot[w]) < 2 or f in P.rot[w] or a in P.rot[w]:
                    continue
                Q = P.copy()
                Q.rot[w][jw + 1:jw + 1] = [f, a]
                Q.closed[w][jw + 1:jw + 1] = [True, False]
                Q.rot[f].insert(i + 1, w)
                Q.closed[f][i] = True
                Q.closed[f].insert(i + 1, False)
                Q.rot[a].insert(ja + 1, w)
                Q.closed[a].insert(ja + 1, True)
                if self.accept(Q, (f, a, w)):
                    out.append(Q)
        return out

    def run(self, root, max_solutions=1, node_limit=NODE_LIMIT):
        """Tiefensuche ab dem Rad des Typs root. Rückgabe: 'exhausted', 'found' oder 'limit'."""
        stack = [wheel(*root)]
        start = self.nodes
        while stack:
            P = stack.pop()
            self.nodes += 1
            if self.nodes - start > node_limit:
                return "limit"
            self.max_vertices = max(self.max_vertices, len(P.deg))
            f = next((v for v in range(len(P.deg)) if False in P.closed[v]), None)
            if f is None:
                self.solutions.append(P)
                if len(self.solutions) >= max_solutions:
                    return "found"
                continue
            if f > self.max_focus:
                # Knoten entstehen in der Reihenfolge ihres Abstands vom Startknoten. Alle
                # Knoten mit kleinerem Abstand als f sind deshalb schon vollständig.
                self.max_focus = f
                self.radius = max(self.radius, patch_distance(P, 0, f) - 1)
            stack.extend(reversed(self.moves(P, f, P.closed[f].index(False))))
        return "exhausted"


def patch_distance(P, s, target):
    dist = {s: 0}
    queue = [s]
    for u in queue:
        if u == target:
            return dist[u]
        for w in P.rot[u]:
            if w not in dist:
                dist[w] = dist[u] + 1
                queue.append(w)
    raise AssertionError("Flicken nicht zusammenhängend")


def optimal_face_support(model, st, typed, log=print):
    """Grösster Träger einer optimalen Lösung im Endzustand.

    Jede Runde maximiert die Summe der Variablen t_j <= z_j, t_j <= delta über
    alle Spalten j, die noch in keiner optimalen Lösung positiv waren, unter der
    Nebenbedingung c·z >= Optimum. Ist das Maximum 0, dann ist keine weitere
    Spalte in einer optimalen Lösung positiv. Geprüft werden die kleinen Typen,
    die Variablen y, die Paarspalten des LP über Zwillingsklassen und je Grad D
    die Summe der getypten grossen Naben. Ein Paarmuster {h, h'} kann in einer
    optimalen Lösung genau dann positiv sein, wenn seine Paarspalte und die
    Typen beider Zustände es können (siehe Rückführung in Model14.build).
    Rückgabe: (Maske der kleinen Typen, Maske der y, Maske der Paarmuster,
    Liste der Grade D mit positiver Summe, Optimum)."""
    m = model.m
    big = {D: st[f"big{D}"] for D in model.big_degrees} if typed else None
    yc = -0.5 if typed else -0.25
    lp = model.build(st["at"], st["ap"], big, y_charge=yc, bb_sym=typed, aggregate=True)
    A, b, c = lp["A"].tocsr(), lp["b"], lp["c"]
    n = A.shape[1]
    nx, ny = lp["nx"], lp["ny"] + lp["nw"]      # ny zählt hier y und die Paarspalten
    res = linprog(-c, A_eq=A, b_eq=b, bounds=(0, None), method="highs-ds")
    opt = -res.fun
    degs = list(lp["bcols"])
    nt = nx + ny + len(degs)
    delta = 1e-4
    # Ungleichungen: -c z <= -(opt - 1e-10), t_j - z_j <= 0, t_D - Summe z <= 0.
    rows = [0] * n
    cols = list(range(n))
    vals = list(-c)
    for j in range(nx + ny):
        rows += [1 + j, 1 + j]
        cols += [n + j, j]
        vals += [1.0, -1.0]
    for k, D in enumerate(degs):
        r = 1 + nx + ny + k
        cnt = len(lp["bcols"][D])
        rows += [r] * (cnt + 1)
        cols += [n + nx + ny + k] + list(range(lp["boff"][D], lp["boff"][D] + cnt))
        vals += [1.0] + [-1.0] * cnt
    G = sp.coo_matrix((vals, (rows, cols)), shape=(1 + nt, n + nt)).tocsr()
    h = np.zeros(1 + nt)
    h[0] = -(opt - 1e-12)
    Aeq = sp.hstack([A, sp.csr_matrix((A.shape[0], nt))]).tocsr()
    bounds = [(0, None)] * n + [(0, delta)] * nt
    known = np.zeros(nt, dtype=bool)
    for rnd in range(40):
        obj = np.zeros(n + nt)
        obj[n:] = -(~known).astype(float)
        r2 = linprog(obj, A_ub=G, b_ub=h, A_eq=Aeq, b_eq=b, bounds=bounds, method="highs-ds")
        assert r2.status == 0, r2.message
        z = r2.x[:n]
        # Schwelle 1e-7: Die Toleranz 1e-12 an der Zielfunktion lässt Spalten mit
        # reduzierten Kosten r einen Wert bis 1e-12 / r zu.
        pos = np.zeros(nt, dtype=bool)
        pos[:nx + ny] = z[:nx + ny] > 1e-7
        for k, D in enumerate(degs):
            pos[nx + ny + k] = z[lp["boff"][D]:lp["boff"][D] + len(lp["bcols"][D])].sum() > 1e-7
        new = pos & ~known
        known |= pos
        vals = np.sort(np.concatenate([z[:nx + ny][new[:nx + ny]], [0.0]]))
        log(f"  Träger der optimalen Fläche, Runde {rnd}: {int(new.sum())} neue Spalten, zusammen {int(known.sum())}, "
            f"Restsumme {-r2.fun:.2e}, kleinster neuer Wert {vals[1] if len(vals) > 1 else 0:.2e}")
        if not new.any():
            break
    else:
        raise AssertionError("Träger nicht abgeschlossen")
    small = np.zeros(m.nT, dtype=bool)
    small[lp["tcols"][known[:nx]]] = True
    ypos = known[nx:nx + lp["ny"]]
    wpos = known[nx + lp["ny"]:nx + ny]
    pcols = lp["pcols"]
    pairs = np.zeros(m.nP, dtype=bool)
    pairs[pcols] = wpos[lp["agg"]["inv"]] & small[m.s_type[m.p_a[pcols]]] & small[m.s_type[m.p_b[pcols]]]
    return small, ypos, pairs, [D for k, D in enumerate(degs) if known[nx + ny + k]], opt


def make_pair_ok(m, pairs):
    """Prüffunktion für Paarmuster aus einer Maske über die Paarmuster des Modells."""
    pkeys = set((m.p_a[pairs].astype(np.int64) * m.nS + m.p_b[pairs]).tolist())

    def pair_ok(du, su, i, dv, sv, j):
        hs = []
        for d, seq, pos in ((du, su, i), (dv, sv, j)):
            nk = necklace(seq)
            r = next(r for r in range(d) if seq[r:] + seq[:r] == nk)
            ti = m.type_index[(d, nk)]
            hs.append(m.state_index[(ti, ((pos - r) % d) % m.t_period[ti])])
        return min(hs) * m.nS + max(hs) in pkeys

    return pair_ok


def selftest(model):
    """Die Suche findet bekannte Triangulierungen aus ihren eigenen Typen und Paarmustern
    wieder und findet nichts, sobald ein benutztes Paarmuster fehlt."""
    import random
    from triangulations import random_min5
    m = model.m
    rng = random.Random(14)
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b))}
    out = {"refound": 0, "refused": 0, "sizes": []}
    tries = 0
    while out["refound"] < 6:
        tries += 1
        t = random_min5(rng.choice([14, 16, 18, 20, 24]), rng)
        if max(t.degrees()) > 7:
            continue
        x, xb, y, Z, links, _ = counts14(model, t)
        types = [m.types[ti] for ti in x]
        used = sorted({pidx[(min(h, h2), max(h, h2))] for (h, h2) in Z})
        mask = np.zeros(m.nP, dtype=bool)
        mask[used] = True
        s = Search(types, t.n, make_pair_ok(m, mask))
        assert s.run(types[0], max_solutions=10 ** 6, node_limit=10 ** 6) == "exhausted"
        sols = [to_triangulation(P) for P in s.solutions]
        assert any(sorted(q.degrees()) == sorted(t.degrees()) and same_counts(model, q, x, Z) for q in sols), "nicht gefunden"
        out["refound"] += 1
        out["sizes"].append(t.n)
        # Ohne ein benutztes Paarmuster darf diese Triangulierung nicht mehr vorkommen.
        mask[rng.choice(used)] = False
        s = Search(types, t.n, make_pair_ok(m, mask))
        assert s.run(types[0], max_solutions=10 ** 6, node_limit=10 ** 6) == "exhausted"
        assert not any(same_counts(model, to_triangulation(P), x, Z) for P in s.solutions), "trotz fehlendem Paarmuster gefunden"
        out["refused"] += 1
    return out


def same_counts(model, t, x, Z):
    x2, _, _, Z2, _, _ = counts14(model, t)
    return x2 == x and Z2 == Z


def to_triangulation(P):
    tris = set()
    for v in range(len(P.deg)):
        rot = P.rot[v]
        assert len(rot) == P.deg[v] and all(P.closed[v])
        for i in range(len(rot)):
            tris.add(tuple(sorted((v, rot[i], rot[(i + 1) % len(rot)]))))
    t = Triangulation(len(P.deg), tris)
    t.check()
    return t


def separating_cycles(t, length):
    """Anzahl der Kreise der Länge 3 oder 4, die die Triangulierung in zwei nicht triviale Teile trennen."""
    import networkx as nx
    G = nx.Graph((u, w) for u in t.adj for w in t.adj[u] if u < w)
    count = 0
    if length == 3:
        for a, b in G.edges:
            for c in set(G[a]) & set(G[b]):
                if c > b and tuple(sorted((a, b, c))) not in t.tris:
                    count += 1
    else:
        seen = set()
        for a in G:
            for c in G:
                if c <= a or c in G[a]:
                    continue
                common = sorted(set(G[a]) & set(G[c]))
                for x in range(len(common)):
                    for y in range(x + 1, len(common)):
                        b, d = common[x], common[y]
                        key = tuple(sorted((a, b, c, d)))
                        if key in seen:
                            continue
                        seen.add(key)
                        H = G.copy()
                        H.remove_nodes_from([a, b, c, d])
                        if nx.number_connected_components(H) > 1:
                            count += 1
    return count


def analyse(model, t, pub):
    """Kennzahlen einer gefundenen Triangulierung und reduzierbare Scheiben darin."""
    m = model.m
    x, xb, y, Z, links, otris = counts14(model, t)
    degs = t.degrees()
    out = {"n": t.n, "degree_counts": {str(d): degs.count(d) for d in sorted(set(degs))},
           "types": {m.type_label(ti): c for ti, c in sorted(x.items(), key=lambda kv: -kv[1])},
           "charge_per_vertex": f"12/{t.n}", "four_colourable": four_color(t) is not None,
           "separating_triangles": separating_cycles(t, 3), "separating_4_cycles": separating_cycles(t, 4)}
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b))}
    pairs = {pidx[(min(h, h2), max(h, h2))] for (h, h2) in Z}
    out["pair_patterns"] = len(pairs)
    feas = {}
    for path in sorted(glob.glob("../results/v14_*_state_K*.npz")):
        st = np.load(path)
        feas[os.path.basename(path)[:-4]] = bool(all(st["at"][ti] for ti in x) and all(st["ap"][pi] for pi in pairs))
    out["feasible_in_final_state"] = feas

    # Reduzierbare Scheiben in der echten Triangulierung: zusammenhängende Mengen bis SIZE_MAX Knoten.
    real = SimpleNamespace(tris=otris)
    dist = {v: bfs(t, v) for v in range(t.n)}
    seen = {}
    res = {"sets": 0, "disks": 0, "d_reducible": 0, "published": 0, "examples": []}
    roots = {}
    for v in range(t.n):
        roots.setdefault(vertex_type(model, t, links, v), v)
    for root in roots.values():
        for S in connected_sets(t.adj, root, SIZE_MAX, set(range(t.n))):
            res["sets"] += 1
            d = disk_of(real, S)
            if d is None or not 4 <= len(d[0]) <= K_SEARCH:
                continue
            dk = key_of_disk(*d)
            if dk is None:
                continue
            h = key_hash(dk[0])
            if h in seen:
                continue
            red = bool(fastred.check(list(dk[2]))["d_reducible"]) if dk[2] is not None else None
            seen[h] = red
            res["disks"] += 1
            if red or h in pub:
                res["d_reducible"] += bool(red)
                res["published"] += h in pub
                S = sorted(S)
                # Kleinste Zahl k, sodass S in der abgeschlossenen Nachbarschaft einer Kante liegt, oder None.
                in_pair = any(all(min(dist[u][s], dist[w][s]) <= 1 for s in S) for u in S for w in t.adj[u] if w in S)
                res["examples"].append({"ring": dk[1], "size": len(S), "degrees": sorted(t.deg(s) for s in S),
                                        "diameter": max(dist[u][w] for u in S for w in S),
                                        "inside_pair_neighbourhood": bool(in_pair),
                                        "d_reducible": bool(red), "published": pub.get(h, [None])[0]})
    res["examples"].sort(key=lambda e: (e["size"], e["ring"]))
    res["smallest"] = res["examples"][:6]
    res["any_inside_pair_neighbourhood"] = any(e["inside_pair_neighbourhood"] for e in res["examples"])
    del res["examples"]
    out["reducible_disks"] = res
    return out


def vertex_type(model, t, links, v):
    """Typindex eines kleinen Knotens."""
    seq = tuple(cls_of(t.deg(u)) for u in links[v])
    return model.m.type_index[(t.deg(v), necklace(seq))]


def bfs(t, s):
    dist = {s: 0}
    queue = [s]
    for u in queue:
        for w in t.adj[u]:
            if w not in dist:
                dist[w] = dist[u] + 1
                queue.append(w)
    return dist


def main():
    variant = sys.argv[1] if len(sys.argv) > 1 else "pub"
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    n_max = int(sys.argv[3]) if len(sys.argv) > 3 else None
    node_limit = int(sys.argv[4]) if len(sys.argv) > 4 else NODE_LIMIT
    model = Model14()
    m = model.m
    st = np.load(f"../results/v14_{variant}_state_K{k}.npz")
    small, ypos, pairs, big_degrees, opt = optimal_face_support(model, st, variant != "nobig")
    sup = [int(ti) for ti in np.flatnonzero(small)]
    # Ohne grosse Knoten hat eine Triangulierung mit n Knoten den Wert 12 / n.
    n_exact = 12 / opt
    if n_max is None:
        n_max = int(round(n_exact)) if abs(n_exact - round(n_exact)) < 1e-6 else int(n_exact) + 1
    pair_ok = make_pair_ok(m, pairs)
    test = selftest(model)
    print(f"Selbsttest: {test}", flush=True)

    out = {"variant": variant, "k_ring": k, "n_max": n_max, "node_limit": node_limit, "selftest": test,
           "optimum": opt, "twelve_over_optimum": n_exact,
           "solution_support_types": int((st["x"] > TOL).sum()),
           "optimal_face_types": [m.type_label(ti) for ti in sup],
           "optimal_face_pair_patterns": int(pairs.sum()),
           "optimal_face_y": [f"{b}|{p},{q}" for (b, p, q), on in zip(m.ycols, ypos) if on],
           "optimal_face_big_degrees": big_degrees, "roots": [], "realisations": []}
    print(f"Optimum {opt:.6f}, 12 / Optimum = {n_exact:.4f}, grösster Träger einer optimalen Lösung: {len(sup)} kleine "
          f"Typen, {int(pairs.sum())} Paarmuster, y {out['optimal_face_y']}, grosse Grade {big_degrees}; "
          f"Suche bis {n_max} Knoten", flush=True)
    path = f"../results/v14_floor_{variant}_K{k}.json"
    if ypos.any() or big_degrees or any(8 in m.types[ti][1] for ti in sup):
        # Die Suche arbeitet mit exakten Graden und deckt nur Träger ohne grosse Knoten ab.
        out["search"] = "skipped: optimal face contains big vertices"
        json.dump(out, open(path, "w"), indent=1)
        return
    # Seltene Grade zuerst: Ein Start, der früh scheitert, verkleinert die Typmenge für die übrigen.
    types = sorted((m.types[ti] for ti in sup), key=lambda t: (sum(1 for u in sup if m.types[u][0] == t[0]), t))
    allowed = list(types)
    found = []
    for root in types:
        # Jede Triangulierung, die den Typ root enthält, ist vom Rad dieses Typs aus erreichbar.
        # Bleibt die Suche erfolglos, kommt der Typ in keiner Realisierung vor und entfällt für die übrigen Starts.
        s = Search(allowed, n_max, pair_ok)
        t0 = time.time()
        status = s.run(root, node_limit=node_limit)
        entry = {"root": m.type_label(m.type_index[root]), "allowed_types": len(allowed), "status": status,
                 "nodes": s.nodes, "largest_patch": s.max_vertices, "complete_radius": s.radius,
                 "branches_cut_by_n_max": s.dead_by_size, "seconds": round(time.time() - t0, 1)}
        out["roots"].append(entry)
        print(entry, flush=True)
        if status == "found":
            found.append(s.solutions[0])
        elif status == "exhausted":
            # Kein Flicken um diesen Typ lässt sich mit höchstens n_max Knoten schliessen.
            allowed = [t for t in allowed if t != root]
        json.dump(out, open(path, "w"), indent=1)
    out["types_left"] = len(allowed)
    out["no_realisation_up_to_n_max"] = not found and not allowed
    if found:
        fastred.prepare(*range(4, K_SEARCH + 1))
        v12_frag.SHELLING = "fastred"
        pub = load_published()
        seen = set()
        for P in found:
            t = to_triangulation(P)
            info = analyse(model, t, pub)
            sig = (t.n, json.dumps(info["types"], sort_keys=True))
            if sig in seen:
                continue
            seen.add(sig)
            info["triangles"] = sorted(list(x) for x in t.tris)
            out["realisations"].append(info)
            print({k_: v for k_, v in info.items() if k_ != "triangles"}, flush=True)
    json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
