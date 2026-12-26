"""V12: Fragmente zu Typen und Paarmustern und das Orakel für D-Reduzierbarkeit.

Ein Fragment ist der Ausschnitt einer Triangulierung, den ein Typ oder ein
Paarmuster festlegt: die Knoten u und v, alle ihre Nachbarn und für jeden kleinen
Nachbarn so viele frische Knoten, dass sein Grad stimmt. Das ist die freie
Vervollständigung mit bekannter Einbettung.

Das Orakel sucht im Fragment zusammenhängende Mengen S kleiner Knoten, deren
Scheibe (alle Dreiecke, die S berühren) D-reduzierbar ist.
"""
from __future__ import annotations

import numpy as np

from configs import Core, canonical_core_code
from ringlib import kempe_orbits, n_types
from v6_disks import disk_of, phi_from_ops, shelling_ops
from v12_model import BIG

K_DIFF_MAX = 4      # getestet wird nur Ring - |S| <= 4 (laut V2 und V6 sonst nie reduzierbar)


class Fragment:
    def __init__(self, n_core, tris, cls, n):
        self.n_core = n_core
        self.tris = tris
        self.cls = cls                     # Klasse je Kernknoten
        self.n = n
        self.adj = {}
        for a, b, c in tris:
            for u, v in ((a, b), (b, c), (a, c)):
                self.adj.setdefault(u, set()).add(v)
                self.adj.setdefault(v, set()).add(u)
        self.small = [v for v in range(n_core) if cls[v] < BIG]
        for v in self.small:
            assert len(self.adj[v]) == cls[v], (v, len(self.adj[v]), cls)

    def deg(self, v):
        return len(self.adj[v])


def complete(n_core, core_tris, boundary, cls):
    """Ergänzt die frischen Knoten um einen Kern mit Randkreis `boundary`.

    Der Rand ist gegen den Uhrzeigersinn notiert, das Innere liegt links. Über
    jeder Randkante mit mindestens einem kleinen Endpunkt liegt ein Apex. Ein
    kleiner Randknoten b mit Klasse c und Kerngrad g erhält c - g - 2 weitere
    eigene Nachbarn zwischen seinen beiden Apexen. Bei c - g - 2 = -1 fallen die
    beiden Apexe zusammen."""
    deg = {v: set() for v in range(n_core)}
    for a, b, c in core_tris:
        for u, v in ((a, b), (b, c), (a, c)):
            deg[u].add(v)
            deg[v].add(u)
    L = len(boundary)
    small = [cls[b] < BIG for b in boundary]
    p = [cls[b] - len(deg[b]) - 2 if small[j] else None for j, b in enumerate(boundary)]
    assert all(x is None or x >= -1 for x in p), (cls, p)
    nid = n_core
    apex = [None] * L
    for j in range(L):
        if small[j] or small[(j + 1) % L]:
            apex[j] = nid
            nid += 1
    alias = {}

    def find(a):
        while a in alias:
            a = alias[a]
        return a

    for j in range(L):
        if p[j] == -1:
            a, b = find(apex[j - 1]), find(apex[j])
            if a != b:
                alias[b] = a
    tris = list(core_tris)
    for j in range(L):
        if apex[j] is not None:
            tris.append((boundary[(j + 1) % L], boundary[j], find(apex[j])))
    for j in range(L):
        if small[j] and p[j] >= 0:
            s = [find(apex[j - 1])]
            for _ in range(p[j]):
                s.append(nid)
                nid += 1
            s.append(find(apex[j]))
            for a in range(len(s) - 1):
                tris.append((boundary[j], s[a], s[a + 1]))
    return Fragment(n_core, tris, cls, nid)


def type_fragment(d, seq):
    """Fragment eines Typs: u = 0, Nachbarn 1..d gegen den Uhrzeigersinn."""
    tris = [(0, 1 + k, 1 + (k + 1) % d) for k in range(d)]
    cls = [d] + list(seq)
    return complete(d + 1, tris, list(range(1, d + 1)), cls)


def pair_ids(du, dv):
    """Kernnummern eines Paarfragments: u = 0, v = 1, U_k = 1 + k, V_k = du - 1 + k.

    U_0 = v, V_0 = u, V_1 = U_{du-1} und V_{dv-1} = U_1."""
    def U(k):
        k %= du
        return 1 if k == 0 else 1 + k

    def V(k):
        k %= dv
        if k == 0:
            return 0
        if k == 1:
            return du
        if k == dv - 1:
            return 2
        return du - 1 + k

    return U, V


def pair_fragment(vec):
    """Fragment eines Paarmusters aus seinem Klassenvektor
    [d_u, d_v, U_1..U_{du-1}, V_2..V_{dv-2}]."""
    du, dv = int(vec[0]), int(vec[1])
    n_core = du + dv - 2
    U, V = pair_ids(du, dv)
    seen = set()
    tris = []
    for k in range(du):
        t = (0, U(k), U(k + 1))
        if frozenset(t) not in seen:
            seen.add(frozenset(t))
            tris.append(t)
    for k in range(dv):
        t = (1, V(k), V(k + 1))
        if frozenset(t) not in seen:
            seen.add(frozenset(t))
            tris.append(t)
    boundary = [U(k) for k in range(1, du)] + [V(k) for k in range(2, dv - 1)]
    cls = [int(x) for x in vec[:n_core]]
    return complete(n_core, tris, boundary, cls)


# ---------------------------------------------------------------------------
# Kandidaten und kanonische Schlüssel
# ---------------------------------------------------------------------------

def candidates(frag, k_ring, exclude_within=()):
    """Zusammenhängende Mengen S kleiner Kernknoten mit Ring <= k_ring und
    Ring - |S| <= K_DIFF_MAX. Mengen, die ganz in einer der Mengen aus
    `exclude_within` liegen, werden ausgelassen. Rückgabe: Liste von (S, Ring)."""
    ids = frag.small
    m = len(ids)
    nb = {v: sum(1 << u for u in frag.adj[v]) for v in ids}
    bit = {v: 1 << v for v in ids}
    excl = [sum(1 << v for v in e) for e in exclude_within]
    out = []
    for mask in range(1, 1 << m):
        S = 0
        N = 0
        cnt = 0
        for j in range(m):
            if mask >> j & 1:
                v = ids[j]
                S |= bit[v]
                N |= nb[v]
                cnt += 1
        ring = (N & ~S).bit_count()
        if ring > k_ring or ring - cnt > K_DIFF_MAX or ring < 4:
            continue
        if any(S & ~e == 0 for e in excl):
            continue
        # Zusammenhang über Bitmasken.
        seen = S & -S
        while True:
            new = seen
            x = seen
            while x:
                b = x & -x
                new |= nb[b.bit_length() - 1] & S
                x ^= b
            if new == seen:
                break
            seen = new
        if seen != S:
            continue
        out.append(([ids[j] for j in range(m) if mask >> j & 1], ring))
    return out


# "v6": v6_disks.shelling_ops (Zwischenring bis 12), "fastred": fastred.shelling (bis 18),
# "none": nur der Schlüssel, keine Schälfolge.
SHELLING = "v6"


def disk_key(frag, S):
    """Kanonischer Schlüssel der Scheibe von S und eine Operatorfolge.

    Rückgabe (key, k, ops) oder None, wenn die Dreiecke um S keine Scheibe mit
    einfachem Randkreis bilden. ops ist None, wenn keine Schälfolge gefunden wird."""
    d = disk_of(frag, S)
    if d is None:
        return None
    return key_of_disk(*d)


def key_of_disk(ring, tris):
    """Kanonischer Schlüssel und Operatorfolge einer Scheibe mit einheitlich
    orientierten Dreiecken."""
    # Ring gegen den Uhrzeigersinn ausrichten: Die Randkante (a, b) muss in ihrem
    # Dreieck in dieser Reihenfolge vorkommen.
    a, b = ring[0], ring[1]
    for x, y, z in tris:
        if (x, y) == (b, a) or (y, z) == (b, a) or (z, x) == (b, a):
            ring = ring[::-1]
            break
    rs = set(ring)
    verts = list(ring) + sorted({v for t in tris for v in t} - rs)
    lab = {v: i for i, v in enumerate(verts)}
    adj = {i: set() for i in range(len(verts))}
    rt = []
    for x, y, z in tris:
        x, y, z = lab[x], lab[y], lab[z]
        rt.append((x, y, z))
        for u, v in ((x, y), (y, z), (x, z)):
            adj[u].add(v)
            adj[v].add(u)
    core = Core(len(verts), [lab[v] for v in ring], rt, adj)
    try:
        key = canonical_core_code(core)
    except (AssertionError, KeyError, StopIteration):
        return None
    if SHELLING == "none":
        return key, len(ring), None
    if SHELLING == "fastred":
        import fastred
        try:
            sh = fastred.shelling(ring, tris)
        except ValueError:
            sh = None
    else:
        sh = shelling_ops(ring, tris)
    if sh is None:
        return key, len(ring), None
    return key, len(ring), tuple((op, int(i)) for op, i in sh[0])


# ---------------------------------------------------------------------------
# Kempe-Hülle, vektorisiert
# ---------------------------------------------------------------------------

_ORB = {}


def orbit_arrays(k):
    """Bahnen aus ringlib.kempe_orbits(k) als Arrays für die vektorisierte Hülle.

    members: alle Typindizes aller Bahnen hintereinander. orb_start: Beginn jeder
    Bahn. grp_start: Beginn jeder Gruppe (Typ, Paarung) in der Liste der Bahnen."""
    if k in _ORB:
        return _ORB[k]
    orbits = kempe_orbits(k)
    members, orb_start, grp_start = [], [], []
    for t in range(len(orbits)):
        for th in range(3):
            grp_start.append(len(orb_start))
            for orb in orbits[t][th]:
                orb_start.append(len(members))
                members.extend(orb)
    _ORB[k] = (np.array(members, dtype=np.int64), np.array(orb_start, dtype=np.int64),
               np.array(grp_start, dtype=np.int64))
    return _ORB[k]


def closure_fast(k, mask):
    """Grösste Kempe-konsistente Teilmenge von mask. Gleiches Ergebnis wie
    ringlib.largest_consistent_subset, aber mit numpy über alle Typen zugleich."""
    members, orb_start, grp_start = orbit_arrays(k)
    cur = mask.copy()
    n = len(cur)
    while True:
        ok_orb = np.logical_and.reduceat(cur[members], orb_start)
        ok_grp = np.logical_or.reduceat(ok_orb, grp_start)
        ok_t = ok_grp.reshape(n, 3).all(axis=1)
        new = cur & ok_t
        if (new == cur).all():
            return cur
        cur = new


def reducible_ops(ops):
    """D-Reduzierbarkeit der Scheibe zu einer Operatorfolge (Python-Orakel)."""
    k, phi = phi_from_ops(list(ops))
    rest = closure_fast(k, ~phi)
    return not rest.any()


def reducible_ops_fastred(ops):
    """D-Reduzierbarkeit über die C-Bibliothek fastred."""
    import fastred
    return bool(fastred.check(list(ops))["d_reducible"])


def orient_disk(ring, tris):
    """Richtet die Dreiecke einer Scheibe einheitlich aus und den Ring passend dazu."""
    tris = [tuple(t) for t in tris]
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
                if j not in orient:
                    w = [x for x in tris[j] if x != u and x != v][0]
                    orient[j] = (v, u, w)
                    stack.append(j)
    assert len(orient) == len(tris)
    return list(ring), [orient[i] for i in range(len(tris))]


def warm(k_max):
    """Füllt die Tabellen im Elternprozess, damit Kindprozesse (fork) sie erben."""
    for k in range(4, k_max + 1):
        orbit_arrays(k)
        n_types(k)
