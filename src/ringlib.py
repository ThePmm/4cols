"""Ringfärbungen, Schäl-Operatoren und Kempe-Struktur für Fast-Triangulierungen.

Eine Fast-Triangulierung ist ein ebener Graph, dessen Aussenfläche von einem
Kreis (dem Ring) berandet wird und dessen innere Flächen Dreiecke sind. Dieses
Modul stellt die Bausteine bereit, auf denen alle Versuche aufbauen:

- `ring_types(k)`: eigentliche 4-Färbungen des Rings C_k bis auf Farbpermutation.
- `E_table`, `C_table`: die beiden Schäl-Operatoren als Indextabellen. E fügt
  ein Dreieck mit neuem Ringknoten an, C schliesst eine Ecke des Rings.
- `kempe_orbits(k)`: für jeden Typ und jede Farbpaarung die Mengen von
  Färbungen, die durch Kempe-Tausch auseinander hervorgehen.
- `NearTri`: expliziter Graph zu einer Operatorfolge, für Gegenproben.

Konvention: Der Ring ist gegen den Uhrzeigersinn notiert, Positionen 0..k-1.
"""
from __future__ import annotations

from functools import lru_cache
import numpy as np

# Die drei Zerlegungen der vier Farben in zwei Paare.
# CLS[th][farbe] ist die Klasse (0 oder 1), PARTNER[th][farbe] die andere Farbe
# derselben Klasse.
CLS = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))
PARTNER = ((1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0))


def canon(c):
    """Benennt die Farben nach der Reihenfolge ihres ersten Auftretens um."""
    m = {}
    out = []
    for x in c:
        if x not in m:
            m[x] = len(m)
        out.append(m[x])
    return tuple(out)


@lru_cache(None)
def ring_types(k):
    """Alle eigentlichen 4-Färbungen von C_k bis auf Farbpermutation, lexikografisch."""
    res = []

    def rec(c, mx):
        if len(c) == k:
            if c[-1] != c[0]:
                res.append(tuple(c))
            return
        for x in range(min(mx + 1, 3) + 1):
            if x != c[-1]:
                c.append(x)
                rec(c, max(mx, x))
                c.pop()

    rec([0], 0)
    return tuple(res)


@lru_cache(None)
def type_index(k):
    return {t: i for i, t in enumerate(ring_types(k))}


def n_types(k):
    return len(ring_types(k))


# ---------------------------------------------------------------------------
# Schäl-Operatoren
# ---------------------------------------------------------------------------

@lru_cache(None)
def E_table(k, i):
    """Indextabelle für E_i: Ring k -> Ring k+1.

    E_i setzt ein Dreieck auf die Ringkante (v_i, v_{i+1}). Der neue Knoten
    steht danach an Position i+1. Rückgabe: Array der Länge T_{k+1}. Der Eintrag
    zu einem neuen Typ ist der Index des alten Typs, auf den er eingeschränkt
    wird, oder -1, falls v_i und v_{i+1} dieselbe Farbe hätten.
    """
    new_types = ring_types(k + 1)
    idx = type_index(k)
    out = np.full(len(new_types), -1, dtype=np.int64)
    for j, t in enumerate(new_types):
        if t[i] != t[(i + 2) % (k + 1)]:
            old = t[: i + 1] + t[i + 2:]
            out[j] = idx[canon(old)]
    return out


@lru_cache(None)
def C_table(k, i):
    """Indextabellen für C_i: Ring k -> Ring k-1.

    C_i fügt die Kante (v_{i-1}, v_{i+1}) ein, v_i wird innerer Knoten. Zu jedem
    neuen Typ gibt es genau zwei Farben für v_i. Rückgabe: zwei Arrays der Länge
    T_{k-1} mit den Indizes der beiden alten Typen. Zählvektoren werden über
    beide Einträge summiert, Mengen vereinigt.
    """
    assert k >= 4
    new_types = ring_types(k - 1)
    idx = type_index(k)
    a = np.empty(len(new_types), dtype=np.int64)
    b = np.empty(len(new_types), dtype=np.int64)
    for j, t in enumerate(new_types):
        left = t[(i - 1) % (k - 1)]
        right = t[i % (k - 1)]
        xs = [x for x in range(4) if x != left and x != right]
        olds = [idx[canon(t[:i] + (x,) + t[i:])] for x in xs]
        a[j], b[j] = olds
    return a, b


def apply_E(vec, k, i):
    """Wendet E_i auf einen Zählvektor oder eine Mengen-Maske (bool) an."""
    e = E_table(k, i)
    out = np.zeros(len(e), dtype=vec.dtype)
    m = e >= 0
    out[m] = vec[e[m]]
    return out


def apply_C(vec, k, i):
    """Wendet C_i auf einen Zählvektor oder eine Mengen-Maske (bool) an."""
    a, b = C_table(k, i)
    if vec.dtype == bool:
        return vec[a] | vec[b]
    return vec[a] + vec[b]


def start_vec(dtype=np.int64):
    """Zählvektor des einzelnen Dreiecks (Ring 3, ein Typ)."""
    return np.ones(1, dtype=dtype)


def run_ops(ops, dtype=np.int64):
    """Zählvektor nach einer Operatorfolge. ops: Liste von ('E'|'C', i)."""
    v = start_vec(dtype)
    k = 3
    for op, i in ops:
        if op == 'E':
            v = apply_E(v, k, i)
            k += 1
        else:
            v = apply_C(v, k, i)
            k -= 1
    return k, v


# ---------------------------------------------------------------------------
# Diedergruppe auf Typen
# ---------------------------------------------------------------------------

@lru_cache(None)
def dihedral_perms(k):
    """Liste von (f, r, perm). Das Bild eines Typs t ist der Typ der Färbung
    j -> t[(f*j + r) mod k]. perm[t] ist der Index dieses Bildes."""
    types = ring_types(k)
    idx = type_index(k)
    out = []
    for f in (1, -1):
        for r in range(k):
            perm = np.array(
                [idx[canon(tuple(t[(f * j + r) % k] for j in range(k)))] for t in types],
                dtype=np.int64,
            )
            out.append((f, r, perm))
    return out


def mask_to_int(mask):
    """Bool-Array -> Python-int (Bit t gesetzt, wenn Typ t enthalten ist)."""
    return int.from_bytes(np.packbits(mask, bitorder='little').tobytes(), 'little')


def int_to_mask(x, n):
    return np.array([(x >> j) & 1 for j in range(n)], dtype=bool)


def canonical_mask(mask, k):
    """Kleinster Vertreter einer Menge unter der Diedergruppe.

    Rückgabe: (int-Schlüssel, Index des Gruppenelements in dihedral_perms(k))."""
    best = None
    best_g = 0
    for g, (_, _, perm) in enumerate(dihedral_perms(k)):
        img = np.zeros_like(mask)
        img[perm] = mask
        key = mask_to_int(img)
        if best is None or key < best:
            best, best_g = key, g
    return best, best_g


# ---------------------------------------------------------------------------
# Nichtkreuzende Partitionen und Kreweras-Komplement
# ---------------------------------------------------------------------------

def _set_partitions(m):
    if m == 0:
        yield []
        return

    def rec(i, blocks):
        if i == m:
            yield [list(b) for b in blocks]
            return
        for b in blocks:
            b.append(i)
            yield from rec(i + 1, blocks)
            b.pop()
        blocks.append([i])
        yield from rec(i + 1, blocks)
        blocks.pop()

    yield from rec(0, [])


def _is_noncrossing(blocks):
    for x in range(len(blocks)):
        for y in range(x + 1, len(blocks)):
            b1, b2 = blocks[x], blocks[y]
            for a in b1:
                for c in b1:
                    if a < c:
                        ins = any(a < e < c for e in b2)
                        outs = any(e < a or e > c for e in b2)
                        if ins and outs:
                            return False
    return True


@lru_cache(None)
def nc_partitions(m):
    """Nichtkreuzende Partitionen von range(m) als Tupel von Tupeln."""
    return tuple(
        tuple(tuple(b) for b in p) for p in _set_partitions(m) if _is_noncrossing(p)
    )


@lru_cache(None)
def nc_with_kreweras(m):
    """Paare (pi, kr): pi partitioniert die geraden Läufe, kr die ungeraden.

    Die Punkte liegen in der Reihenfolge A_0, B_0, A_1, B_1, ... auf dem Kreis.
    B_i und B_j hängen genau dann zusammen, wenn kein Block von pi Elemente auf
    beiden Seiten der Sehne (B_i, B_j) hat. In einer Triangulierung der Scheibe
    ist das die tatsächliche Zusammenhangsstruktur der Gegenklasse (Hex-Lemma).
    """
    out = []
    for p in nc_partitions(m):
        parent = list(range(m))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for i in range(m):
            for j in range(i + 1, m):
                arc = set(range(i + 1, j + 1))
                separated = any(
                    any(a in arc for a in b) and any(a not in arc for a in b) for b in p
                )
                if not separated:
                    parent[find(i)] = find(j)
        groups = {}
        for i in range(m):
            groups.setdefault(find(i), []).append(i)
        kr = tuple(tuple(g) for g in groups.values())
        assert len(p) + len(kr) == m + 1
        out.append((p, kr))
    return tuple(out)


def runs_of(c, th):
    """Zerlegt den Ring in maximale Läufe gleicher Farbklasse bezüglich th.

    Rückgabe: Liste von Positionslisten in zyklischer Reihenfolge, die Klassen
    wechseln ab. None, wenn der ganze Ring in einer Klasse liegt."""
    k = len(c)
    w = [CLS[th][x] for x in c]
    if all(x == w[0] for x in w):
        return None
    s = next(j for j in range(k) if w[j] != w[j - 1])
    runs = []
    cur = [s]
    for d in range(1, k):
        j = (s + d) % k
        if w[j] == w[cur[-1]]:
            cur.append(j)
        else:
            runs.append(cur)
            cur = [j]
    runs.append(cur)
    assert len(runs) % 2 == 0
    return runs


def blocks_of(p, kr):
    """Blöcke als Listen von Laufindizes (gerade Läufe nach p, ungerade nach kr)."""
    return [[2 * a for a in b] for b in p] + [[2 * a + 1 for a in b] for b in kr]


def swap_blocks(c, th, runs, blocks, which):
    """Tauscht in den gewählten Blöcken die beiden Farben der jeweiligen Klasse."""
    cc = list(c)
    for bi in which:
        for r in blocks[bi]:
            for j in runs[r]:
                cc[j] = PARTNER[th][cc[j]]
    return tuple(cc)


@lru_cache(None)
def kempe_orbits(k):
    """orbits[t][th] = Liste (über alle Kettenstrukturen) von Tupeln von Typindizes.

    Ein Eintrag enthält alle Typen, die aus Typ t entstehen, wenn bei fester
    Kettenstruktur eine beliebige Teilmenge der Ketten umgefärbt wird. Die Ketten
    der Läufe 0 und 1 bleiben fest, weil ihr Tausch nur eine Farbpermutation ist.
    """
    types = ring_types(k)
    idx = type_index(k)
    out = []
    for t in types:
        per_th = []
        for th in range(3):
            runs = runs_of(t, th)
            if runs is None:
                per_th.append(((idx[t],),))
                continue
            m = len(runs) // 2
            lst = []
            for p, kr in nc_with_kreweras(m):
                blocks = blocks_of(p, kr)
                free = [bi for bi, b in enumerate(blocks) if 0 not in b and 1 not in b]
                orb = set()
                for mask in range(1 << len(free)):
                    which = [free[x] for x in range(len(free)) if mask >> x & 1]
                    orb.add(idx[canon(swap_blocks(t, th, runs, blocks, which))])
                lst.append(tuple(sorted(orb)))
            per_th.append(tuple(lst))
        out.append(tuple(per_th))
    return tuple(out)


def largest_consistent_subset(k, mask):
    """Grösste Kempe-konsistente Teilmenge einer Menge von Typen (bool-Array).

    Eine Menge ist konsistent, wenn es zu jedem ihrer Typen und jeder
    Farbpaarung eine Kettenstruktur gibt, deren ganze Bahn in der Menge liegt.
    Jede Menge Phi(G) einer echten Fast-Triangulierung ist konsistent.
    """
    orbits = kempe_orbits(k)
    cur = mask.copy()
    changed = True
    while changed:
        changed = False
        for t in np.flatnonzero(cur):
            for th in range(3):
                if not any(all(cur[u] for u in orb) for orb in orbits[t][th]):
                    cur[t] = False
                    changed = True
                    break
    return cur


def is_consistent(k, mask):
    return bool((largest_consistent_subset(k, mask) == mask).all())


# ---------------------------------------------------------------------------
# Expliziter Graph zu einer Operatorfolge
# ---------------------------------------------------------------------------

class NearTri:
    """Fast-Triangulierung, aufgebaut aus einem Dreieck durch E- und C-Schritte.

    Dient als Gegenprobe für die Tabellen und als Quelle für Zeichnungen."""

    def __init__(self):
        self.n = 3
        self.ring = [0, 1, 2]
        self.tris = [(0, 1, 2)]
        self.adj = {0: {1, 2}, 1: {0, 2}, 2: {0, 1}}
        self.multi = False  # True, sobald ein C-Schritt eine vorhandene Kante verdoppelt

    def E(self, i):
        k = len(self.ring)
        u, v = self.ring[i], self.ring[(i + 1) % k]
        w = self.n
        self.n += 1
        self.adj[w] = {u, v}
        self.adj[u].add(w)
        self.adj[v].add(w)
        self.tris.append((v, u, w))
        self.ring.insert(i + 1, w)
        return self

    def C(self, i):
        k = len(self.ring)
        assert k >= 4
        u, x, v = self.ring[i - 1], self.ring[i], self.ring[(i + 1) % k]
        if v in self.adj[u]:
            self.multi = True
        self.adj[u].add(v)
        self.adj[v].add(u)
        self.tris.append((v, x, u))
        self.ring.pop(i)
        return self

    def apply(self, ops):
        for op, i in ops:
            (self.E if op == 'E' else self.C)(i)
        return self

    def transform_ring(self, f, r):
        """Benennt die Ringpositionen um: neue Position j <- alte (f*j + r) mod k."""
        k = len(self.ring)
        self.ring = [self.ring[(f * j + r) % k] for j in range(k)]
        return self

    @property
    def k(self):
        return len(self.ring)

    def interior(self):
        rs = set(self.ring)
        return [v for v in range(self.n) if v not in rs]

    def edges(self):
        return sorted((u, v) for u in self.adj for v in self.adj[u] if u < v)

    def count_extensions(self, ring_col):
        """Anzahl der 4-Färbungen des Graphen, die die Ringfärbung fortsetzen."""
        col = {v: c for v, c in zip(self.ring, ring_col)}
        for u in self.ring:
            for v in self.adj[u]:
                if v in col and col[u] == col[v]:
                    return 0
        inner = self.interior()
        # Knoten mit vielen bereits gefärbten Nachbarn zuerst.
        inner.sort(key=lambda v: -len([u for u in self.adj[v] if u in col]))

        def rec(j):
            if j == len(inner):
                return 1
            v = inner[j]
            used = {col[u] for u in self.adj[v] if u in col}
            tot = 0
            for c in range(4):
                if c not in used:
                    col[v] = c
                    tot += rec(j + 1)
                    del col[v]
            return tot

        return rec(0)

    def nvec(self):
        return np.array([self.count_extensions(t) for t in ring_types(self.k)], dtype=np.int64)

    def all_colorings(self, ring_col):
        """Alle Fortsetzungen einer Ringfärbung als dicts Knoten -> Farbe."""
        col = {v: c for v, c in zip(self.ring, ring_col)}
        for u in self.ring:
            for v in self.adj[u]:
                if v in col and col[u] == col[v]:
                    return
        inner = self.interior()

        def rec(j):
            if j == len(inner):
                yield dict(col)
                return
            v = inner[j]
            used = {col[u] for u in self.adj[v] if u in col}
            for c in range(4):
                if c not in used:
                    col[v] = c
                    yield from rec(j + 1)
                    del col[v]

        yield from rec(0)


def tutte_layout(n, edges, ring):
    """Baryzentrische Einbettung: Ring auf dem Einheitskreis, Rest im Schwerpunkt."""
    pos = np.zeros((n, 2))
    k = len(ring)
    fixed = set(ring)
    for j, v in enumerate(ring):
        a = 2 * np.pi * j / k + np.pi / 2
        pos[v] = (np.cos(a), np.sin(a))
    inner = [v for v in range(n) if v not in fixed]
    if not inner:
        return pos
    loc = {v: j for j, v in enumerate(inner)}
    A = np.zeros((len(inner), len(inner)))
    bx = np.zeros((len(inner), 2))
    nb = {v: [] for v in range(n)}
    for u, v in edges:
        nb[u].append(v)
        nb[v].append(u)
    for v in inner:
        A[loc[v], loc[v]] = len(nb[v])
        for u in nb[v]:
            if u in fixed:
                bx[loc[v]] += pos[u]
            else:
                A[loc[v], loc[u]] -= 1
    sol = np.linalg.solve(A, bx)
    for v in inner:
        pos[v] = sol[loc[v]]
    return pos
