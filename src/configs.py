"""Konfigurationen, freie Vervollständigung und D-Reduzierbarkeit.

Eine Konfiguration besteht aus einem Kern (ein kleiner ebener Graph, dessen
innere Flächen Dreiecke sind) und einem Sollgrad gamma(v) für jeden Kernknoten.
Die freie Vervollständigung ergänzt den Ring: jeder Kernknoten erhält so viele
Ringnachbarn, dass sein Grad gamma(v) erreicht. Phi(K) ist die Menge der
Ringfärbungen, die sich in den Kern fortsetzen lassen.

Unterstützt werden Kerne, die ein einzelner Knoten, eine einzelne Kante oder
eine 2-zusammenhängende triangulierte Scheibe sind. Kerne mit Schnittknoten
werden nicht erzeugt.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
import itertools

import numpy as np

from ringlib import NearTri, largest_consistent_subset, ring_types


@dataclass
class Core:
    n: int
    walk: list          # Randlauf gegen den Uhrzeigersinn
    tris: list          # Dreiecke, gegen den Uhrzeigersinn orientiert
    adj: dict
    name: str = ""

    def deg(self, v):
        return len(self.adj[v])

    def boundary(self):
        return set(self.walk)

    def interior(self):
        b = self.boundary()
        return [v for v in range(self.n) if v not in b]


def vertex_core():
    return Core(1, [0], [], {0: set()}, "Knoten")


def edge_core():
    return Core(2, [0, 1], [], {0: {1}, 1: {0}}, "Kante")


def core_from_ops(ops, name=""):
    g = NearTri().apply(ops)
    assert not g.multi
    return Core(g.n, list(g.ring), list(g.tris), {v: set(a) for v, a in g.adj.items()}, name)


# ---------------------------------------------------------------------------
# Kanonische Form triangulierter Scheiben
# ---------------------------------------------------------------------------

def _rotation(core):
    """Nachbarn jedes Knotens in Drehrichtung gegen den Uhrzeigersinn.

    Für Randknoten beginnt die Liste beim nächsten Randknoten und endet beim
    vorigen. Für innere Knoten ist die Liste zyklisch."""
    succ = {v: {} for v in range(core.n)}
    for (x, y, z) in core.tris:
        succ[x][y] = z
        succ[y][z] = x
        succ[z][x] = y
    rot = {}
    L = len(core.walk)
    pos = {v: j for j, v in enumerate(core.walk)}
    for v in range(core.n):
        if v in pos:
            cur = core.walk[(pos[v] + 1) % L]
            lst = [cur]
            while cur in succ[v]:
                cur = succ[v][cur]
                lst.append(cur)
        else:
            start = next(iter(succ[v]))
            lst = [start]
            cur = succ[v][start]
            while cur != start:
                lst.append(cur)
                cur = succ[v][cur]
        assert len(lst) == len(core.adj[v]), (v, lst, core.adj[v])
        rot[v] = lst
    return rot


def _labelings(core):
    """Alle Wurzel-Beschriftungen (eine pro Randposition und Orientierung)."""
    rot = _rotation(core)
    L = len(core.walk)
    for j in range(L):
        for d in (1, -1):
            root = core.walk[j]
            ref0 = core.walk[(j + d) % L]
            label = {root: 0}
            queue = [(root, ref0)]
            qi = 0
            while qi < len(queue):
                v, ref = queue[qi]
                qi += 1
                lst = rot[v] if d == 1 else rot[v][::-1]
                s = lst.index(ref)
                for u in lst[s:] + lst[:s]:
                    if u not in label:
                        label[u] = len(label)
                        queue.append((u, v))
            code = (
                tuple(sorted(tuple(sorted(label[x] for x in t)) for t in core.tris)),
                tuple(label[core.walk[(j + d * s) % L]] for s in range(L)),
            )
            yield code, label


def canonical_core_code(core):
    return min(code for code, _ in _labelings(core))


def canonical_config_key(core, gamma):
    """Kanonischer Schlüssel für (Kern, gamma) bis auf Isomorphie des Kerns."""
    if core.n == 1:
        return ("v", (gamma[0],))
    if core.n == 2:
        return ("e", tuple(sorted(gamma)))
    best = None
    for code, label in _labelings(core):
        inv = {l: v for v, l in label.items()}
        key = (code, tuple(gamma[inv[l]] for l in range(core.n)))
        if best is None or key < best:
            best = key
    return best


@lru_cache(None)
def enumerate_disk_ops(n_max):
    """Operatorfolgen für alle triangulierten Scheiben mit höchstens n_max Knoten,
    je eine pro Isomorphieklasse."""
    seen = {}
    start = ()
    c0 = core_from_ops(start)
    seen[canonical_core_code(c0)] = start
    frontier = [start]
    while frontier:
        nxt = []
        for ops in frontier:
            g = NearTri().apply(ops)
            k = g.k
            cand = []
            if g.n < n_max:
                cand += [('E', i) for i in range(k)]
            if k >= 4:
                cand += [('C', i) for i in range(k)]
            for op in cand:
                ops2 = ops + (op,)
                g2 = NearTri().apply(ops2)
                if g2.multi:
                    continue
                code = canonical_core_code(Core(g2.n, g2.ring, g2.tris, g2.adj))
                if code not in seen:
                    seen[code] = ops2
                    nxt.append(ops2)
        frontier = nxt
    return tuple(seen.values())


# ---------------------------------------------------------------------------
# Freie Vervollständigung
# ---------------------------------------------------------------------------

@dataclass
class Completion:
    n_core: int
    n: int
    ring: list
    adj: dict
    gamma: tuple
    core: Core = field(repr=False, default=None)

    @property
    def k(self):
        return len(self.ring)

    def edges(self):
        return sorted((u, v) for u in self.adj for v in self.adj[u] if u < v)

    def count_extensions(self, ring_col):
        col = {v: c for v, c in zip(self.ring, ring_col)}
        order = sorted(range(self.n_core), key=lambda v: -len([u for u in self.adj[v] if u in col]))

        def rec(j):
            if j == len(order):
                return 1
            v = order[j]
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

    def phi(self):
        return self.nvec() > 0


def ring_size(core, gamma):
    """Ringgrösse der freien Vervollständigung, ohne sie aufzubauen."""
    if core.n == 1:
        return gamma[0]
    return sum(gamma[v] - core.deg(v) - 1 for v in core.walk)


def free_completion(core, gamma):
    """Baut die freie Vervollständigung. gamma: Sollgrad je Kernknoten.

    Gibt None zurück, wenn gamma nicht zulässig ist (innerer Knoten mit
    falschem Grad, Randknoten ohne Ringnachbar, Ring kürzer als 4)."""
    gamma = tuple(gamma)
    for v in core.interior():
        if gamma[v] != core.deg(v):
            return None
    if core.n == 1:
        k = gamma[0]
        ring = list(range(1, k + 1))
        adj = {0: set(ring)}
        for j, r in enumerate(ring):
            adj[r] = {0, ring[j - 1], ring[(j + 1) % k]}
        return Completion(1, k + 1, ring, adj, gamma, core)

    L = len(core.walk)
    # p[j]: Anzahl privater Ringnachbarn an Ecke j. -1 heisst, die Ringknoten der
    # beiden anliegenden Randkanten fallen zusammen.
    p = [gamma[core.walk[j]] - core.deg(core.walk[j]) - 2 for j in range(L)]
    if any(x < -1 for x in p) or all(x == -1 for x in p):
        return None
    if sum(x + 1 for x in p) < 4:
        return None
    adj = {v: set(a) for v, a in core.adj.items()}
    n = core.n
    j0 = next(j for j in range(L) if p[j] >= 0)
    r = [None] * L       # r[j]: Ringknoten über der Randkante walk[j] -> walk[j+1]
    priv = [[] for _ in range(L)]
    ring = []
    for s in range(L):
        j = (j0 + s) % L
        if p[j] >= 0:
            for _ in range(p[j]):
                priv[j].append(n)
                ring.append(n)
                n += 1
            r[j] = n
            ring.append(n)
            n += 1
        else:
            r[j] = r[j - 1]
    for v in ring:
        adj[v] = set()

    def link(a, b):
        adj[a].add(b)
        adj[b].add(a)

    for j in range(L):
        w, w2 = core.walk[j], core.walk[(j + 1) % L]
        link(w, r[j])
        link(w2, r[j])
        for x in priv[j]:
            link(w, x)
    k = len(ring)
    for s in range(k):
        link(ring[s], ring[(s + 1) % k])
    for v in range(core.n):
        assert len(adj[v]) == gamma[v], (v, len(adj[v]), gamma)
    return Completion(core.n, n, ring, adj, gamma, core)


# ---------------------------------------------------------------------------
# Reduzierbarkeit
# ---------------------------------------------------------------------------

def d_reducible(comp, phi=None):
    """D-Reduzierbarkeit: Keine nichtleere Kempe-konsistente Menge von
    Ringfärbungen vermeidet Phi(K). Rückgabe: (bool, Restmenge als bool-Array)."""
    if phi is None:
        phi = comp.phi()
    rest = largest_consistent_subset(comp.k, ~phi)
    return (not rest.any()), rest


def gamma_assignments(core, degrees, k_max, k_min=4):
    """Alle zulässigen Sollgrad-Vektoren mit Werten aus `degrees` und Ring <= k_max."""
    inner = set(core.interior())
    choices = []
    for v in range(core.n):
        if v in inner:
            choices.append([core.deg(v)] if core.deg(v) in degrees else [])
        elif core.n == 1:
            choices.append(list(degrees))
        else:
            choices.append([d for d in degrees if d >= core.deg(v) + 1])
    for gamma in itertools.product(*choices):
        k = ring_size(core, gamma)
        if k_min <= k <= k_max:
            yield gamma


def named_examples():
    """Einige klassische Konfigurationen als (Name, Kern, gamma)."""
    diamond = core_from_ops((('E', 0),), "Raute")          # zwei Dreiecke mit gemeinsamer Kante
    tri = core_from_ops((), "Dreieck")
    out = [
        ("Knoten Grad 4", vertex_core(), (4,)),
        ("Knoten Grad 5", vertex_core(), (5,)),
        ("Knoten Grad 6", vertex_core(), (6,)),
        ("Kante 5-5", edge_core(), (5, 5)),
        ("Kante 5-6", edge_core(), (5, 6)),
        ("Dreieck 5-5-5", tri, (5, 5, 5)),
        ("Birkhoff-Diamant (Raute 5-5-5-5)", diamond, (5, 5, 5, 5)),
    ]
    return out


if __name__ == "__main__":
    for name, core, gamma in named_examples():
        comp = free_completion(core, gamma)
        phi = comp.phi()
        ok, rest = d_reducible(comp, phi)
        print(f"{name:36s} Ring {comp.k:2d}  |Phi| = {int(phi.sum()):3d} von {len(phi):3d}  "
              f"D-reduzierbar: {'ja' if ok else 'nein'}  (Rest {int(rest.sum())})")
    for n in range(3, 8):
        print(f"triangulierte Scheiben mit höchstens {n} Knoten: {len(enumerate_disk_ops(n))}")
