"""Eigenes Orakel für reduzierbare Konfigurationen (Meilenstein M4).

Das Orakel ersetzt den Abgleich mit einer veröffentlichten Liste. Zu einem
Axle sucht es im Skelett zusammenhängende Mengen von Knoten mit bestimmtem
Grad, baut zu jeder Menge die freie Vervollständigung und prüft sie mit
`fastred` auf D-Reduzierbarkeit. Jede reduzierbare Konfiguration kommt in die
Liste des Rechenkerns. Danach arbeitet die Suche wie in M3.

Kandidaten müssen Konfigurationen im Sinn von Robertson et al. sein
(Steinberger, Abschnitt 3):

- G(K) ist zusammenhängend, alle inneren Flächen sind Dreiecke. Geprüft wird,
  dass alle Lücken zwischen Nachbarn an derselben äusseren Fläche liegen.
- Ein Schnittknoten hat genau zwei Lücken mit je einem Ringknoten.
- Die Ringgrösse liegt zwischen 6 und `kmax`.

Zusätzlich verlangt das Orakel Radius höchstens 2 (Bedingung des
Referenzprogramms), gute Lage im Skelett und höchstens drei Ringnachbarn je
Knoten.

Zwischenspeicher: `seen` merkt sich Mengen nach Positionen und Graden,
`tested` das Ergebnis je Konfiguration unter einem kanonischen Schlüssel. Eine
gemeinsame Datei teilt `tested` zwischen den Prozessen.
"""
from __future__ import annotations

import ctypes
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import fastred                                   # noqa: E402
from v17_check import Skeleton                   # noqa: E402

from . import v17_core as C                      # noqa: E402

_DIR = Path(__file__).resolve().parent
_SRC = _DIR / "v17_enum.c"
_LIB = _DIR / "libv17enum.dylib"
if not _LIB.exists() or _LIB.stat().st_mtime < _SRC.stat().st_mtime:
    subprocess.run(["clang", "-O2", "-shared", "-fPIC", "-o", str(_LIB), str(_SRC)], check=True)
_lib = ctypes.CDLL(str(_LIB))
_U64 = ctypes.POINTER(ctypes.c_uint64)
_IP = ctypes.POINTER(ctypes.c_int)
_lib.v17_enum.argtypes = [ctypes.c_int, _U64, _IP, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                          ctypes.c_int, _U64, ctypes.c_int, ctypes.c_long, _IP]


def slots(sk, p, first):
    """Nachbarn von p im Uhrzeigersinn als Liste der Länge Grad(p). Unbekannte
    Plätze (ausserhalb des Skeletts) sind None. `first[p]` ist irgendein
    Nachbar von p im Skelett."""
    g = sk.deg[p]
    tri = sk.tri
    start = first.get(p)
    ring = [None] * g
    if start is None:
        return ring
    ring[0] = start
    w, j = start, 0
    while True:
        w = tri.get((p, w))
        j += 1
        if w is None or j >= g:
            break
        ring[j] = w
    if w is None:
        w, j = start, 0
        while True:
            w = tri.get((w, p))
            j -= 1
            if w is None or -j >= g:
                break
            ring[j % g] = w
    return ring


def all_slots(sk, P):
    first = {}
    for (u, v) in sk.adjacent:
        first.setdefault(u, v)
    return {p: slots(sk, p, first) for p in P}


def build_conf(sk, S, ring_of, kmin=6, kmax=16):
    """Freie Vervollständigung der von S induzierten Teilkonfiguration des
    Skeletts im Format der Konfigurationsdateien: (n, r, adj) mit Ring 1..r.
    `ring_of` kommt aus `all_slots`. Liefert None, wenn S keine zulässige
    Konfiguration ist."""
    d = sk.d
    S = sorted(S)
    inS = set(S)
    for i in range(1, d + 1):               # gute Lage
        before = 2 * d if i == 1 else d + i - 1
        if i not in inS and before in inS and d + i in inS:
            return None
    nbs = {}
    for v in S:
        nb = [(j, u) for j, u in enumerate(ring_of[v]) if u in inS]
        if not nb:
            return None
        nbs[v] = nb
    # Lücken: gap[(v, u)] = Zahl der Ringknoten nach u um v
    gap = {}
    nxt = {}
    for v in S:
        g = sk.deg[v]
        nb = nbs[v]
        ngap = 0
        for a in range(len(nb)):
            j, u = nb[a]
            j2, w = nb[(a + 1) % len(nb)]
            size = (j2 - j - 1) % g if len(nb) > 1 else g - 1
            if size > 0:
                gap[(v, u)] = size
                nxt[(v, u)] = w
                ngap += 1
        if ngap > 2 or (ngap == 2 and any(gap[(v, u)] != 1 for _, u in nb if (v, u) in gap)):
            return None
    if not gap:
        return None
    # Umlauf um die äussere Fläche
    start = next(iter(gap))
    walk = []
    cur = start
    while True:
        walk.append(cur)
        v, u = cur
        cur = (nxt[cur], v)
        if cur not in gap:
            return None
        if cur == start:
            break
        if len(walk) > len(gap):
            return None
    if len(walk) != len(gap):               # eine zweite Fläche, die kein Dreieck ist
        return None
    r = sum(gap[c] - 1 for c in walk)
    if not kmin <= r <= kmax:
        return None
    n = r + len(S)
    num = {v: r + 1 + i for i, v in enumerate(S)}
    # Radius höchstens 2
    adjS = {v: {u for _, u in nbs[v]} for v in S}
    if not any(len(adjS[c] | {c} | {x for u in adjS[c] for x in adjS[u]}) == len(S) for c in S):
        return None
    # Ringknoten entlang des Umlaufs. Aufeinander folgende Ecken teilen
    # einen Ringknoten. Am Ende des Umlaufs schliesst sich der Ring: Ecken,
    # die dort den Ringknoten 0 treffen, liegen im Umlauf vor der ersten Ecke.
    ring_ids = {}
    ring_nb = [[] for _ in range(r)]
    wrapped = [[] for _ in range(r)]
    pos = 0
    for c in walk:
        ids = []
        for t in range(gap[c]):
            u = pos + t
            ids.append(u % r)
            (wrapped if u >= r else ring_nb)[u % r].append(num[c[0]])
        ring_ids[c] = ids
        pos += gap[c] - 1
    adj = [None] * (n + 1)
    for i in range(r):
        inner = wrapped[i] + ring_nb[i]
        adj[i + 1] = [(i + 1) % r + 1] + inner[::-1] + [(i - 1) % r + 1]
    for v in S:
        g = sk.deg[v]
        lst = [None] * g
        for j, u in nbs[v]:
            lst[j] = num[u]
            if (v, u) in gap:
                for t, i in enumerate(ring_ids[(v, u)]):
                    lst[(j + 1 + t) % g] = i + 1
        if any(x is None for x in lst):
            return None
        adj[num[v]] = lst
    if not well_formed(n, r, adj):
        return None
    return n, r, adj


def well_formed(n, r, adj):
    """Bedingungen (1) bis (7) aus ReadConf des Referenzprogramms."""
    if r < 2 or n <= r:
        return False
    for i in range(1, n + 1):
        if not (3 if i <= r else 5) <= len(adj[i]) < n:
            return False
        if any(not 1 <= x <= n for x in adj[i]):
            return False
    for i in range(1, r + 1):
        if adj[i][0] != (1 if i == r else i + 1) or adj[i][-1] != (r if i == 1 else i - 1):
            return False
        if any(x <= r for x in adj[i][1:-1]):
            return False
    if sum(len(adj[i]) for i in range(1, n + 1)) != 6 * (n - 1) - 2 * r:
        return False
    for i in range(r + 1, n + 1):
        dg = len(adj[i])
        k = 0
        for j in range(dg):
            if adj[i][j] > r and adj[i][(j + 1) % dg] <= r:
                k += 1
                if adj[i][(j + 2) % dg] <= r:
                    k += 1
        if k > 2:
            return False
    for i in range(1, n + 1):
        dg = len(adj[i])
        for j in range(dg):
            if j == dg - 1 and i <= r:
                continue
            k, a = adj[i][j], adj[i][(j + 1) % dg]
            lk = adj[k]
            if not any(lk[p] == a and lk[(p + 1) % len(lk)] == i for p in range(len(lk))
                       if not (k <= r and p == len(lk) - 1)):
                return False
    return True


def disk(n, r, adj):
    """Ringliste und Dreiecke der freien Vervollständigung für fastred."""
    tris = set()
    for v in range(r + 1, n + 1):
        lst = adj[v]
        for j in range(len(lst)):
            tris.add(tuple(sorted((v, lst[j], lst[(j + 1) % len(lst)]))))
    return list(range(1, r + 1)), sorted(tris)


def canonical(n, r, adj):
    """Schlüssel der Konfiguration bis auf Drehung und Spiegelung: kleinster
    Code eines Durchlaufs der freien Vervollständigung, der an einem Knoten
    grössten Grades beginnt und den Nachbarlisten folgt."""
    inner = range(r + 1, n + 1)
    top = max(len(adj[v]) for v in inner)
    index = [None] + [{w: j for j, w in enumerate(adj[v])} for v in range(1, n + 1)]
    best = None
    for v0 in inner:
        if len(adj[v0]) != top:
            continue
        for j0 in range(top):
            for flip in (1, -1):
                order = {v0: 0}
                todo = [(v0, j0)]
                code = []
                qi = 0
                while qi < len(todo):
                    v, st = todo[qi]
                    qi += 1
                    lst = adj[v]
                    L = len(lst)
                    seq = [1 if v > r else 0, L]
                    for t in range(L):
                        w = lst[(st + flip * t) % L]
                        if w not in order:
                            order[w] = len(order)
                            todo.append((w, index[w][v]))
                        seq.append(order[w])
                    code.append(tuple(seq))
                code = tuple(code)
                if best is None or code < best:
                    best = code
    return best


class Oracle:
    def __init__(self, d, kmax=16, size_max=13, share=None, max_tests=40, cap=3000,
                 node_cap=400000):
        self.d = d
        self.kmax = kmax
        self.size_max = size_max
        self.max_tests = max_tests
        self.cap = cap
        self.node_cap = node_cap
        self.seen = {}          # Positionen und Grade -> Schlüssel oder None
        self.tested = {}        # Schlüssel -> (reduzierbar, Konfiguration)
        self.loaded = set()     # Schlüssel, die im Rechenkern geladen sind
        self.calls = {}         # schon abgesuchte Skelette
        self.share = share
        self.offset = 0
        self.stat = dict(calls=0, enum=0, sets=0, built=0, tests=0, reducible=0, added=0,
                         incomplete=0, mismatch=0, seconds_fastred=0.0)
        self._out = (ctypes.c_uint64 * cap)()
        self._complete = ctypes.c_int(0)

    # -- gemeinsame Datei -------------------------------------------------
    def sync(self):
        """Liest Ergebnisse anderer Prozesse nach. Liefert True, wenn dabei
        eine Konfiguration in den Rechenkern geladen wurde."""
        if self.share is None or not os.path.exists(self.share):
            return False
        if os.path.getsize(self.share) <= self.offset:
            return False
        with open(self.share) as f:
            f.seek(self.offset)
            data = f.read()
        end = data.rfind("\n")
        if end < 0:
            return False
        self.offset += len(data[:end + 1].encode())
        new = False
        for line in data[:end].split("\n"):
            key, red, conf = json.loads(line)
            key = self._key(key)
            if key not in self.tested:
                self.tested[key] = (bool(red), conf)
            if red and key not in self.loaded:
                self._load(key, conf)
                new = True
        return new

    @staticmethod
    def _key(obj):
        return tuple(tuple(x) for x in obj)

    def _load(self, key, conf):
        n, r, adj = conf
        C.add_conf(n, r, adj)
        self.loaded.add(key)
        self.stat["added"] += 1

    def _record(self, key, red, conf):
        self.tested[key] = (red, conf if red else None)
        if self.share is not None:
            with open(self.share, "a") as f:
                f.write(json.dumps([key, int(red), conf if red else None]) + "\n")

    # -- Suche im Skelett -------------------------------------------------
    def reduce(self, low, upp, must=None):
        """Spielt das Verfahren Reduce nach und fragt bei jedem Teil-Axle, in
        dem die bisherige Liste nichts findet, das Orakel. Liefert True, wenn
        danach jeder Teil-Axle eine Konfiguration enthält. Die Entscheidung,
        ob der Axle reduzierbar ist, trifft danach der Kern."""
        stack = [(low, upp, must)]
        while stack:
            lo, up, m = stack.pop()
            h, img = C.semi(lo, up)
            if h < 0 and self.sync():
                h, img = C.semi(lo, up)
            if h < 0:
                if not self.discover(lo, up, m):
                    return False
                h, img = C.semi(lo, up)
                if h < 0:
                    self.stat["mismatch"] += 1
                    return False
            _, n, r, _ = C.state["confs"][h]
            for i in range(r + 1, n + 1):
                v = int(img[i])
                if lo[v] < up[v]:
                    u2 = up.copy()
                    u2[v] = up[v] - 1
                    stack.append((lo, u2, v))
        return True

    def discover(self, low, upp, must=None):
        """Sucht im Skelett des Axle nach reduzierbaren Konfigurationen und
        lädt sie in den Rechenkern. Mit `must` werden nur Mengen geprüft, die
        diese Position enthalten. Liefert True, wenn eine reduzierbare
        Konfiguration gut liegend im Skelett erscheint."""
        d = self.d
        self.stat["calls"] += 1
        low = [int(x) for x in low]
        upp = [int(x) for x in upp]
        deg = list(upp)
        deg[0] = d
        P = [0] if d <= 11 else []
        for p in range(1, 5 * d + 1):
            if deg[p] > 8:
                continue
            if p > 2 * d:
                i = (p - 1) % d + 1
                if low[i] != upp[i] or low[i] < (p - 1) // d + 4:
                    continue
            P.append(p)
        if len(P) < 4 or len(P) > 64:
            return False
        if must is not None and must not in P:
            return False
        spokes = tuple(upp[1:d + 1])
        ck = (tuple((p, deg[p]) for p in P), spokes, must)
        if ck in self.calls:
            return self.calls[ck]
        self.sync()
        sk = Skeleton(d, low, upp)
        idx = {p: i for i, p in enumerate(P)}
        adj = (ctypes.c_uint64 * len(P))()
        for (u, v) in sk.adjacent:
            if u in idx and v in idx:
                adj[idx[u]] |= 1 << idx[v]
        gamma = (ctypes.c_int * len(P))(*[deg[p] for p in P])
        cnt = _lib.v17_enum(len(P), adj, gamma, -1 if must is None else idx[must], 4,
                            self.size_max, self.kmax, self._out, self.cap, self.node_cap,
                            ctypes.byref(self._complete))
        self.stat["enum"] += 1
        self.stat["sets"] += cnt
        if not self._complete.value:
            self.stat["incomplete"] += 1
        ring_of = None
        cands = []
        hit = False
        for c in range(cnt):
            mask = self._out[c]
            S = [P[i] for i in range(len(P)) if mask >> i & 1]
            k1 = (tuple((p, deg[p]) for p in S), spokes)
            if k1 in self.seen:
                key = self.seen[k1]
                if key is not None and self.tested[key][0]:
                    if key not in self.loaded:
                        self._load(key, self.tested[key][1])
                    hit = True
                continue
            if ring_of is None:
                ring_of = all_slots(sk, P)
            conf = build_conf(sk, S, ring_of, 6, self.kmax)
            self.stat["built"] += 1
            if conf is None:
                self.seen[k1] = None
                continue
            cands.append((conf[1] - len(S), conf[1], k1, conf))
        # Kleiner Ring und viele innere Knoten zuerst: solche Konfigurationen
        # sind am ehesten reduzierbar, und die Prüfung ist am billigsten.
        cands.sort(key=lambda c: (c[0], c[1]))
        tests = 0
        skipped = False
        for _, _, k1, conf in cands:
            key = canonical(*conf)
            if key not in self.tested:
                if tests >= self.max_tests:
                    skipped = True      # bleibt unentschieden und wird nicht gemerkt
                    continue
                tests += 1
                ring, tris = disk(*conf)
                res = fastred.check_disk(ring, tris)
                self.stat["tests"] += 1
                self.stat["seconds_fastred"] += res["seconds"]
                self._record(key, bool(res["d_reducible"]), [conf[0], conf[1], conf[2]])
                if res["d_reducible"]:
                    self.stat["reducible"] += 1
            self.seen[k1] = key
            red, stored = self.tested[key]
            if red:
                if key not in self.loaded:
                    self._load(key, stored)
                hit = True
        if not skipped and self._complete.value:
            self.calls[ck] = hit        # dieses Skelett ist vollständig abgesucht
        return hit
