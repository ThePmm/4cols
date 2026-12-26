"""V17, getrenntes Prüfskript für eine Fallunterscheidung (Presentation).

Das Skript liest eine Fallunterscheidung im Format der Beweisskripte von
Robertson, Sanders, Seymour und Thomas und prüft jede Zeile. Es benutzt weder
den Suchcode noch den C-Kern von V17. Regeln, Outlets, Skelett und die Suche
nach Konfigurationen sind hier ein zweites Mal und auf anderem Weg
geschrieben. Die Definitionen stammen aus «Discharging cartwheels»
(arXiv 1401.6485), Abschnitte 1 bis 6.

Geprüft wird:

- Aufbau: Jede Bedingungszeile teilt den Axle ihrer Stufe in zwei Teile, die
  zusammen den Axle ergeben. Jeder Teil endet mit einer Begründung.
- R: Der Axle ist reduzierbar (Abschnitt 6). Dafür wird im Skelett eine
  Konfiguration der Liste gesucht. Die gefundene Abbildung wird danach ohne
  Rückgriff auf die Suche geprüft: injektiv, Grade gleich, jedes Dreieck der
  Konfiguration ist ein Dreieck des Skeletts mit einheitlichem Umlaufsinn,
  das Bild ist induziert und liegt gut.
- H: Das Hubcap überdeckt jede Speiche zweimal, erfüllt (H2), und jedes Glied
  (x, y, v) besteht das Verfahren CheckBound aus Abschnitt 3.
- S: Der Axle liegt im gedrehten oder gespiegelten Bild eines Axle, der an
  dieser Stelle schon erledigt ist (Abschnitte 4 und 5).

Aufruf:
    python3 v17_check.py SKRIPT [--rules DATEI] [--confs DATEI] [--jobs N]
                         [--json AUSGABE]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEF_RULES = HERE / "discharge" / "data" / "steinberger_L_42"
DEF_CONFS = HERE / "fastred" / "data" / "steinberger_2822.conf"
INF = 12

# Tabellen der Regeldatei (ReadOutlets im Referenzprogramm, Manuskript
# Abschnitt 2): v_i ist der dritte Knoten des Dreiecks im Uhrzeigersinn über
# der gerichteten Kante (v_TU[i], v_TV[i]).
TU = (0, 0, 0, 1, 0, 3, 2, 1, 4, 3, 8, 3, 0, 0, 5, 6, 15, 0, 7, 14, 19, 2, 1, 1, 1, 3, 16, 20, 3)
TV = (0, 0, 1, 0, 2, 0, 1, 3, 2, 5, 2, 9, 4, 12, 0, 1, 1, 13, 3, 0, 0, 6, 7, 22, 23, 17, 1, 0, 25)


# ---------------------------------------------------------------------
# Cartwheel: Positionen und Dreiecke

def turn(p, k, d):
    """Position p nach Drehung um k Speichen. Speichen bleiben Speichen, Hüte
    bleiben Hüte, Fächer bleiben in ihrer Lage über der Speiche."""
    layer, i = divmod(p - 1, d)
    return layer * d + (i + k) % d + 1


def mirror(p, d):
    """Spiegelung, die die Speichen i und d+1-i vertauscht. Der Hut zwischen
    den Speichen i und i+1 geht auf den Hut zwischen d-i und d+1-i."""
    if p <= d:
        return d + 1 - p
    if p < 2 * d:
        return 3 * d - p
    return 2 * d


def fan_path(d, i, k):
    """Knoten ausserhalb der Speichen um die Speiche i vom Grad k, vom Hut
    vor i bis zum Hut nach i im Uhrzeigersinn."""
    before = 2 * d if i == 1 else d + i - 1
    return [before] + [j * d + i for j in range(2, k - 3)] + [d + i]


class Skeleton:
    """Skelett eines Axle: Dreiecke und Grade. Der Grad eines Knotens ist die
    obere Grenze des Axle. Eine Speiche mit oberer Grenze bis 8 erhält ihre
    Fächer."""

    def __init__(self, d, low, upp):
        self.d, self.low, self.upp = d, low, upp
        tri = {}

        def add(u, v, w):
            tri[(u, v)] = w
            tri[(v, w)] = u
            tri[(w, u)] = v

        for i in range(1, d + 1):
            h = d if i == 1 else i - 1
            add(0, h, i)
            add(i, h, d + h)
            if upp[i] <= 8:
                path = fan_path(d, i, upp[i])
                for a, b in zip(path, path[1:]):
                    add(i, a, b)
        self.tri = tri
        self.deg = list(upp)
        self.deg[0] = d
        self.adjacent = {(u, v) for (u, v) in tri} | {(v, u) for (u, v) in tri}

    def step(self, x, y, j, g):
        """Nachbar von x, der im Uhrzeigersinn j Plätze nach y kommt, wenn x
        insgesamt g Nachbarn hat. Am Rand des Skeletts ist nur ein Bogen der
        Nachbarn bekannt, deshalb wird notfalls in der Gegenrichtung gezählt."""
        tri = self.tri
        w = y
        for _ in range(j):
            w = tri.get((x, w))
            if w is None:
                break
        else:
            return w
        w = y
        for _ in range(g - j):
            w = tri.get((w, x))
            if w is None:
                return None
        return w


# ---------------------------------------------------------------------
# Regeln und Outlets

def parse_bounds(code):
    lo, up = divmod(code, 10)
    if up == 9:
        up = INF
    if lo == 0:
        lo = up
    assert 5 <= lo <= 9 and lo <= up and up in (5, 6, 7, 8, INF), code
    return lo, up


def load_rules(path):
    """Liefert Einträge (nummer, gespiegelt, quelle, senke, weitere). `weitere`
    ist eine Liste (Index, low, upp)."""
    rules = []
    rows = [r for r in Path(path).read_text().split("\n")]
    i, last = 0, None
    while i < len(rows):
        r = rows[i].strip()
        i += 1
        if not r or r[0] in "#\\":
            continue
        tok = r.split()
        if tok[1][0] == "i":
            rules.append((int(tok[0]), True) + last)
            continue
        src, snk = parse_bounds(int(tok[1])), parse_bounds(int(tok[2]))
        more = rows[i].split()
        i += 1
        others = [(int(more[j]),) + parse_bounds(int(more[j + 1])) for j in range(0, len(more), 2)]
        last = (src, snk, others)
        rules.append((int(tok[0]), False) + last)
    return rules


def rule_outlet(d, rule, hub_is_sink):
    """Outlet einer Regel für die Nabe vom Grad d (Manuskript (2.2)).

    Die Regel wird in das Cartwheel gelegt: die Nabe ist Senke oder Quelle,
    der andere Endknoten ist die Speiche 1. Jeder weitere Regelknoten ist der
    dritte Knoten über einer Kante zweier schon gelegter Knoten. Fächerknoten
    gibt es erst, wenn die Regel den Grad ihrer Speiche festlegt."""
    number, mirrored, src, snk, others = rule
    hub, spoke = (snk, src) if hub_is_sink else (src, snk)
    if hub[0] > d or hub[1] < min(d, INF):
        return None
    upp = [INF] * (5 * d + 1)
    place = {0: 1, 1: 0} if hub_is_sink else {0: 0, 1: 1}
    conds = [(1, spoke[0], spoke[1])]
    if spoke[0] == spoke[1]:
        upp[1] = spoke[0]
    for z, lo, up in others:
        a, b = (TV[z], TU[z]) if mirrored else (TU[z], TV[z])
        p = Skeleton(d, None, upp).tri.get((place[a], place[b]))
        if p is None or p == 0:
            raise ValueError(f"Regel {number} passt nicht in das Cartwheel")
        place[z] = p
        conds.append((p, lo, up))
        if p <= d and lo == up:
            upp[p] = lo
    return (number if hub_is_sink else -number, 1 if hub_is_sink else -1, conds)


def make_outlets(d, rules):
    outs = []
    for rule in rules:
        for hub_is_sink in (True, False):
            t = rule_outlet(d, rule, hub_is_sink)
            if t is not None:
                outs.append(t)
    return outs


class Outlets:
    """Outlets des Grades d an jeder Speiche, als Felder für numpy."""

    def __init__(self, d, rules):
        self.d = d
        self.outs = make_outlets(d, rules)
        n = len(self.outs)
        width = max(len(t[2]) for t in self.outs)
        self.value = np.array([t[1] for t in self.outs], dtype=np.int64)
        # Auffüllen mit Bedingungen an die Nabe, die immer gelten.
        P = np.zeros((d + 1, n, width), dtype=np.int64)
        self.lo = np.zeros((n, width), dtype=np.int64)
        self.up = np.full((n, width), 99, dtype=np.int64)
        for t, (_, _, conds) in enumerate(self.outs):
            for c, (p, lo, up) in enumerate(conds):
                self.lo[t, c], self.up[t, c] = lo, up
                for x in range(1, d + 1):
                    P[x, t, c] = turn(p, x - 1, d)
        self.pos = P

    def table(self, xs):
        """Positionierte Outlets an den Speichen xs als ein Satz von Feldern."""
        pos = np.concatenate([self.pos[x] for x in xs])
        lo = np.concatenate([self.lo] * len(xs))
        up = np.concatenate([self.up] * len(xs))
        val = np.concatenate([self.value] * len(xs))
        return pos, lo, up, val


# ---------------------------------------------------------------------
# Konfigurationen

class Conf:
    __slots__ = ("name", "n", "r", "adj", "idx", "inner", "count", "root", "second", "edges")


def load_confs(path):
    """Liest die Konfigurationsdatei. Knoten 1..r bilden den Ring der freien
    Vervollständigung, r+1..n sind die Knoten der Konfiguration. Die
    Nachbarlisten stehen im Uhrzeigersinn."""
    confs = []
    rows = Path(path).read_text().split("\n")
    i = 0
    while i < len(rows):
        if not rows[i].strip():
            i += 1
            continue
        c = Conf()
        c.name = rows[i].strip()
        c.n, c.r = (int(x) for x in rows[i + 1].split()[:2])
        i += 3
        c.adj = {}
        for v in range(1, c.n + 1):
            tok = [int(x) for x in rows[i].split()]
            i += 1
            assert tok[0] == v and tok[1] == len(tok) - 2
            c.adj[v] = tok[2:]
        got = 0
        while got < c.n:
            got += len(rows[i].split())
            i += 1
        c.inner = list(range(c.r + 1, c.n + 1))
        c.idx = {v: {w: k for k, w in enumerate(c.adj[v])} for v in c.inner}
        c.count = [0] * 13
        for v in c.inner:
            c.count[len(c.adj[v])] += 1
        # Wurzelkante: ein Knoten mit grösstem Grad und sein Nachbar in der
        # Konfiguration mit grösstem Grad. Hohe Grade sind im Skelett selten.
        c.root = max(c.inner, key=lambda v: len(c.adj[v]))
        c.second = max((w for w in c.adj[c.root] if w > c.r), key=lambda v: len(c.adj[v]))
        c.edges = {(v, w) for v in c.inner for w in c.adj[v] if w > c.r}
        confs.append(c)
    return confs


class ConfIndex:
    def __init__(self, confs):
        self.confs = confs
        self.count = np.array([c.count[5:12] for c in confs], dtype=np.int64)
        self.da = np.array([len(c.adj[c.root]) for c in confs], dtype=np.int64)
        self.db = np.array([len(c.adj[c.second]) for c in confs], dtype=np.int64)


_index_cache = {}


def _index(confs):
    # Nur der Index der zuletzt benutzten Liste bleibt im Speicher. Sonst
    # wächst der Prozess mit jeder neu eingelesenen Liste um rund 35 MB, wenn
    # `check_script` im selben Prozess oft aufgerufen wird. Der Schlüssel
    # id(confs) ist eindeutig, weil der Eintrag die Liste am Leben hält.
    key = id(confs)
    if key not in _index_cache:
        _index_cache.clear()
        _index_cache[key] = ConfIndex(confs)
    return _index_cache[key]


def embed(c, sk, x0, y0, flipped):
    """Legt die Konfiguration c in das Skelett, Wurzel auf x0 und ihr Nachbar
    auf y0. Die Lage jedes weiteren Knotens folgt aus der Reihenfolge der
    Nachbarn um einen schon gelegten Knoten. Liefert die Abbildung oder None."""
    img = {c.root: x0, c.second: y0}
    used = {x0, y0}
    todo = [(c.root, c.second), (c.second, c.root)]
    deg = sk.deg
    while todo:
        a, b = todo.pop()
        x, y = img[a], img[b]
        nb = c.adj[a]
        g = len(nb)
        i0 = c.idx[a][b]
        for j in range(1, g):
            w = nb[(i0 - j) % g] if flipped else nb[(i0 + j) % g]
            if w <= c.r:
                continue
            z = sk.step(x, y, j, g)
            if z is None:
                return None
            if w in img:
                if img[w] != z:
                    return None
            else:
                if z in used or deg[z] != len(c.adj[w]):
                    return None
                img[w] = z
                used.add(z)
                todo.append((w, a))
    return img


def appears(c, sk, img, flipped):
    """Prüft ohne Rückgriff auf die Suche, dass img die Konfiguration c auf
    eine induzierte, gut liegende Teilkonfiguration des Skeletts abbildet."""
    d, low, upp, tri = sk.d, sk.low, sk.upp, sk.tri
    if set(img) != set(c.inner):
        return False
    pos = list(img.values())
    if len(set(pos)) != len(pos):
        return False
    for v, p in img.items():
        if not 0 <= p <= 5 * d or sk.deg[p] != len(c.adj[v]):
            return False
        if p > 2 * d:
            # Einen Fächerknoten gibt es nur über einer Speiche mit genau
            # bestimmtem Grad, der gross genug ist.
            j, i = (p - 1) // d, (p - 1) % d + 1
            if low[i] != upp[i] or low[i] < j + 4:
                return False
    covered = set()
    for u in c.inner:
        nb = c.adj[u]
        for k in range(len(nb)):
            v, w = nb[k], nb[(k + 1) % len(nb)]
            if v <= c.r or w <= c.r:
                continue
            # u, v, w ist ein Dreieck der Konfiguration im Uhrzeigersinn.
            key = (img[v], img[u]) if flipped else (img[u], img[v])
            if tri.get(key) != img[w]:
                return False
            covered.update(((u, v), (v, u), (u, w), (w, u)))
    if not c.edges <= covered:          # jede Kante liegt in einem Dreieck
        return False
    back = {p: v for v, p in img.items()}
    for (p, q) in sk.adjacent:          # induziert
        if p in back and q in back and (back[p], back[q]) not in c.edges:
            return False
    for i in range(1, d + 1):           # gute Lage
        before = 2 * d if i == 1 else d + i - 1
        if i not in back and before in back and d + i in back:
            return False
    return True


def find_config(d, low, upp, confs):
    """Sucht eine Konfiguration der Liste, die gut liegend im Skelett des Axle
    erscheint. Liefert (Index, Abbildung) oder None."""
    ix = _index(confs)
    sk = Skeleton(d, low, upp)
    deg = sk.deg
    have = np.zeros(7, dtype=np.int64)
    for p, g in enumerate(deg):
        if 5 <= g <= 11 and (p <= 2 * d or (low[(p - 1) % d + 1] == upp[(p - 1) % d + 1])):
            have[g - 5] += 1
    pairs = {}
    pair_ok = np.zeros((13, 13), dtype=bool)
    for (x, y) in sk.adjacent:
        if deg[x] <= 11 and deg[y] <= 11:
            pairs.setdefault((deg[x], deg[y]), []).append((x, y))
            pair_ok[deg[x], deg[y]] = True
    cand = np.nonzero(np.all(ix.count <= have, axis=1) & pair_ok[ix.da, ix.db])[0]
    for h in cand:
        c = confs[h]
        for x0, y0 in pairs[(int(ix.da[h]), int(ix.db[h]))]:
            for flipped in (False, True):
                img = embed(c, sk, x0, y0, flipped)
                if img is not None and appears(c, sk, img, flipped):
                    return int(h), img
    return None


class Reducer:
    """Reduzierbarkeit eines Axle nach Abschnitt 6 des Manuskripts."""

    def __init__(self, d, confs, cache_size=300000):
        self.d, self.confs = d, confs
        self.cache = {}
        self.cache_size = cache_size
        self.calls = 0
        self.tests = 0

    def reducible(self, low, upp):
        key = bytes(low) + bytes(upp)
        hit = self.cache.get(key)
        if hit is not None:
            return hit
        self.calls += 1
        stack = [(list(low), list(upp))]
        ok = True
        while stack:
            lo, up = stack.pop()
            self.tests += 1
            found = find_config(self.d, lo, up, self.confs)
            if found is None:
                ok = False
                break
            for p in found[1].values():
                if lo[p] < up[p]:
                    u2 = list(up)
                    u2[p] = up[p] - 1
                    stack.append((lo, u2))
        if len(self.cache) >= self.cache_size:
            self.cache.clear()
        self.cache[key] = ok
        return ok


# ---------------------------------------------------------------------
# Schranken (Abschnitt 3)

class Bounds:
    def __init__(self, d, rules, reducer):
        self.d = d
        self.out = Outlets(d, rules)
        self.red = reducer
        self.nodes = 0

    def status(self, low, upp, tab):
        pos, tlo, tup, _ = tab
        al, au = low[pos], upp[pos]
        enforced = np.all((tlo <= al) & (au <= tup), axis=1)
        permitted = np.all((tlo <= au) & (al <= tup), axis=1)
        return enforced, permitted

    def check(self, low, upp, x, y, v):
        """Prüft L_d(A, x, y) <= v mit dem Verfahren CheckBound."""
        tab = self.out.table([x] if x == y else [x, y])
        s = np.zeros(len(tab[3]), dtype=np.int8)
        return self._check(np.array(low), np.array(upp), tab, s, v, 0)

    def _check(self, low, upp, tab, s, v, p):
        self.nodes += 1
        pos, tlo, tup, val = tab
        enforced, permitted = self.status(low, upp, tab)
        # Schritt (1)
        free = s == 0
        s[free & enforced] = 1
        s[free & ~enforced & ~permitted] = -1
        # Schritt (2)
        f = int(val[s == 1].sum())
        a = int(val[(s == 0) & (val > 0)].sum())
        # Schritte (3) und (4)
        if a + f <= v:
            return True
        if f > v:
            return self.red.reducible([int(z) for z in low], [int(z) for z in upp])
        # Schritte (5) bis (10)
        for q in range(p, len(s)):
            if s[q] != 0 or val[q] <= 0:
                continue
            lo2, up2 = low.copy(), upp.copy()
            np.maximum.at(lo2, pos[q], tlo[q])
            np.minimum.at(up2, pos[q], np.minimum(tup[q], INF))
            lo2[0] = up2[0] = self.d
            if np.any(lo2 > up2):
                return False            # kann nicht eintreten, weil das Outlet zulässig ist
            rejected = np.nonzero(s[:q] == -1)[0]
            clash = False
            if len(rejected):
                al, au = lo2[pos[rejected]], up2[pos[rejected]]
                clash = bool(np.any(np.all((tlo[rejected] <= al) & (au <= tup[rejected]), axis=1)))
            if not clash:
                s2 = s.copy()
                s2[q] = 1
                if not self._check(lo2, up2, tab, s2, v, q + 1):
                    return False
            s[q] = -1
            a -= int(val[q])
            if a + f <= v:
                return True
        return False


def hubcap_cost(d, members):
    """Kosten eines Hubcap, oder None, wenn nicht jede Speiche genau zweimal
    überdeckt ist. Ein Glied (x, x, v) und ein Paar, dessen Speichen sonst
    nicht vorkommen, zählen doppelt (im Skript stehen sie nur einmal)."""
    cover = [0] * (d + 1)
    cost = 0
    for x, y, v in members:
        if not (1 <= x <= d and 1 <= y <= d):
            return None
        if x == y:
            cover[x] += 2
            cost += 2 * v
        else:
            cover[x] += 1
            cover[y] += 1
            cost += v
    for x, y, v in members:
        if x != y and cover[x] == 1 and cover[y] == 1:
            cover[x] = cover[y] = 2
            cost += v
    if any(cover[i] != 2 for i in range(1, d + 1)):
        return None
    return cost


# ---------------------------------------------------------------------
# Durchlauf durch das Skript

class Failure(Exception):
    pass


def walk(path, d_expected=None):
    """Liest das Skript und liefert je Begründungszeile ein Tupel
    (Zeilennummer, Art, Text, low, upp, Symmetrien). Prüft dabei den Aufbau:
    Stufen, Verträglichkeit der Bedingungen, Vollständigkeit."""
    with open(path) as f:
        first = f.readline().split()
        if len(first) != 2 or first[0] != "Degree":
            raise Failure("erste Zeile nennt den Grad nicht")
        d = int(first[1])
        if d_expected is not None and d != d_expected:
            raise Failure("falscher Grad")
        low = [5] * (5 * d + 1)
        upp = [INF] * (5 * d + 1)
        low[0] = upp[0] = d
        axles = [(low, upp)]
        conds = []              # Bedingungen auf dem Weg, eine je Stufe
        last = {}               # Stufe -> vorige Bedingung auf dieser Stufe
        syms = []               # (Zeile, Stufe, Bedingungen)
        lev = 0
        lineno = 1
        done = False
        for raw in f:
            lineno += 1
            tok = raw.split()
            if not tok:
                continue
            if done:
                raise Failure(f"Zeile {lineno}: Text nach dem Ende")
            if lev < 0:
                if tok[0].startswith("Q.E.D"):
                    done = True
                    continue
                raise Failure(f"Zeile {lineno}: Ende erwartet")
            if tok[0] != f"L{lev}":
                raise Failure(f"Zeile {lineno}: Stufe {lev} erwartet")
            low, upp = axles[lev]
            if tok[1] == "C":
                n, m = int(tok[2]), int(tok[3])
                if not (1 <= n <= 5 * d) or m not in (-8, -7, -6, -5, 6, 7, 8, 9):
                    raise Failure(f"Zeile {lineno}: keine Bedingung")
                if m > 0 and not low[n] < m <= upp[n]:
                    raise Failure(f"Zeile {lineno}: Bedingung nicht verträglich (C2)")
                if m < 0 and not low[n] <= -m < upp[n]:
                    raise Failure(f"Zeile {lineno}: Bedingung nicht verträglich (C1)")
                if n > 2 * d:
                    j, i = (n - 1) // d, (n - 1) % d + 1
                    if low[i] != upp[i] or low[i] < j + 4:
                        raise Failure(f"Zeile {lineno}: Bedingung nicht verträglich (C3)")
                yes = (list(low), list(upp))
                no = (list(low), list(upp))
                if m > 0:
                    yes[0][n] = m
                    no[1][n] = m - 1
                else:
                    yes[1][n] = -m
                    no[0][n] = 1 - m
                # Der Axle aus den Bedingungen des Wegs und der vorigen
                # Bedingung dieser Stufe ist ab hier erledigt. Er zählt nur,
                # wenn er keine Fächerbedingung enthält.
                if lev in last:
                    hist = conds[:lev] + [last[lev]]
                    if all(q <= 2 * d for q, _ in hist):
                        syms.append((lineno, lev, hist))
                last[lev] = (n, m)
                last.pop(lev + 1, None)
                del conds[lev:]
                conds.append((n, m))
                axles[lev] = no
                del axles[lev + 1:]
                axles.append(yes)
                lev += 1
                continue
            if tok[1] not in ("R", "H", "S"):
                raise Failure(f"Zeile {lineno}: unbekannte Anweisung")
            yield lineno, tok[1], raw, low, upp, list(syms), d
            while syms and syms[-1][1] >= lev:
                syms.pop()
            last.pop(lev, None)
            lev -= 1
        if not done:
            raise Failure("das Skript endet vor dem letzten Fall")


def sym_holds(d, low, upp, hist, k, eps):
    """Jedes mit (low, upp) verträgliche Cartwheel ist mit dem um k gedrehten
    und bei eps = 1 danach gespiegelten Axle aus hist verträglich."""
    for n, m in hist:
        q = turn(n, k, d)
        if eps:
            q = mirror(q, d)
        if m > 0 and low[q] < m:
            return False
        if m < 0 and upp[q] > -m:
            return False
    return True


def check_moves(d):
    """Drehung und Spiegelung bilden die Dreiecke aus Nabe, Speichen und Hüten
    auf solche Dreiecke ab. Das rechtfertigt die Prüfung der Symmetrie."""
    sk = Skeleton(d, None, [INF] * (5 * d + 1))
    for (u, v), w in sk.tri.items():
        a, b, c = turn(u, 1, d) if u else 0, turn(v, 1, d) if v else 0, turn(w, 1, d) if w else 0
        if sk.tri.get((a, b)) != c:
            return False
        a, b, c = mirror(u, d) if u else 0, mirror(v, d) if v else 0, mirror(w, d) if w else 0
        if sk.tri.get((b, a)) != c:
            return False
    return True


def verify(args):
    path, rules_path, confs_path, part, parts = args
    rules = load_rules(rules_path)
    confs = load_confs(confs_path)
    res = dict(R=0, H=0, S=0, failed=[], members=0)
    red = bounds = None
    t0 = time.time()
    count = 0
    try:
        for lineno, kind, raw, low, upp, syms, d in walk(path):
            count += 1
            if red is None:
                if not check_moves(d):
                    raise Failure("Drehung oder Spiegelung ist keine Symmetrie")
                red = Reducer(d, confs)
                bounds = Bounds(d, rules, red)
            if count % parts != part:
                continue
            res[kind] += 1
            ok = False
            if kind == "R":
                ok = red.reducible(low, upp)
            elif kind == "S":
                tok = raw.split()
                k, eps, level, ref = (int(x) for x in tok[2:6])
                hit = [s for s in syms if s[0] == ref and s[1] == level]
                ok = (len(hit) == 1 and 0 <= k < d and eps in (0, 1)
                      and sym_holds(d, low, upp, hit[0][2], k, eps))
            else:
                members = [(int(a), int(b), int(c)) for a, b, c in
                           re.findall(r"\((\d+),(\d+),(-?\d+)\)", raw)]
                cost = hubcap_cost(d, members)
                ok = cost is not None and 10 * (6 - d) + cost // 2 <= 0
                if ok:
                    for x, y, v in members:
                        res["members"] += 1
                        if not bounds.check(low, upp, x, y, v):
                            ok = False
                            break
            if not ok:
                res["failed"].append(lineno)
        res["structure_ok"] = True
    except Failure as e:
        res["structure_ok"] = False
        res["error"] = str(e)
    res["lines"] = count
    res["seconds"] = round(time.time() - t0, 1)
    if red is not None:
        res["reducibility_calls"] = red.calls
        res["skeleton_tests"] = red.tests
        res["checkbound_nodes"] = bounds.nodes
    return res


def check_script(path, rules=DEF_RULES, confs=DEF_CONFS, jobs=1):
    """Prüft ein Skript mit `jobs` Prozessen. Jeder Prozess liest das ganze
    Skript und prüft jede jobs-te Begründung."""
    tasks = [(str(path), str(rules), str(confs), i, jobs) for i in range(jobs)]
    if jobs == 1:
        parts = [verify(tasks[0])]
    else:
        with mp.Pool(jobs, maxtasksperchild=1) as pool:
            parts = pool.map(verify, tasks)
    tot = dict(R=0, H=0, S=0, members=0, failed=[], structure_ok=True, seconds=0.0,
               reducibility_calls=0, skeleton_tests=0, checkbound_nodes=0)
    for p in parts:
        for k in ("R", "H", "S", "members", "reducibility_calls", "skeleton_tests",
                  "checkbound_nodes"):
            tot[k] += p.get(k, 0)
        tot["failed"] += p["failed"]
        tot["structure_ok"] &= p["structure_ok"]
        tot["seconds"] = max(tot["seconds"], p["seconds"])
        if "error" in p:
            tot["error"] = p["error"]
    tot["dispositions"] = parts[0]["lines"]
    tot["failed"].sort()
    tot["confirmed"] = (tot["structure_ok"] and not tot["failed"]
                        and tot["R"] + tot["H"] + tot["S"] == tot["dispositions"])
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("script")
    ap.add_argument("--rules", default=str(DEF_RULES))
    ap.add_argument("--confs", default=str(DEF_CONFS))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--json")
    a = ap.parse_args()
    if a.jobs > 8:
        sys.exit("höchstens 8 Prozesse")
    res = check_script(a.script, a.rules, a.confs, a.jobs)
    print(json.dumps({k: (v if k != "failed" else v[:20]) for k, v in res.items()}, indent=1))
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))
    sys.exit(0 if res["confirmed"] else 1)


if __name__ == "__main__":
    main()
