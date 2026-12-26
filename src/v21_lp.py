"""V21: Regelgewichte gemeinsam mit einem linearen Programm bestimmen.

V20 wählt Regeln einzeln aus, und die Regeln überlasten zusammen dieselben
Senken. V21 bestimmt alle Gewichte zugleich. Jeder bekannte Fall C ist ein
vollständig bestimmtes Cartwheel ohne reduzierbare Konfiguration mit Ring bis
14. Er liefert die Ungleichung

    c(C) + Summe_r x_r (ein_r(C) - aus_r(C)) <= 0

mit der Endladung c(C) nach L_42 und dem Gewicht x_r >= 0 der neuen Regel r.
Neue Regelmuster entstehen aus den Dualwerten y: Ein Muster hilft, wenn es bei
Fällen mit grossem y öfter an der Quelle als an der Senke passt.

Für jeden Fall, jede Speiche und jede Orientierung hält `EdgeTable` die Grade
der Regelknoten v_0 bis v_28, einmal mit der Nabe als Quelle und einmal als
Senke. Ein Muster ist ein Kasten aus Gradintervallen auf diesen 29 Spalten.
"""
from __future__ import annotations

import functools

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from discharge import v17_base as B
from discharge import v19_rules as R

NZ = 29


def edge_vector(d, low, upp, x, mirrored, hub_is_source):
    """Grade der Regelknoten an der Kante zwischen Nabe und Speiche x. Der Wert
    9 steht für 9 und mehr, 0 für einen Knoten ohne Lage im Skelett."""
    X, Y = (B.V, B.U) if mirrored else (B.U, B.V)
    tri = B.base_tri(d)
    for i in range(1, d + 1):
        if low[i] == upp[i] and upp[i] < 9:
            B.add_fan(tri, d, i, upp[i])
    phi = {0: 0, 1: x} if hub_is_source else {0: x, 1: 0}
    out = np.zeros(NZ, dtype=np.int8)
    for z in range(NZ):
        if z >= 2:
            u, v = phi.get(X[z]), phi.get(Y[z])
            if u is None or v is None:
                continue
            p = tri[u][v]
            if p is None or p < 0:
                continue
            phi[z] = p
        p = phi[z]
        out[z] = min(d, 9) if p == 0 else min(int(low[p]), 9)
    return out


class EdgeTable:
    """Alle Fälle in Kantensicht. Die Zeilen wachsen mit `add`."""

    def __init__(self):
        self.rows = []          # (Grad, low, upp, Endladung nach L_42)
        self.seen = set()
        self.vec = []           # je Eintrag ein Vektor mit 29 Graden
        self.row = []           # Zeile des Eintrags
        self.sign = []          # -1 Nabe ist Quelle, +1 Nabe ist Senke
        self._n = -1

    @staticmethod
    def key(d, low):
        """Kleinste Drehung des Fahrzeugs als Schlüssel."""
        layers = np.array(low[1:5 * d + 1]).reshape(5, d)
        return (d,) + min(tuple(np.roll(layers, -k, axis=1).ravel()) for k in range(d))

    def add(self, d, low, upp, c0):
        key = self.key(d, low)
        if key in self.seen:
            return False
        self.seen.add(key)
        i = len(self.rows)
        self.rows.append((d, tuple(int(v) for v in low), tuple(int(v) for v in upp), int(c0)))
        for x in range(1, d + 1):
            for m in (False, True):
                for src in (True, False):
                    self.vec.append(edge_vector(d, low, upp, x, m, src))
                    self.row.append(i)
                    self.sign.append(-1 if src else 1)
        return True

    def arrays(self):
        """Hängt neue Einträge an die Felder an. E liegt spaltenweise im Speicher,
        weil jede Bedingung eine Spalte liest."""
        if self.vec:
            E = np.array(self.vec, dtype=np.int8).T
            I = np.array(self.row, dtype=np.int32)
            S = np.array(self.sign, dtype=np.int8)
            if self._n < 0:
                self.F, self.I, self.S = np.ascontiguousarray(E), I, S
            else:
                self.F = np.concatenate([self.F, E], axis=1)
                self.I, self.S = np.concatenate([self.I, I]), np.concatenate([self.S, S])
            self._n = self.F.shape[1]
            self.vec, self.row, self.sign = [], [], []
            self.c0 = np.array([r[3] for r in self.rows], dtype=float)
        return self.F, self.I, self.S

    def column(self, ent, first=0):
        """Wirkung der Regel samt Spiegelbild (ein minus aus) auf die Zeilen ab
        `first` als dünn besetzte Spalte."""
        F, I, S = self.arrays()
        lo_e = int(np.searchsorted(I, first)) if first else 0
        # Die Bedingungen werden nacheinander auf die verbliebenen Einträge angewandt.
        idx = None
        for z, lo, up in sorted(ent, key=lambda e: e[2] - e[1]):
            col = F[z, lo_e:] if idx is None else F[z, idx]
            ok = (col >= max(lo, 5)) & (col <= min(up, 9))
            idx = np.flatnonzero(ok) + lo_e if idx is None else idx[ok]
        n = len(self.rows) - first
        vals = np.bincount(I[idx] - first, weights=S[idx], minlength=n)
        # Eine symmetrische Regel hat keinen gespiegelten Eintrag und zählt nur einmal.
        return sp.csc_matrix((vals / 2 if symmetric(ent) else vals).reshape(-1, 1))


def norm(ent):
    """Eintrag ohne leere Bedingungen, soweit keine andere Bedingung daran hängt."""
    ent = [tuple(int(v) for v in e) for e in ent]
    while True:
        need = {q for z, _, _ in ent for q in (B.U[z], B.V[z]) if z >= 2}
        keep = [e for e in ent if e[0] < 2 or e[1] > 5 or e[2] < B.INF or e[0] in need]
        if len(keep) == len(ent):
            return tuple(ent)
        ent = keep


@functools.lru_cache(maxsize=None)
def symmetric(ent):
    return R.is_symmetric(ent)


def mirror(ent):
    """Schlüssel, der eine Regel und ihr Spiegelbild gleichsetzt."""
    out = []
    d = ent[0][1]
    for m in (False, True):
        t = B.make_outlet(d, -1, m, ent)
        out.append(tuple(sorted(zip(map(int, t.pos), map(int, t.low), map(int, t.upp)))))
    return (ent[0], ent[1], min(out))


@functools.lru_cache(maxsize=None)
def valid(ent):
    """Die Regel hat an Quelle und Senke in jedem zulässigen Grad eine Lage im
    Cartwheel, und Fächer hängen an Speichen mit bestimmtem Grad (T4)."""
    # Ein Outlet fasst im Kern und in discharge.c höchstens 25 Bedingungen.
    if len(ent) > 25:
        return False
    try:
        for d in range(5, 13):
            for sgn, (lo, up) in ((-1, ent[0][1:]), (1, ent[1][1:])):
                if not lo <= d <= up:
                    continue
                for m in (False, True):
                    t = B.make_outlet(d, sgn, m, ent)
                    exact = {int(p): lo2 for p, lo2, up2 in zip(t.pos, t.low, t.upp) if lo2 == up2}
                    for p in t.pos:
                        if p > 2 * d and exact.get((p - 1) % d + 1, 0) < (p - 1) // d + 4:
                            return False
    except (ValueError, KeyError, IndexError, TypeError):
        return False
    return True


def solve(A, c0, cost, eps=1e-3, margin=0.0):
    """Minimiert die Summe der Verstösse plus eps mal Kosten. Liefert
    (Summe der Verstösse, x, y)."""
    m, n = A.shape
    G = A + margin * abs(A) if margin else A
    M = sp.hstack([G, -sp.identity(m, format="csr")], format="csr")
    c = np.concatenate([eps * np.asarray(cost, dtype=float), np.ones(m)])
    res = linprog(c, A_ub=M, b_ub=-c0, bounds=[(0, None)] * (n + m), method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return float(res.x[n:].sum()), res.x[:n], -res.ineqlin.marginals


def price(T, y, rng, seeds=60, sink_min=7, cost=0.0, greedy_zero=False):
    """Sucht Muster mit positivem Dualgewinn Summe y (aus - ein). Startet mit dem
    genauen Muster an einer Kante eines Falls mit y > 0 und weitet Intervalle,
    solange der Gewinn steigt."""
    F, I, S = T.arrays()
    w = -y[I] * S                       # Gewinn je Eintrag: Quelle zählt plus, Senke minus
    act = np.flatnonzero(np.abs(w) > 1e-9)
    Ea, wa = F[:, act].T, w[act]
    src = np.flatnonzero((wa > 0) & (Ea[:, 1] >= sink_min))
    if not len(src):
        return []
    prob = wa[src] / wa[src].sum()
    out = {}
    for s in rng.choice(src, size=min(seeds, len(src)), replace=False, p=prob):
        base = Ea[s]
        ent = [(z, int(base[z]), int(base[z]) if base[z] < 9 else B.INF) for z in range(NZ) if base[z]]
        # Knoten, die in der Sicht der Senke keine Lage haben, fallen weg.
        while not valid(tuple(ent)):
            for k in range(len(ent) - 1, 1, -1):
                trial = tuple(ent[:k] + ent[k + 1:])
                if valid(trial):
                    break
            else:
                k = len(ent) - 1
            ent = ent[:k] + ent[k + 1:]
        box = {z: [lo, min(up, 9)] for z, lo, up in ent}
        zs = list(box)
        viol = np.stack([(Ea[:, z] < box[z][0]) | (Ea[:, z] > box[z][1]) for z in zs], axis=1)
        gain = float(wa[~viol.any(axis=1)].sum())
        while True:
            one = viol.sum(axis=1) == 1
            best, arg = (1e-9 if not greedy_zero else -1e-12), None
            for k, z in enumerate(zs):
                if z == 0:
                    continue            # die Quelle behält ihren genauen Grad
                rows = one & viol[:, k]
                vals, ww = Ea[rows, z], wa[rows]
                lo, up = box[z]
                for lo2, up2 in ((lo - 1, up), (lo, up + 1), (5, up), (lo, 9), (5, 9)):
                    if z == 1:
                        lo2 = max(lo2, sink_min)
                    if lo2 < 5 or up2 > 9 or (lo2, up2) == (lo, up):
                        continue
                    g = float(ww[(vals >= lo2) & (vals <= up2)].sum())
                    if g > best:
                        trial = tuple((q, lo2 if q == z else box[q][0],
                                       B.INF if (up2 if q == z else box[q][1]) == 9 else (up2 if q == z else box[q][1]))
                                      for q in zs)
                        if valid(trial):
                            best, arg = g, (k, z, lo2, up2)
            if arg is None:
                break
            k, z, lo2, up2 = arg
            box[z] = [lo2, up2]
            viol[:, k] = (Ea[:, z] < lo2) | (Ea[:, z] > up2)
            gain += max(best, 0.0)
        ent = norm([(z, box[z][0], B.INF if box[z][1] == 9 else box[z][1]) for z in zs])
        if gain > cost and valid(ent):
            out[mirror(ent)] = (gain, ent)
    return sorted(out.values(), key=lambda t: -t[0])
