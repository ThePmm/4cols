"""LP-Modell für Unvermeidbarkeit über Knotentypen der ersten Nachbarschaft.

Das Modell beschreibt eine Triangulierung der Sphäre mit Minimalgrad 5 durch
Häufigkeiten lokaler Typen. Ein Discharging-Beweis ist ein duales Zertifikat
dieses LP. Die Klasse `Model` baut die Gleichungen, löst das LP für eine Menge
verbotener Typen und prüft Regeln exakt mit Brüchen.

Gradklassen: 5, 6, ..., D-1 exakt und D für «D oder mehr». Knoten mit Grad
unter D heissen klein und tragen einen Typ (d; zyklische Folge der Klassen der
Nachbarn). Knoten mit Grad ab D heissen gross und werden nur über ihre
Kantenenden erfasst.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import itertools

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from configs import Core, d_reducible, edge_core, free_completion, ring_size


def bracelet(seq):
    """Kleinster Vertreter einer zyklischen Folge unter Drehung und Spiegelung."""
    seq = tuple(seq)
    n = len(seq)
    best = None
    for s in (seq, seq[::-1]):
        for r in range(n):
            t = s[r:] + s[:r]
            if best is None or t < best:
                best = t
    return best


def pair(c, e):
    return (c, e) if c <= e else (e, c)


class Model:
    def __init__(self, D=8):
        self.D = D
        self.classes = list(range(5, D + 1))
        self.small = list(range(5, D))
        # Für d >= D gilt 6 - d <= (6/D - 1) * d. Ein Kantenende eines grossen
        # Knotens trägt deshalb höchstens diese Ladung.
        self.big_coef = Fraction(6, D) - 1

        self.types = []
        for d in self.small:
            seen = set()
            for seq in itertools.product(self.classes, repeat=d):
                b = bracelet(seq)
                if b not in seen:
                    seen.add(b)
                    self.types.append((d, b))
        self.type_index = {t: i for i, t in enumerate(self.types)}
        self.pairs = [pair(c, e) for c in self.classes for e in self.classes if c <= e]
        self.ycols = [(b, ce) for b in self.classes for ce in self.pairs]
        self.y_index = {yc: len(self.types) + i for i, yc in enumerate(self.ycols)}
        self.ncols = len(self.types) + len(self.ycols)

        # Zeilen: Kantenkonsistenz (a < b, {c, e}) und Link-Konsistenz grosser Knoten (b < c).
        self.rows = []
        for a in self.classes:
            for b in self.classes:
                if a < b:
                    for ce in self.pairs:
                        self.rows.append(("edge", a, b, ce))
        for b in self.classes:
            for c in self.classes:
                if b < c:
                    self.rows.append(("link", b, c))
        self.row_index = {r: i for i, r in enumerate(self.rows)}

        # Spaltenweise ganzzahlige Einträge: col_entries[j] = {Zeile: Koeffizient}.
        self.col_entries = [dict() for _ in range(self.ncols)]
        for j, (d, seq) in enumerate(self.types):
            for i in range(d):
                b = seq[i]
                ce = pair(seq[i - 1], seq[(i + 1) % d])
                self._add_edge_entry(j, d, b, ce)
        for (b, ce), j in self.y_index.items():
            self._add_edge_entry(j, D, b, ce)
            # Link-Konsistenz: Inzidenzen (Nachbar der Klasse b, daneben Klasse c).
            for c in set(ce):
                if c == b:
                    continue
                mult = ce.count(c)
                lo, hi = (b, c) if b < c else (c, b)
                r = self.row_index[("link", lo, hi)]
                sign = 1 if b == lo else -1
                self.col_entries[j][r] = self.col_entries[j].get(r, 0) + sign * mult

        self.charge = [Fraction(6 - d) for d, _ in self.types] + [self.big_coef] * len(self.ycols)

        rr, cc, vv = [], [], []
        for j, ent in enumerate(self.col_entries):
            for r, v in ent.items():
                if v != 0:
                    rr.append(r)
                    cc.append(j)
                    vv.append(v)
        self.E = sp.csr_matrix((vv, (rr, cc)), shape=(len(self.rows), self.ncols), dtype=float)

    def _add_edge_entry(self, j, a, b, ce):
        """Trägt ein Kantenende (Klasse a sieht Nachbar der Klasse b, Seiten ce) ein."""
        if a == b:
            return
        lo, hi = (a, b) if a < b else (b, a)
        r = self.row_index[("edge", lo, hi, ce)]
        sign = 1 if a == lo else -1
        self.col_entries[j][r] = self.col_entries[j].get(r, 0) + sign

    # ------------------------------------------------------------------
    # LP
    # ------------------------------------------------------------------

    def solve(self, forbidden=(), objective=None, extra_zero=()):
        """Maximiert die Ladung (oder `objective`) unter Summe aller Variablen = 1.

        forbidden: Spaltenindizes, die auf null gesetzt werden.
        Rückgabe: (Optimum, Lösung als Array, Dualwerte der Konsistenzzeilen, lambda)."""
        c = np.array([float(x) for x in self.charge]) if objective is None else np.asarray(objective, float)
        A = sp.vstack([self.E, sp.csr_matrix(np.ones((1, self.ncols)))]).tocsr()
        b = np.zeros(len(self.rows) + 1)
        b[-1] = 1.0
        ub = np.full(self.ncols, np.inf)
        for j in forbidden:
            ub[j] = 0.0
        for j in extra_zero:
            ub[j] = 0.0
        res = linprog(-c, A_eq=A, b_eq=b, bounds=list(zip(np.zeros(self.ncols), ub)), method="highs-ds")
        if res.status != 0:
            raise RuntimeError(res.message)
        marg = -np.asarray(res.eqlin.marginals)
        return -res.fun, res.x, marg[:-1], marg[-1]

    def reduced_charge(self, mu, j):
        """Ladung der Spalte j nach Umverteilung gemäss mu (dict Zeile -> Fraction)."""
        return self.charge[j] - sum(Fraction(v) * mu.get(r, 0) for r, v in self.col_entries[j].items())

    def verify_rule(self, mu, forbidden):
        """Grösste Restladung über alle erlaubten Spalten, exakt."""
        fb = set(forbidden)
        worst, arg = None, None
        for j in range(self.ncols):
            if j in fb:
                continue
            rc = self.reduced_charge(mu, j)
            if worst is None or rc > worst:
                worst, arg = rc, j
        return worst, arg

    def sparse_dual(self, forbidden, lam=0.0):
        """Duale Lösung mit kleinster 1-Norm: mu mit Restladung <= lam auf allen
        erlaubten Spalten. Gibt None zurück, wenn keine existiert."""
        fb = set(forbidden)
        allowed = [j for j in range(self.ncols) if j not in fb]
        m = len(self.rows)
        Et = self.E.T.tocsr()[allowed]                 # (erlaubte Spalten) x Zeilen
        # Bedingung: charge_j - (E^T mu)_j <= lam  <=>  -(E^T)(mu+ - mu-) <= lam - charge_j
        A_ub = sp.hstack([-Et, Et]).tocsr()
        b_ub = np.array([lam - float(self.charge[j]) for j in allowed])
        res = linprog(np.ones(2 * m), A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * (2 * m), method="highs-ds")
        if res.status != 0:
            return None
        return res.x[:m] - res.x[m:]

    def exact_point(self, x, forbidden, max_den=10 ** 6):
        """Rationalisiert eine LP-Lösung und prüft Gleichungen und Verbote exakt.

        Rückgabe: (ok, exakte Ladung, exakter Vektor als dict Spalte -> Fraction)."""
        fb = set(forbidden)
        xe = {}
        for j, v in enumerate(x):
            if v > 1e-11:
                xe[j] = Fraction(float(v)).limit_denominator(max_den)
        if any(j in fb for j in xe):
            return False, None, xe
        rows = {}
        for j, v in xe.items():
            for r, coef in self.col_entries[j].items():
                rows[r] = rows.get(r, 0) + coef * v
        ok = all(v == 0 for v in rows.values())
        total = sum(xe.values())
        if total == 0:
            return False, None, xe
        charge = sum(self.charge[j] * v for j, v in xe.items()) / total
        return ok, charge, {j: v / total for j, v in xe.items()}

    def propagate_zero(self, forbidden):
        """Exakter Abschluss der erzwungenen Nullen.

        Haben alle noch freien Spalten einer Gleichung Koeffizienten desselben
        Vorzeichens, sind sie wegen z >= 0 alle null. Das wird bis zum Fixpunkt
        wiederholt. Rückgabe: Menge aller Spalten, die null sein müssen."""
        zero = set(forbidden)
        row_cols = {}
        for j, ent in enumerate(self.col_entries):
            for r, v in ent.items():
                if v != 0:
                    row_cols.setdefault(r, []).append((j, v))
        changed = True
        while changed:
            changed = False
            for r, cols in row_cols.items():
                free = [(j, v) for j, v in cols if j not in zero]
                if free and (all(v > 0 for _, v in free) or all(v < 0 for _, v in free)):
                    zero.update(j for j, _ in free)
                    changed = True
        return zero

    # ------------------------------------------------------------------
    # Echte Triangulierungen
    # ------------------------------------------------------------------

    def cls(self, d):
        return min(d, self.D)

    def stats(self, t):
        """Zählvektor einer echten Triangulierung (ganzzahlig, dict Spalte -> Anzahl)."""
        z = {}
        for v in range(t.n):
            d = t.deg(v)
            link = [self.cls(t.deg(u)) for u in t.link(v)]
            if d < self.D:
                j = self.type_index[(d, bracelet(link))]
                z[j] = z.get(j, 0) + 1
            else:
                for i in range(d):
                    j = self.y_index[(link[i], pair(link[i - 1], link[(i + 1) % d]))]
                    z[j] = z.get(j, 0) + 1
        return z

    def check_point(self, z):
        """Prüft alle Gleichungen exakt. Rückgabe: (Gleichungen erfüllt, Modell-Ladung)."""
        rows = {}
        for j, v in z.items():
            for r, coef in self.col_entries[j].items():
                rows[r] = rows.get(r, 0) + coef * v
        ok = all(v == 0 for v in rows.values())
        charge = sum(self.charge[j] * v for j, v in z.items())
        return ok, charge

    # ------------------------------------------------------------------
    # Verbotene Mengen
    # ------------------------------------------------------------------

    def describe(self, j):
        if j < len(self.types):
            d, seq = self.types[j]
            return {"kind": "type", "d": d, "seq": list(seq)}
        b, ce = self.ycols[j - len(self.types)]
        return {"kind": "y", "b": b, "sides": list(ce)}

    def label(self, j):
        def c(x):
            return f"{x}+" if x == self.D else str(x)
        if j < len(self.types):
            d, seq = self.types[j]
            return f"({d}; {','.join(c(x) for x in seq)})"
        b, ce = self.ycols[j - len(self.types)]
        return f"y({c(b)} | {c(ce[0])},{c(ce[1])})"

    def wernicke(self, full=False):
        """Typen mit einer Kante 5-5 oder 5-6. full=False: nur Kanten an der Nabe.
        full=True: auch Kanten zwischen aufeinanderfolgenden Nachbarn."""
        bad = {(5, 5), (5, 6)}
        out = set()
        for j, (d, seq) in enumerate(self.types):
            hub = any(pair(d, s) in bad for s in seq)
            rim = any(pair(seq[i], seq[(i + 1) % d]) in bad for i in range(d))
            if hub or (full and rim):
                out.add(j)
        return out

    def wernicke_y(self):
        """y-Muster, die eine Kante 5-5 oder 5-6 zwischen Nachbar und Seitenknoten zeigen."""
        bad = {(5, 5), (5, 6)}
        return {j for (b, ce), j in self.y_index.items() if any(pair(b, s) in bad for s in ce)}

    def franklin(self, full=False):
        """Typen, die einen 5-Knoten mit mindestens zwei Nachbarn vom Grad <= 6 zeigen.

        full=False: nur die Nabe. full=True: auch ein Nachbar der Klasse 5, dessen
        sichtbare Nachbarn (Nabe und die beiden Link-Nachbarn) zwei Grade <= 6 tragen."""
        out = set()
        for j, (d, seq) in enumerate(self.types):
            hub = d == 5 and sum(1 for s in seq if s <= 6) >= 2
            rim = False
            if full:
                for i in range(d):
                    if seq[i] == 5:
                        vis = [d, seq[i - 1], seq[(i + 1) % d]]
                        if sum(1 for s in vis if s <= 6) >= 2:
                            rim = True
            if hub or rim:
                out.add(j)
        return out

    def franklin_y(self):
        return {j for (b, ce), j in self.y_index.items() if b == 5 and all(s <= 6 for s in ce)}


# ---------------------------------------------------------------------------
# Reduzierbare Fächer
# ---------------------------------------------------------------------------

def fan_core(s):
    """Nabe 0 mit s aufeinanderfolgenden Nachbarn 1..s (s >= 1)."""
    if s == 1:
        return edge_core()
    walk = [0] + list(range(1, s + 1))
    tris = [(0, j, j + 1) for j in range(1, s)]
    adj = {0: set(range(1, s + 1))}
    for j in range(1, s + 1):
        adj[j] = {0}
        if j > 1:
            adj[j].add(j - 1)
        if j < s:
            adj[j].add(j + 1)
    return Core(s + 1, walk, tris, adj, f"Fächer {s}")


def wheel_core(d):
    """Volles Rad: Nabe 0 als innerer Knoten, Nachbarn 1..d."""
    walk = list(range(1, d + 1))
    tris = [(0, j, j % d + 1) for j in range(1, d + 1)]
    adj = {0: set(range(1, d + 1))}
    for j in range(1, d + 1):
        adj[j] = {0, (j - 2) % d + 1, j % d + 1}
    return Core(d + 1, walk, tris, adj, f"Rad {d}")


def fan_key(d, sub, wheel):
    """Kanonischer Schlüssel eines Fächers (Nabe d, Nachbargrade sub)."""
    sub = tuple(sub)
    if wheel:
        return (d, bracelet(sub), True)
    return (d, min(sub, sub[::-1]), False)


def fan_ring_size(key):
    d, sub, wheel = key
    core = wheel_core(d) if wheel else fan_core(len(sub))
    return ring_size(core, (d,) + tuple(sub))


def fan_reducible(key):
    """D-Reduzierbarkeit eines Fächers. Rückgabe: (key, Ringgrösse, reduzierbar)."""
    d, sub, wheel = key
    core = wheel_core(d) if wheel else fan_core(len(sub))
    comp = free_completion(core, (d,) + tuple(sub))
    if comp is None:
        return key, None, False
    ok, _ = d_reducible(comp)
    return key, comp.k, ok


def fans_of_type(model, d, seq):
    """Alle Fächer eines Typs, deren Nachbarn exakte Grade tragen."""
    keys = set()
    exact = [s < model.D for s in seq]
    if all(exact):
        keys.add(fan_key(d, seq, True))
    for s in range(1, d):
        for i in range(d):
            idx = [(i + t) % d for t in range(s)]
            if all(exact[x] for x in idx):
                keys.add(fan_key(d, [seq[x] for x in idx], False))
    return keys
