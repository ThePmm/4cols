"""V12: LP der Stufe 1.5 über orientierte Knotentypen und Paarmuster.

Gegenüber V5 kennt das Modell die Orientierung und die volle Typinformation
beider Enden jeder Kante zwischen zwei kleinen Knoten.

- Gradklassen 5, 6, 7 und 8 (für «8 oder mehr»).
- Ein Typ ist (d; s_0, ..., s_{d-1}): Grad und Klassen der Nachbarn gegen den
  Uhrzeigersinn, bis auf Drehung. Spiegelbilder sind verschiedene Typen.
- Ein Zustand ist ein Typ mit einer Position (bis auf die Drehsymmetrie des Typs).
- Ein Paarmuster ist ein ungeordnetes Paar verträglicher Zustände. Die Variable
  w{h, h'} zählt die Pfeile u -> v, bei denen u im Zustand h auf v zeigt und v im
  Zustand h' auf u.

Verträglichkeit: Im Dreieck (u, v, w) gegen den Uhrzeigersinn folgt um u der
Knoten w auf v, und um v folgt u auf w. Steht v an Position i von u und u an
Position j von v, dann gilt seq_v[j-1] = seq_u[i+1] und seq_v[j+1] = seq_u[i-1].
"""
from __future__ import annotations

from fractions import Fraction
import itertools

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

CLASSES = (5, 6, 7, 8)
BIG = 8
SMALL = (5, 6, 7)
NCORE_MAX = 12          # u, v und höchstens zehn weitere Nachbarn


def necklace(seq):
    """Kleinster Vertreter einer zyklischen Folge unter Drehung."""
    seq = tuple(seq)
    return min(seq[r:] + seq[:r] for r in range(len(seq)))


def period(seq):
    d = len(seq)
    for p in range(1, d + 1):
        if d % p == 0 and seq[p:] + seq[:p] == seq:
            return p
    return d


def cls_of(deg):
    return min(deg, BIG)


class Model:
    def __init__(self):
        self.types = []
        for d in SMALL:
            seen = set()
            for seq in itertools.product(CLASSES, repeat=d):
                nk = necklace(seq)
                if nk not in seen:
                    seen.add(nk)
                    self.types.append((d, nk))
        self.type_index = {t: i for i, t in enumerate(self.types)}
        self.nT = len(self.types)
        self.t_deg = np.array([d for d, _ in self.types])

        # Zustände (Typ, Position modulo Periode).
        self.states = []
        self.state_index = {}
        self.t_period = []
        for ti, (d, seq) in enumerate(self.types):
            p = period(seq)
            self.t_period.append(p)
            for i in range(p):
                self.state_index[(ti, i)] = len(self.states)
                self.states.append((ti, i))
        self.nS = len(self.states)
        self.s_type = np.array([ti for ti, _ in self.states])
        self.s_mult = np.array([self.types[ti][0] // self.t_period[ti] for ti, _ in self.states])
        self.s_nb = np.array([self.types[ti][1][i] for ti, i in self.states])
        # Folge des Typs, gedreht auf die Position des Zustands, mit Nullen aufgefüllt.
        self.s_rot = np.zeros((self.nS, 7), dtype=np.int8)
        for h, (ti, i) in enumerate(self.states):
            d, seq = self.types[ti]
            self.s_rot[h, :d] = seq[i:] + seq[:i]

        # Paarmuster.
        tri = {}
        for h, (ti, j) in enumerate(self.states):
            d, seq = self.types[ti]
            tri.setdefault((d, seq[j - 1], seq[j], seq[(j + 1) % d]), []).append(h)
        a, b = [], []
        for h, (ti, i) in enumerate(self.states):
            d, seq = self.types[ti]
            nb = seq[i]
            if nb == BIG:
                continue
            for h2 in tri.get((nb, seq[(i + 1) % d], d, seq[i - 1]), ()):
                if h2 >= h:
                    a.append(h)
                    b.append(h2)
        self.p_a = np.array(a)
        self.p_b = np.array(b)
        self.nP = len(a)

        # y-Spalten grosser Knoten: y(b | p, q) zählt die Positionen j im Link eines
        # grossen Knotens mit Klasse b an Position j, p an j-1 und q an j+1.
        self.ycols = [(b_, p_, q_) for b_ in CLASSES for p_ in CLASSES for q_ in CLASSES]
        self.y_index = {yc: i for i, yc in enumerate(self.ycols)}
        self.nY = len(self.ycols)

        self.charge_x = np.array([6 - d for d, _ in self.types], dtype=float)
        self.charge_y = -0.25

    # Spaltenlayout: x (nT), y (nY), w (nP).
    def col_x(self, ti):
        return ti

    def col_y(self, yi):
        return self.nT + yi

    def col_w(self, pi):
        return self.nT + self.nY + pi

    def pattern_vectors(self):
        """Klassenvektor jedes Paarmusters in der Orientierung p_a -> p_b.

        Spalten: [d_u, d_v, U_1..U_{d_u-1}, V_2..V_{d_v-2}], mit Nullen aufgefüllt.
        U_k ist der k-te Nachbar von u nach v gegen den Uhrzeigersinn, V_k
        entsprechend um v nach u."""
        vec = np.zeros((self.nP, NCORE_MAX), dtype=np.int8)
        du = self.t_deg[self.s_type[self.p_a]]
        dv = self.t_deg[self.s_type[self.p_b]]
        vec[:, 0] = du
        vec[:, 1] = dv
        ra = self.s_rot[self.p_a]
        rb = self.s_rot[self.p_b]
        for d1 in SMALL:
            for d2 in SMALL:
                m = (du == d1) & (dv == d2)
                if not m.any():
                    continue
                vec[m, 2:2 + d1 - 1] = ra[m, 1:d1]
                vec[m, 2 + d1 - 1:2 + d1 - 1 + d2 - 3] = rb[m, 2:d2 - 1]
        return vec

    def build(self, allowed_types, allowed_pairs):
        """Baut das LP für die erlaubten Typen und Paarmuster (bool-Arrays).

        Rückgabe: dict mit A_eq, b_eq, c, Spaltenzuordnung."""
        tcols = np.flatnonzero(allowed_types)
        pcols = np.flatnonzero(allowed_pairs)
        t_new = -np.ones(self.nT, dtype=np.int64)
        t_new[tcols] = np.arange(len(tcols))
        nx, ny, nw = len(tcols), self.nY, len(pcols)
        rows, cols, vals = [], [], []

        # Zustandszeilen: Summe der Paarmuster am Zustand = Vielfachheit * x.
        srow = -np.ones(self.nS, dtype=np.int64)
        act = np.flatnonzero(allowed_types[self.s_type] & (self.s_nb != BIG))
        srow[act] = np.arange(len(act))
        n_rows = len(act)
        rows.append(srow[act]); cols.append(t_new[self.s_type[act]]); vals.append(-self.s_mult[act].astype(float))
        pa, pb = self.p_a[pcols], self.p_b[pcols]
        wcol = nx + ny + np.arange(nw)
        assert (srow[pa] >= 0).all() and (srow[pb] >= 0).all(), "Paarmuster eines verbotenen Typs"
        rows.append(srow[pa]); cols.append(wcol); vals.append(np.ones(nw))
        neq = pa != pb
        rows.append(srow[pb[neq]]); cols.append(wcol[neq]); vals.append(np.ones(int(neq.sum())))

        # Kanten kleiner Knoten zu grossen Knoten.
        r, c, v = [], [], []
        big_row = {}
        for ti in tcols:
            d, seq = self.types[ti]
            for i in range(d):
                if seq[i] == BIG:
                    key = (d, seq[(i + 1) % d], seq[i - 1])
                    if key not in big_row:
                        big_row[key] = n_rows + len(big_row)
                    r.append(big_row[key]); c.append(t_new[ti]); v.append(1.0)
        for b_ in SMALL:
            for p_ in CLASSES:
                for q_ in CLASSES:
                    key = (b_, p_, q_)
                    if key not in big_row:
                        big_row[key] = n_rows + len(big_row)
                    r.append(big_row[key]); c.append(nx + self.y_index[key]); v.append(-1.0)
        n_rows += len(big_row)
        # Link-Konsistenz grosser Knoten: Paare (b an j, c an j+1) von beiden Seiten gezählt.
        for b_ in CLASSES:
            for c_ in CLASSES:
                row = n_rows
                n_rows += 1
                for o in CLASSES:
                    r.append(row); c.append(nx + self.y_index[(b_, o, c_)]); v.append(1.0)
                    r.append(row); c.append(nx + self.y_index[(c_, b_, o)]); v.append(-1.0)
        # Normierung.
        norm_row = n_rows
        n_rows += 1
        r += [norm_row] * (nx + ny)
        c += list(range(nx + ny))
        v += [1.0] * (nx + ny)
        rows.append(np.array(r)); cols.append(np.array(c)); vals.append(np.array(v))

        A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(n_rows, nx + ny + nw)).tocsr()
        A.sum_duplicates()
        b = np.zeros(n_rows)
        b[norm_row] = 1.0
        obj = np.zeros(nx + ny + nw)
        obj[:nx] = self.charge_x[tcols]
        obj[nx:nx + ny] = self.charge_y
        return {"A": A, "b": b, "c": obj, "tcols": tcols, "pcols": pcols, "nx": nx, "ny": ny, "nw": nw,
                "norm_row": norm_row}

    def propagate(self, allowed_types, allowed_pairs):
        """Entfernt Typen, die an einer Position keinen erlaubten Partner haben, und
        die Paarmuster verbotener Typen, bis nichts mehr folgt."""
        at = allowed_types.copy()
        ap = allowed_pairs.copy()
        need = self.s_nb != BIG
        while True:
            ap &= at[self.s_type[self.p_a]] & at[self.s_type[self.p_b]]
            cnt = np.zeros(self.nS, dtype=np.int64)
            np.add.at(cnt, self.p_a[ap], 1)
            np.add.at(cnt, self.p_b[ap], 1)
            dead_states = need & (cnt == 0) & at[self.s_type]
            if not dead_states.any():
                return at, ap
            at[np.unique(self.s_type[dead_states])] = False

    def solve(self, allowed_types, allowed_pairs, method="highs"):
        lp = self.build(allowed_types, allowed_pairs)
        res = linprog(-lp["c"], A_eq=lp["A"], b_eq=lp["b"], bounds=(0, None), method=method)
        if res.status != 0:
            raise RuntimeError(res.message)
        x = np.zeros(self.nT)
        x[lp["tcols"]] = res.x[:lp["nx"]]
        y = res.x[lp["nx"]:lp["nx"] + lp["ny"]]
        w = np.zeros(self.nP)
        w[lp["pcols"]] = res.x[lp["nx"] + lp["ny"]:]
        return {"opt": -res.fun, "x": x, "y": y, "w": w, "lp": lp, "dual": -np.asarray(res.eqlin.marginals)}

    def type_label(self, ti):
        d, seq = self.types[ti]
        return f"({d}; {','.join('8+' if s == BIG else str(s) for s in seq)})"


def exact_dual_bound(lp, dual, max_den=10 ** 4):
    """Obere Schranke für das Optimum aus rationalisierten Dualwerten.

    Für max c z mit A z = b, z >= 0 und beliebiges mu gilt
    Optimum <= mu·b + Summe über Spalten max(0, c_j - (A^T mu)_j) * Schranke(z_j).
    Wegen der Normierung ist jede Variable x und y höchstens 1. Jedes w ist durch
    seine Zustandszeile beschränkt: w <= Vielfachheit * x <= 7. Die Funktion gibt
    mu·b und die grösste verbleibende Restladung zurück. Ist die Restladung
    höchstens 0, ist mu·b eine exakte obere Schranke."""
    A = lp["A"].tocsc()
    mu = [Fraction(float(v)).limit_denominator(max_den) for v in dual]
    bound = mu[lp["norm_row"]]
    worst = None
    indptr, indices, data = A.indptr, A.indices, A.data
    for j in range(A.shape[1]):
        s = Fraction(0)
        for t in range(indptr[j], indptr[j + 1]):
            m = mu[indices[t]]
            if m:
                s += m * int(round(data[t]))
        rc = Fraction(float(lp["c"][j])).limit_denominator(4) - s
        if worst is None or rc > worst:
            worst = rc
    return bound, worst
