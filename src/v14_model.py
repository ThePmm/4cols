"""V14: LP der Stufe 1.5 mit getypten grossen Naben.

Das Modell aus V12 (orientierte Typen kleiner Knoten über dem Alphabet
{5, 6, 7, B} und Paarmuster) bleibt unverändert. Neu sind Typen für Naben mit
exaktem Grad 8, 9, 10 oder 11: die zyklische Folge der Nachbarklassen über
{5, 6, 7, B} bis auf Drehung. B steht für Grad 8 oder mehr. Knoten vom Grad 12
oder mehr bleiben ungetypt und werden über die Variablen y erfasst.

Gleichungen zwischen kleinen und grossen Knoten (Herleitung wie in V12): Steht
der grosse Knoten v an Position i des kleinen Knotens u und u an Position j von
v, dann gilt link_v[j-1] = seq_u[i+1] und link_v[j+1] = seq_u[i-1]. Für jede
Klasse a in {5, 6, 7} und jedes geordnete Seitenpaar (p, q) ist deshalb

    Summe über kleine Typen vom Grad a: x * #{i: seq[i] = B, seq[i+1] = p, seq[i-1] = q}
  = Summe über getypte grosse Naben:    x * #{j: seq[j] = a, seq[j-1] = p, seq[j+1] = q}
  + y(a | p, q).

Für eine Kante zwischen zwei grossen Knoten v und v' sieht v die Seiten (p, q)
und v' die Seiten (q, p). Die Anzahl M(p, q) der Pfeile gross -> gross mit
Seiten (p, q), gezählt über getypte Naben und y, erfüllt deshalb M(p, q) = M(q, p).

Normierung: Summe der kleinen x + Summe über getypte Naben von D * x + Y = 1.
Ein grosser Knoten zählt also mit seinem Grad, genau wie seine Kantenenden in
V5 und V12 über Y gezählt wurden. Dadurch sind die Optima mit V12 vergleichbar:
Jede Lösung dieses Modells ergibt eine Lösung des Modells aus V12 mit gleicher
Normierung und mindestens gleicher Ladung.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from v12_model import BIG, CLASSES, SMALL, Model

BIG_DEGREES = (8, 9, 10, 11)
UNTYPED_FROM = 12       # ab diesem Grad bleibt ein Knoten ungetypt


def necklaces(D):
    """Alle zyklischen Wörter der Länge D über vier Klassen bis auf Drehung.

    Rückgabe: (reps, words). reps sind die kleinsten Drehungen als Zahlen zur
    Basis 4 (Ziffer i = Klasse an Position i minus 5), words die Klassen selbst."""
    n = 4 ** D
    v = np.arange(n, dtype=np.int64)
    mn = v.copy()
    cur = v.copy()
    top = 4 ** (D - 1)
    for _ in range(D - 1):
        cur = cur // 4 + (cur % 4) * top
        np.minimum(mn, cur, out=mn)
    reps = v[mn == v]
    words = np.empty((len(reps), D), dtype=np.int8)
    x = reps.copy()
    for i in range(D):
        words[:, i] = x % 4 + 5
        x //= 4
    return reps, words


def word_rep(word):
    """Kleinste Drehung eines Wortes als Zahl zur Basis 4."""
    D = len(word)
    val = sum((int(c) - 5) * 4 ** i for i, c in enumerate(word))
    top = 4 ** (D - 1)
    best = val
    for _ in range(D - 1):
        val = val // 4 + (val % 4) * top
        best = min(best, val)
    return best


class Model14:
    def __init__(self, big_degrees=BIG_DEGREES):
        self.m = Model()
        self.vec = self.m.pattern_vectors()
        self.big_degrees = tuple(big_degrees)
        self.reps = {}
        self.words = {}
        self.cnt = {}
        for D in self.big_degrees:
            reps, words = necklaces(D)
            self.reps[D] = reps
            self.words[D] = words
            # cnt[t, b, p, q] = #{j: w[j] = b, w[j-1] = p, w[j+1] = q}, Klassen als 0..3.
            c = np.zeros((len(reps), 64), dtype=np.int16)
            rows = np.arange(len(reps))
            for j in range(D):
                idx = (words[:, j] - 5).astype(np.int64) * 16 + (words[:, j - 1] - 5) * 4 + (words[:, (j + 1) % D] - 5)
                np.add.at(c, (rows, idx), 1)
            self.cnt[D] = c

    def big_index(self, D, word):
        """Index des Typs einer grossen Nabe zu einem Wort (beliebige Drehung)."""
        r = word_rep(word)
        i = int(np.searchsorted(self.reps[D], r))
        assert self.reps[D][i] == r
        return i

    def twin_classes(self, act, pa, pb):
        """Fasst Zustände mit derselben Menge erlaubter Partner zu Klassen zusammen.

        Rückgabe: (Klasse je Zustand, Anzahl Klassen). Zustände ohne Partner bilden
        eine gemeinsame Klasse ohne Paarspalten. Ihre Zeile erzwingt x = 0."""
        nS = self.m.nS
        N = sp.coo_matrix((np.ones(2 * len(pa), dtype=np.int8), (np.concatenate([pa, pb]), np.concatenate([pb, pa]))),
                          shape=(nS, nS)).tocsr()
        N.sum_duplicates()
        N.sort_indices()
        cls = -np.ones(nS, dtype=np.int64)
        sig = {}
        indptr, indices = N.indptr, N.indices
        for h in act:
            cls[h] = sig.setdefault(indices[indptr[h]:indptr[h + 1]].tobytes(), len(sig))
        return cls, len(sig)

    def build(self, at, ap, big_allowed=None, y_charge=-0.5, bb_sym=True, aggregate=False):
        """Baut das LP.

        at, ap: erlaubte kleine Typen und Paarmuster. big_allowed: dict D ->
        bool-Maske der erlaubten grossen Typen, oder None für das Modell ohne
        getypte grosse Naben. Spalten: kleine x, y, w, grosse x (nach D).

        Mit aggregate=True entsteht ein gleichwertiges kleineres LP. Zwei Zustände
        h1, h2 mit derselben Partnermenge N(h1) = N(h2) heissen Zwillinge. Jede
        Partnermenge ist eine Vereinigung von Zwillingsklassen. Die Zeilen einer
        Klasse C werden addiert, und die Paarmuster zwischen zwei Klassen werden zu
        einer Spalte W(C, C') zusammengefasst. Eine Lösung des kleinen LP wird mit
        w{h, h'} = W(C, C') * s_h * s_h' / (s_C * s_C') zu einer Lösung des vollen LP,
        wobei s_h die rechte Seite der Zeile h ist (Vielfachheit mal x). Die
        Dualwerte gelten für alle Zustände einer Klasse. Beide LP haben deshalb
        dasselbe Optimum."""
        m = self.m
        tcols = np.flatnonzero(at)
        pcols = np.flatnonzero(ap)
        t_new = -np.ones(m.nT, dtype=np.int64)
        t_new[tcols] = np.arange(len(tcols))
        nx, ny = len(tcols), m.nY
        R, C, V = [], [], []

        # Zustandszeilen wie in V12, bei aggregate=True eine Zeile je Zwillingsklasse.
        srow = -np.ones(m.nS, dtype=np.int64)
        act = np.flatnonzero(at[m.s_type] & (m.s_nb != BIG))
        pa, pb = m.p_a[pcols], m.p_b[pcols]
        agg = None
        if aggregate:
            cls, n_rows = self.twin_classes(act, pa, pb)
            srow[act] = cls[act]
            assert (srow[pa] >= 0).all() and (srow[pb] >= 0).all(), "Paarmuster eines verbotenen Typs"
            lo, hi = np.minimum(srow[pa], srow[pb]), np.maximum(srow[pa], srow[pb])
            ucode, inv = np.unique(lo * n_rows + hi, return_inverse=True)
            ra, rb = ucode // n_rows, ucode % n_rows
            nw = len(ucode)
            agg = {"inv": inv, "classes": n_rows, "act": act}
        else:
            srow[act] = np.arange(len(act))
            n_rows = len(act)
            assert (srow[pa] >= 0).all() and (srow[pb] >= 0).all(), "Paarmuster eines verbotenen Typs"
            ra, rb = srow[pa], srow[pb]
            nw = len(pcols)
        bcols = {}
        nb = 0
        if big_allowed is not None:
            for D in self.big_degrees:
                bcols[D] = np.flatnonzero(big_allowed[D])
                nb += len(bcols[D])
        ncol = nx + ny + nw + nb
        R.append(srow[act]); C.append(t_new[m.s_type[act]]); V.append(-m.s_mult[act].astype(float))
        wcol = nx + ny + np.arange(nw)
        R.append(ra); C.append(wcol); V.append(np.ones(nw))
        neq = ra != rb
        R.append(rb[neq]); C.append(wcol[neq]); V.append(np.ones(int(neq.sum())))

        # Kanten klein -> gross: Zeile (a, p, q) für a in {5, 6, 7}.
        edge0 = n_rows
        n_rows += 48

        def edge_row(a, p, q):
            return edge0 + (a - 5) * 16 + (p - 5) * 4 + (q - 5)

        r, c, v = [], [], []
        for ti in tcols:
            d, seq = m.types[ti]
            for i in range(d):
                if seq[i] == BIG:
                    r.append(edge_row(d, seq[(i + 1) % d], seq[i - 1])); c.append(t_new[ti]); v.append(1.0)
        for a in SMALL:
            for p in CLASSES:
                for q in CLASSES:
                    r.append(edge_row(a, p, q)); c.append(nx + m.y_index[(a, p, q)]); v.append(-1.0)
        # Kanten gross -> gross: M(p, q) = M(q, p) für p < q.
        sym0 = n_rows
        sym_pairs = [(p, q) for p in CLASSES for q in CLASSES if p < q]
        if bb_sym:
            n_rows += len(sym_pairs)
            for s, (p, q) in enumerate(sym_pairs):
                r.append(sym0 + s); c.append(nx + m.y_index[(BIG, p, q)]); v.append(1.0)
                r.append(sym0 + s); c.append(nx + m.y_index[(BIG, q, p)]); v.append(-1.0)
        # Link-Konsistenz ungetypter Knoten.
        for b_ in CLASSES:
            for c_ in CLASSES:
                row = n_rows
                n_rows += 1
                for o in CLASSES:
                    r.append(row); c.append(nx + m.y_index[(b_, o, c_)]); v.append(1.0)
                    r.append(row); c.append(nx + m.y_index[(c_, b_, o)]); v.append(-1.0)
        norm_row = n_rows
        n_rows += 1
        r += [norm_row] * (nx + ny)
        c += list(range(nx + ny))
        v += [1.0] * (nx + ny)
        R.append(np.array(r)); C.append(np.array(c)); V.append(np.array(v))

        # Getypte grosse Naben.
        obj = np.zeros(ncol)
        obj[:nx] = m.charge_x[tcols]
        obj[nx:nx + ny] = y_charge
        off = nx + ny + nw
        boff = {}
        for D in bcols:
            idx = bcols[D]
            boff[D] = off
            cnt = self.cnt[D][idx]
            cols = off + np.arange(len(idx))
            for a in SMALL:
                for p in CLASSES:
                    for q in CLASSES:
                        k = (a - 5) * 16 + (p - 5) * 4 + (q - 5)
                        nz = np.flatnonzero(cnt[:, k])
                        if len(nz):
                            R.append(np.full(len(nz), edge_row(a, p, q))); C.append(cols[nz])
                            V.append(-cnt[nz, k].astype(float))
            if bb_sym:
                for s, (p, q) in enumerate(sym_pairs):
                    k1 = 3 * 16 + (p - 5) * 4 + (q - 5)
                    k2 = 3 * 16 + (q - 5) * 4 + (p - 5)
                    diff = cnt[:, k1].astype(np.int64) - cnt[:, k2]
                    nz = np.flatnonzero(diff)
                    if len(nz):
                        R.append(np.full(len(nz), sym0 + s)); C.append(cols[nz]); V.append(diff[nz].astype(float))
            # Normierung: Ein grosser Knoten zählt mit seinem Grad, wie die Kantenenden in y.
            R.append(np.full(len(idx), norm_row)); C.append(cols); V.append(np.full(len(idx), float(D)))
            obj[cols] = 6 - D
            off += len(idx)

        A = sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                          shape=(n_rows, ncol)).tocsr()
        A.sum_duplicates()
        b = np.zeros(n_rows)
        b[norm_row] = 1.0
        return {"A": A, "b": b, "c": obj, "tcols": tcols, "pcols": pcols, "bcols": bcols, "boff": boff,
                "nx": nx, "ny": ny, "nw": nw, "nb": nb, "norm_row": norm_row,
                "srow": srow, "edge0": edge0, "sym0": sym0 if bb_sym else None, "sym_pairs": sym_pairs,
                "agg": agg, "state_rows": edge0, "t_new": t_new}

    def solve(self, at, ap, big_allowed=None, y_charge=-0.5, bb_sym=True, aggregate=True, method="highs-ds"):
        """Löst das LP. Mit aggregate=True wird das kleine LP gelöst und die Lösung
        auf das volle LP zurückgeführt: w und dual haben das Format des vollen LP."""
        lp = self.build(at, ap, big_allowed, y_charge, bb_sym, aggregate)
        res = linprog(-lp["c"], A_eq=lp["A"], b_eq=lp["b"], bounds=(0, None), method=method)
        if res.status != 0:
            raise RuntimeError(res.message)
        m = self.m
        nx, ny, nw = lp["nx"], lp["ny"], lp["nw"]
        x = np.zeros(m.nT)
        x[lp["tcols"]] = res.x[:nx]
        y = res.x[nx:nx + ny]
        dual = -np.asarray(res.eqlin.marginals)
        w = np.zeros(m.nP)
        W = res.x[nx + ny:nx + ny + nw]
        if aggregate:
            agg = lp["agg"]
            act, srow = agg["act"], lp["srow"]
            s = np.zeros(m.nS)
            s[act] = m.s_mult[act] * x[m.s_type[act]]
            s_cls = np.bincount(srow[act], weights=s[act], minlength=agg["classes"])
            pa, pb = m.p_a[lp["pcols"]], m.p_b[lp["pcols"]]
            den = s_cls[srow[pa]] * s_cls[srow[pb]]
            ok = den > 0
            val = np.zeros(len(pa))
            val[ok] = W[agg["inv"][ok]] * s[pa[ok]] * s[pb[ok]] / den[ok]
            w[lp["pcols"]] = val
            dual = np.concatenate([dual[srow[act]], dual[lp["state_rows"]:]])
        else:
            w[lp["pcols"]] = W
        xb = {}
        for D, idx in lp["bcols"].items():
            z = np.zeros(len(self.reps[D]))
            z[idx] = res.x[lp["boff"][D]:lp["boff"][D] + len(idx)]
            xb[D] = z
        return {"opt": -res.fun, "x": x, "y": y, "w": w, "xb": xb, "lp": lp, "dual": dual,
                "agg_classes": lp["agg"]["classes"] if aggregate else None, "agg_pairs": nw if aggregate else None}

    def word_label(self, D, ti):
        return f"({D}; {','.join('B' if c == BIG else str(int(c)) for c in self.words[D][ti])})"
