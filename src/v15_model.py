"""V15: Konsistenz über die Kante hinaus, als Dreiecks-Gleichungen (Stufe a) und als Stern-Modell (Stufe b).

Das Modell aus V14 koppelt die Paarmuster um einen kleinen Knoten u nicht
miteinander. V15 ergänzt diese Kopplung in zwei Stufen. Bezeichnungen: u hat
den Typ tau, v_i ist der Nachbar an Position i, und w_i ist der zweite
gemeinsame Nachbar von v_i und v_{i+1}. Steht u an Position j von v_i, dann
ist v_{i+1} an Position j-1, w_i an Position j-2, v_{i-1} an Position j+1 und
w_{i-1} an Position j+2 (Verträglichkeit aus V12).

Stufe a: Für jeden Zustand (tau, i) mit kleinen Nachbarn an i und i+1 und jede
Klasse c gilt: Die Zahl der Paarmuster an Position i, deren Partner an der
Stelle w_i die Klasse c zeigt, ist gleich der Zahl der Paarmuster an Position
i+1, deren Partner an der Stelle w_i die Klasse c zeigt.

Stufe b: Ein Stern ist der Typ von u mit dem Zustand jedes kleinen Nachbarn.
Aufeinanderfolgende kleine Nachbarn v_i und v_{i+1} bilden selbst eine Kante.
Ihr Paarmuster besteht aus dem Zustand von v_i mit Blick auf v_{i+1} (Position
j-1) und dem Zustand von v_{i+1} mit Blick auf v_i. Es muss erlaubt sein. Die
Variable X_s zählt die Knoten mit Stern s. Für jedes Paarmuster {h, h'} ist die
Zahl der Stern-Positionen mit Nabe im Zustand h und Nachbar im Zustand h'
gleich der Zahl mit vertauschten Rollen.

Zusammengefasste Form. Ein Pfeil h -> h' erhält einen Knoten (h, q). In Stufe a
ist q das Paar der Klassen von w_i und w_{i-1} im Partner. In Stufe b ist q das
Paar der Zwillingsklassen (aus V14) der beiden gedrehten Partnerzustände.
Partner mit demselben q sind in jedem Stern austauschbar. Die Paarmuster bilden
dann ein Transportproblem zwischen den Knoten. Knoten mit derselben
Partnermenge werden wie in V14 zu Klassen R zusammengefasst, mit einer Spalte
W(R, R') je Klassenpaar. Eine Lösung wird mit
w{h, h'} = W(R, R') * S_n * S_n' / (S_R * S_R') auf Paarmuster zurückgeführt,
wobei S_n der Zufluss des Knotens n ist.

Fluss-Form. Die Zuflüsse S_n der Knoten eines Nabentyps bilden einen Fluss über
die Positionen. Zwischen den Knoten von Position i und i+1 liegt eine Kopplung:
In Stufe a muss die Klasse von w_i übereinstimmen, in Stufe b muss der Übergang
ein erlaubtes Paarmuster sein. Für Typen mit einem grossen Nachbarn ist der
Fluss eine Summe von Wegen, also eine Mischung von Sternen. Für Typen ohne
grossen Nachbarn ist er eine Zirkulation, die auch mehrfach um die Nabe laufen
kann. Stufe a lässt das zu, weil ihre Gleichungen nicht mehr verlangen. Stufe b
verlangt Sterne mit einem Umlauf. Dazu erhält ein Typ eine bedingte Kopie des
Flusses je Startknoten a an einer Schnittposition (Spalten X^a und T^a). Diese
Kopien entstehen nur für Typen, deren Fluss in einer Lösung nicht in Sterne
zerfällt.

Träge Verfeinerung. Typen mit einem Nachbarn der Klasse B beginnen ohne
Kopplung (ein Knoten je Zustand, wie in V14). Das ist eine Lockerung. Kommt ein
solcher Typ im Träger einer Lösung vor, wird er verfeinert und das LP neu
gelöst. Enthält die Lösung am Ende nur verfeinerte Typen, deren Flüsse die
volle Bedingung erfüllen, dann ist sie zulässig für das volle Modell und
optimal für eine Lockerung davon. Ihr Wert ist deshalb das Optimum des vollen
Modells.
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from v12_model import BIG, CLASSES
from v14_model import BIG_DEGREES, Model14

TOL = 1e-9
N_TAIL = 71          # 48 Kanten klein-gross, 6 Symmetrie gross-gross, 16 Link, 1 Normierung
ROW_NORM = 70


def edge_local(a, p, q):
    return (a - 5) * 16 + (p - 5) * 4 + (q - 5)


def best_closed(vals, trans, top, floor, forbidden=None, limit=200000):
    """Beste geschlossene Folgen durch zyklisch angeordnete Schichten.

    vals[k]: Werte der Knoten von Schicht k. trans[k]: erlaubte Übergänge von
    Schicht k nach k+1 (zyklisch). Gesucht sind Folgen mit einem Knoten je
    Schicht, absteigend nach Summe, mit Summe > floor. forbidden(Folge) schliesst
    einzelne Folgen aus. Best-First-Suche: Die Schranke eines Anfangsstücks ist
    sein Wert plus der beste Abschluss aus einer Rückwärtsrechnung je Startknoten.
    Rückgabe: (Liste (Summe, Folge), erschöpft). erschöpft ist False, wenn die
    Suche an der Grenze `limit` abbricht, bevor `top` Folgen gefunden sind."""
    import heapq
    d = len(vals)
    start = int(np.argmin([len(v) for v in vals]))
    order = [(start + k) % d for k in range(d)]
    V = [np.asarray(vals[i], dtype=np.float64) for i in order]
    T = [trans[i] for i in order]
    n0 = len(V[0])
    neg = -np.inf
    # comp[k][a, q]: bester Wert von Knoten q der Schicht k bis zum Schluss bei Startknoten a.
    comp = [None] * d
    comp[d - 1] = np.where(T[d - 1].T, V[d - 1][None, :], neg)
    for k in range(d - 2, 0, -1):
        best_next = np.where(T[k][None, :, :], comp[k + 1][:, None, :], neg).max(axis=2)
        comp[k] = V[k][None, :] + best_next
    heap = []
    cnt = 0
    for a in range(n0):
        b = np.where(T[0][a], comp[1][a], neg).max()
        if V[0][a] + b > floor:
            heap.append((-(V[0][a] + b), -1, cnt, a, (a,), float(V[0][a])))
            cnt += 1
    heapq.heapify(heap)
    out = []
    pops = 0
    while heap and len(out) < top:
        nb, _, _, a, prefix, pv = heapq.heappop(heap)
        pops += 1
        if pops > limit:
            return out, False
        k = len(prefix)
        if k == d:
            seq = [0] * d
            for j, q in enumerate(prefix):
                seq[order[j]] = q
            if forbidden is None or not forbidden(seq):
                out.append((pv, seq))
            continue
        q = prefix[-1]
        c = comp[k][a]
        for q2 in np.flatnonzero(T[k - 1][q] & (pv + c > floor)):
            heapq.heappush(heap, (-(pv + c[q2]), -(k + 1), cnt, a, prefix + (int(q2),), pv + float(V[k][q2])))
            cnt += 1
    return out, True


class Struct:
    """Knoten, Klassen und Transportspalten zu einer Verbotsmenge."""


class Model15(Model14):
    def __init__(self, stage="b", big_degrees=BIG_DEGREES, method="highs-ipm"):
        super().__init__(big_degrees)
        self.stage = stage
        self.method = method
        m = self.m
        nS = m.nS
        deg = m.t_deg[m.s_type]
        per = np.array(m.t_period)[m.s_type]
        pos = np.array([i for _, i in m.states])
        self.t_base = np.zeros(m.nT, dtype=np.int64)
        self.t_base[1:] = np.cumsum(m.t_period)[:-1]
        assert all(m.state_index[(ti, i)] == h for h, (ti, i) in enumerate(m.states))
        # Zustand desselben Knotens mit Blick auf den nächsten und den vorigen Nachbarn der Nabe.
        self.s_next = self.t_base[m.s_type] + (pos - 1) % per
        self.s_prev = self.t_base[m.s_type] + (pos + 1) % per
        # Zustand der Nabe an der nächsten Position.
        self.s_succ = self.t_base[m.s_type] + (pos + 1) % per
        ar = np.arange(nS)
        self.nb_next = m.s_rot[ar, 1]             # Klasse des Nachbarn an Position i+1
        self.nb_prev = m.s_rot[ar, deg - 1]       # Klasse des Nachbarn an Position i-1
        self.gam = m.s_rot[ar, deg - 2]           # Klasse an Position j-2 (w_i aus Sicht des Partners)
        self.dlt = m.s_rot[ar, 2]                 # Klasse an Position j+2 (w_{i-1})
        self.sym_pairs = [(p, q) for p in CLASSES for q in CLASSES if p < q]
        self.no_big = np.array([BIG not in seq for _, seq in m.types])
        self.fine = self.no_big.copy()            # Typen mit Kopplung
        self.flagged = set()                      # Typen mit bedingten Kopien (nur Stufe b)
        # Grosse Typen im LP. Die übrigen werden nach jeder Lösung über ihre reduzierten Kosten geprüft.
        self.master_big = {D: np.zeros(len(self.reps[D]), dtype=bool) for D in self.big_degrees}
        self.big_batch = 3000
        self.y_zero = False                       # True: ungetypte grosse Knoten sind ausgeschlossen (nur für Gegenproben)
        # Stufe c: Typen mit einem Knoten je Partnerzustand, und Schnitte je Typ.
        self.single = np.zeros(m.nT, dtype=bool)
        self.cuts = []                            # (Typ, {(Nabenzustand, Partnerzustand): Koeffizient})
        self.star_forbidden = None                # Rückruf (Typ, Stern) -> bool aus dem Stern-Orakel
        self.log = None
        self._tail()

    def reset(self):
        """Setzt die träge Verfeinerung zurück."""
        self.fine = self.no_big.copy()
        self.flagged = set()
        self.master_big = {D: np.zeros(len(self.reps[D]), dtype=bool) for D in self.big_degrees}
        self.single = np.zeros(self.m.nT, dtype=bool)
        self.cuts = []

    # ------------------------------------------------------------------
    # Zeilen, die nicht von den Paarmustern abhängen
    # ------------------------------------------------------------------
    def _tail(self):
        """Spalten der y und der grossen Typen in den 71 festen Zeilen, und die Einträge der kleinen Typen."""
        m = self.m
        r, c, v = [], [], []
        for yi, (b, p, q) in enumerate(m.ycols):
            if b != BIG:
                r.append(edge_local(b, p, q)); c.append(yi); v.append(-1.0)
            elif p != q:
                s = self.sym_pairs.index((min(p, q), max(p, q)))
                r.append(48 + s); c.append(yi); v.append(1.0 if p < q else -1.0)
            r.append(ROW_NORM); c.append(yi); v.append(1.0)
        for b_ in CLASSES:
            for c_ in CLASSES:
                row = 54 + (b_ - 5) * 4 + (c_ - 5)
                for o in CLASSES:
                    r.append(row); c.append(m.y_index[(b_, o, c_)]); v.append(1.0)
                    r.append(row); c.append(m.y_index[(c_, b_, o)]); v.append(-1.0)
        self.tail_y = sp.coo_matrix((v, (r, c)), shape=(N_TAIL, m.nY)).tocsc()
        self.tail_y.sum_duplicates()
        self.tail_big = {}
        for D in self.big_degrees:
            cnt = self.cnt[D].astype(np.float64)
            dense = np.zeros((len(cnt), N_TAIL))
            dense[:, :48] = -cnt[:, :48]
            for s, (p, q) in enumerate(self.sym_pairs):
                dense[:, 48 + s] = cnt[:, 48 + (p - 5) * 4 + (q - 5)] - cnt[:, 48 + (q - 5) * 4 + (p - 5)]
            dense[:, ROW_NORM] = D
            self.tail_big[D] = sp.csr_matrix(dense)        # Zeile je grossem Typ
        # Kleine Typen: +1 je Position mit Nachbarklasse B, +1 in der Normierung.
        self.type_tail = []
        for d, seq in m.types:
            rows = [edge_local(d, seq[(i + 1) % d], seq[i - 1]) for i in range(d) if seq[i] == BIG]
            self.type_tail.append(rows + [ROW_NORM])

    # ------------------------------------------------------------------
    # Knoten und Klassen
    # ------------------------------------------------------------------
    def structure(self, at, ap, mode, fine, single=None):
        """Knoten (h, q) aller Pfeile. q ist nur für Naben verfeinerter Typen gesetzt.
        mode 'a': q = Klassen von w_i und w_{i-1}. mode 'b': q = Zwillingsklassen der
        gedrehten Partnerzustände. mode 'none': ein Knoten je Zustand (Modell aus V14).
        Naben der Typen in `single` erhalten einen eigenen Knoten je Partnerzustand."""
        m = self.m
        S = Struct()
        S.act = np.flatnonzero(at[m.s_type] & (m.s_nb != BIG))
        S.pc = np.flatnonzero(ap)
        pa, pb = m.p_a[S.pc], m.p_b[S.pc]
        S.pa, S.pb = pa, pb
        cls, ncls = self.twin_classes(S.act, pa, pb)
        S.cls, S.ncls = cls, ncls
        assert (cls[pa] >= 0).all() and (cls[pb] >= 0).all(), "Paarmuster eines verbotenen Typs"
        ok = np.zeros((ncls, ncls), dtype=bool)
        ok[cls[pa], cls[pb]] = True
        ok[cls[pb], cls[pa]] = True
        S.cls_ok = ok
        neq = pa != pb
        H = np.concatenate([pa, pb[neq]])
        P = np.concatenate([pb, pa[neq]])
        hub_fine = fine[m.s_type[H]] if mode != "none" else np.zeros(len(H), dtype=bool)
        if mode == "b":
            qa = np.where(hub_fine & (self.nb_next[H] != BIG), cls[self.s_next[P]], -1)
            qb = np.where(hub_fine & (self.nb_prev[H] != BIG), cls[self.s_prev[P]], -1)
        else:
            qa = np.where(hub_fine & (self.nb_next[H] != BIG), self.gam[P], -1)
            qb = np.where(hub_fine & (self.nb_prev[H] != BIG), self.dlt[P], -1)
        K = max(ncls, 8) + 2
        Q = m.nS + 1
        single = self.single if single is None else single
        pid = np.where(hub_fine & single[m.s_type[H]], P + 1, 0)
        key = ((H.astype(np.int64) * K + (qa + 1)) * K + (qb + 1)) * Q + pid
        ukey, node = np.unique(key, return_inverse=True)
        S.n_nodes = len(ukey)
        S.node_hub = ukey // (K * K * Q)
        S.node_qa = (ukey // (K * Q)) % K - 1
        S.node_qb = (ukey // Q) % K - 1
        S.node_partner = ukey % Q - 1             # Partnerzustand bei Einzelknoten, sonst -1
        # Alle Pfeile, nach Nabenzustand sortiert: Partnerzustand und Knoten.
        order = np.argsort(H, kind="stable")
        S.arr_partner, S.arr_node = P[order], node[order]
        S.arr_lo = np.searchsorted(H[order], np.arange(m.nS), side="left")
        S.arr_hi = np.searchsorted(H[order], np.arange(m.nS), side="right")
        n1 = node[:len(pa)]
        n2 = n1.copy()
        n2[neq] = node[len(pa):]
        S.n_ab, S.n_ba = n1, n2                   # Knoten des Pfeils pa -> pb und pb -> pa je erlaubtem Paarmuster
        N = sp.coo_matrix((np.ones(2 * len(pa), dtype=np.int8), (np.concatenate([n1, n2]), np.concatenate([n2, n1]))),
                          shape=(S.n_nodes, S.n_nodes)).tocsr()
        N.sum_duplicates()
        N.sort_indices()
        sig = {}
        R = np.empty(S.n_nodes, dtype=np.int64)
        indptr, indices = N.indptr, N.indices
        for n in range(S.n_nodes):
            R[n] = sig.setdefault(indices[indptr[n]:indptr[n + 1]].tobytes(), len(sig))
        S.R, S.nR = R, len(sig)
        lo, hi = np.minimum(R[n1], R[n2]), np.maximum(R[n1], R[n2])
        ucode, inv = np.unique(lo * S.nR + hi, return_inverse=True)
        S.w_ra, S.w_rb = ucode // S.nR, ucode % S.nR
        S.pair_w = inv                            # Transportspalte je erlaubtem Paarmuster
        S.nW = len(ucode)
        # Knoten je Zustand liegen zusammen, weil der Schlüssel mit dem Zustand beginnt.
        S.hub_lo = np.searchsorted(S.node_hub, np.arange(m.nS), side="left")
        S.hub_hi = np.searchsorted(S.node_hub, np.arange(m.nS), side="right")
        return S

    def w_block(self, S):
        """Spalten W(R, R') in den Klassenzeilen."""
        nW = S.nW
        neq = S.w_ra != S.w_rb
        rows = np.concatenate([S.w_ra, S.w_rb[neq]])
        cols = np.concatenate([np.arange(nW), np.arange(nW)[neq]])
        return sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(S.nR, nW)).tocsc()

    def lift(self, S, node_flow, W):
        """Paarmuster w aus den Zuflüssen der Knoten und den Transportspalten."""
        m = self.m
        flow_R = np.bincount(S.R, weights=node_flow, minlength=S.nR)
        den = flow_R[S.R[S.n_ab]] * flow_R[S.R[S.n_ba]]
        ok = den > 0
        val = np.zeros(len(S.pc))
        val[ok] = W[S.pair_w[ok]] * node_flow[S.n_ab[ok]] * node_flow[S.n_ba[ok]] / den[ok]
        w = np.zeros(m.nP)
        w[S.pc] = val
        return w

    # ------------------------------------------------------------------
    # Kopplung aufeinanderfolgender Positionen
    # ------------------------------------------------------------------
    def junction(self, S, mode, h):
        """Kopplung zwischen den Knoten des Zustands h und denen des Folgezustands.

        Rückgabe: (Zeilen, Bögen). Eine Zeile ist (Knoten mit +1, Knoten mit -1,
        Bögen mit -1, Bögen mit +1), Bögen als lokale Nummern. Bögen ist ein dict
        (Wert qa, Wert qb) -> lokale Nummer. Stufe a: eine Zeile je
        Klasse c von w_i. Stufe b: Die erlaubten Übergänge bilden einen bipartiten
        Graphen zwischen den Werten qa der Knoten von h und den Werten qb der Knoten des
        Folgezustands. Ist eine Komponente vollständig bipartit, genügt eine Zeile
        (Summen gleich). Sonst erhält jeder erlaubte Übergang einen Bogen F(a, b) und
        jeder Wert eine Zeile."""
        lo, hi = S.hub_lo[h], S.hub_hi[h]
        h2 = self.s_succ[h]
        lo2, hi2 = S.hub_lo[h2], S.hub_hi[h2]
        qa = S.node_qa[lo:hi]
        qb = S.node_qb[lo2:hi2]
        rows = []
        if mode == "a":
            for c in CLASSES:
                left = lo + np.flatnonzero(qa == c)
                right = lo2 + np.flatnonzero(qb == c)
                if len(left) or len(right):
                    rows.append((left, right, (), ()))
            return rows, {}
        A, ia = np.unique(qa, return_inverse=True)
        B, ib = np.unique(qb, return_inverse=True)
        M = S.cls_ok[A][:, B]
        comp_a = -np.ones(len(A), dtype=np.int64)
        comp_b = -np.ones(len(B), dtype=np.int64)
        nc = 0
        for a0 in range(len(A)):
            if comp_a[a0] >= 0:
                continue
            comp_a[a0] = nc
            stack = [(0, a0)]
            while stack:
                side, k = stack.pop()
                if side == 0:
                    for k2 in np.flatnonzero(M[k] & (comp_b < 0)):
                        comp_b[k2] = nc
                        stack.append((1, k2))
                else:
                    for k2 in np.flatnonzero(M[:, k] & (comp_a < 0)):
                        comp_a[k2] = nc
                        stack.append((0, k2))
            nc += 1
        for k in np.flatnonzero(comp_b < 0):           # Werte qb ohne erlaubten Vorgänger
            comp_b[k] = nc
            nc += 1
        arc = {}
        arcmap = {}
        for cid in range(nc):
            As = np.flatnonzero(comp_a == cid)
            Bs = np.flatnonzero(comp_b == cid)
            if M[As][:, Bs].all():
                rows.append((lo + np.flatnonzero(np.isin(ia, As)), lo2 + np.flatnonzero(np.isin(ib, Bs)), (), ()))
                continue
            for a_ in As:
                for b_ in Bs:
                    if M[a_, b_]:
                        arc[(a_, b_)] = len(arc)
                        arcmap[(int(A[a_]), int(B[b_]))] = arc[(a_, b_)]
            for a_ in As:
                rows.append((lo + np.flatnonzero(ia == a_), (), [arc[(a_, b_)] for b_ in Bs if M[a_, b_]], ()))
            for b_ in Bs:
                rows.append(((), lo2 + np.flatnonzero(ib == b_), (), [arc[(a_, b_)] for a_ in As if M[a_, b_]]))
        return rows, arcmap

    def positions(self, S, ti, mode, start=0):
        """Knotenbereiche und Übergänge eines Typs ohne grossen Nachbarn über einen Umlauf,
        beginnend an Position start."""
        m = self.m
        d = m.types[ti][0]
        p = m.t_period[ti]
        hs = [int(self.t_base[ti] + ((start + k) % d) % p) for k in range(d)]
        ranges = [(int(S.hub_lo[h]), int(S.hub_hi[h])) for h in hs]
        trans = []
        for k in range(d):
            lo, hi = ranges[k]
            lo2, hi2 = ranges[(k + 1) % d]
            if mode == "b":
                trans.append(S.cls_ok[S.node_qa[lo:hi]][:, S.node_qb[lo2:hi2]])
            else:
                trans.append(S.node_qa[lo:hi][:, None] == S.node_qb[lo2:hi2][None, :])
        return hs, ranges, trans

    @staticmethod
    def best_cycles(val, ranges, trans, top):
        """Beste geschlossene Knotenfolgen über einen Umlauf. val: Wert je Knoten.
        D[a, q] ist der beste Weg vom Knoten a der ersten Schicht zum Knoten q der
        aktuellen Schicht. Rückgabe: Liste (Wert, Knotenfolge), je Startknoten höchstens eine."""
        n = len(ranges)
        vals = [val[lo:hi] for lo, hi in ranges]
        neg = -np.inf
        n0 = len(vals[0])
        D = np.full((n0, n0), neg)
        D[np.arange(n0), np.arange(n0)] = vals[0]
        back = []
        for k in range(n - 1):
            cand = np.where(trans[k][None, :, :], D[:, :, None], neg)
            back.append(cand.argmax(axis=1))
            D = cand.max(axis=1) + vals[k + 1][None, :]
        close = np.where(trans[n - 1].T, D, neg)          # trans[n-1][q, a] muss erlaubt sein
        last = close.argmax(axis=1)
        best = close.max(axis=1)
        out = []
        for a in np.argsort(-best)[:top]:
            if best[a] == neg:
                break
            seq = [int(last[a])]
            for arg in reversed(back):
                seq.append(int(arg[a, seq[-1]]))
            seq.reverse()
            assert seq[0] == a
            out.append((float(best[a]), [ranges[k][0] + seq[k] for k in range(n)]))
        return out

    def decompose(self, S, ti, flow, mode="b"):
        """Grösste Masse an Sternen mit einem Umlauf, die im Fluss eines Typs ohne grossen
        Nachbarn enthalten ist. Kleines LP mit Spaltenerzeugung: maximiere die Summe der X_s
        unter Summe X_s * Anzahl_s(n) <= Fluss(n). Rückgabe: (Masse, Sterne mit Gewicht)."""
        _, ranges, trans = self.positions(S, ti, mode)
        nodes = sorted({n for lo, hi in ranges for n in range(lo, hi) if flow[n] > 1e-12})
        if not nodes:
            return 0.0, []
        idx = {n: k for k, n in enumerate(nodes)}
        cols = []
        seen = set()
        pi = np.zeros(S.n_nodes)
        res = None
        for _ in range(500):
            val = np.full(S.n_nodes, -1e6)
            val[nodes] = -pi[nodes]
            new = [tuple(seq) for v, seq in self.best_cycles(val, ranges, trans, 8)
                   if 1 + v > 1e-9 and tuple(seq) not in seen]
            if not new:
                break
            cols += new
            seen.update(new)
            A = np.zeros((len(nodes), len(cols)))
            for j, s in enumerate(cols):
                for n in s:
                    A[idx[n], j] += 1
            res = linprog(-np.ones(len(cols)), A_ub=A, b_ub=flow[nodes], bounds=(0, None), method="highs-ds")
            pi[:] = 0
            pi[nodes] = -res.ineqlin.marginals
        if res is None:
            return 0.0, []
        return float(-res.fun), [(cols[j], float(v)) for j, v in enumerate(res.x) if v > TOL]

    # ------------------------------------------------------------------
    # LP
    # ------------------------------------------------------------------
    def build_flow(self, at, ap, big_allowed, y_charge=-0.5, mode="a", fine=None, flagged=(), cuts=()):
        """Spalten: x (erlaubte Typen), Zuflüsse S_n, Bögen F, bedingte Kopien, W, y, grosse Typen.
        Zeilen: Klassen R, Zustände, Kopplung, Kopplung der Kopien, 71 feste Zeilen.

        cuts: Ungleichungen x_tau <= Summe der Koeffizienten mal S_n über die Pfeile des
        Typs tau (Stufe c). Pfeile ohne Eintrag haben den Koeffizienten 1."""
        m = self.m
        fine = self.fine if fine is None else fine
        S = self.structure(at, ap, mode, fine)
        tcols = np.flatnonzero(at)
        t_new = -np.ones(m.nT, dtype=np.int64)
        t_new[tcols] = np.arange(len(tcols))
        nx, nn, nW, ny = len(tcols), S.n_nodes, S.nW, m.nY
        srow = -np.ones(m.nS, dtype=np.int64)
        srow[S.act] = np.arange(len(S.act))
        n_state = len(S.act)
        r0_state, r0_j = S.nR, S.nR + n_state
        R, C, V = [], [], []

        def add(rows, cols, vals):
            R.append(np.asarray(rows, dtype=np.int64)); C.append(np.asarray(cols, dtype=np.int64))
            V.append(np.asarray(vals, dtype=np.float64))

        # S_n: Klassenzeile und Zustandszeile. x: Zustandszeilen.
        cs = nx + np.arange(nn)
        add(S.R, cs, -np.ones(nn))
        add(r0_state + srow[S.node_hub], cs, np.ones(nn))
        add(r0_state + srow[S.act], t_new[m.s_type[S.act]], -m.s_mult[S.act].astype(float))
        # Kopplung der verfeinerten Typen.
        n_j = 0
        n_arc = 0
        jcache = {}
        jarc = {}                   # Zustand -> (erste Bogenspalte, Bögen)
        if mode != "none":
            for h in S.act[fine[m.s_type[S.act]] & (self.nb_next[S.act] != BIG)]:
                rows, arcmap = self.junction(S, mode, h)
                na = len(arcmap)
                jcache[int(h)] = (rows, arcmap)
                jarc[int(h)] = (nx + nn + n_arc, arcmap)
                for plus, minus, arc_minus, arc_plus in rows:
                    row = r0_j + n_j
                    n_j += 1
                    for idx, off, sign in ((plus, nx, 1.0), (minus, nx, -1.0),
                                           (arc_minus, nx + nn + n_arc, -1.0), (arc_plus, nx + nn + n_arc, 1.0)):
                        if len(idx):
                            add(np.full(len(idx), row), off + np.asarray(idx), np.full(len(idx), sign))
                n_arc += na
        # Bedingte Kopien: Sterne mit einem Umlauf für die markierten Typen.
        c0 = nx + nn + n_arc
        n_copy = 0
        copies = []                 # (Typ, Startknoten, Spalte X^a, [(Position k, erste Spalte, lo, hi)])
        copy_index = {}             # (Typ, Startknoten) -> (Spalte X^a, Startposition, erste Spalten, erste Bogenspalten)
        tail_rows, tail_cols, tail_vals = [], [], []
        copy_obj = []
        ub_zero = []
        for ti in sorted(flagged):
            if not at[ti]:
                continue
            d = m.types[ti][0]
            p = m.t_period[ti]
            sizes = [S.hub_hi[self.t_base[ti] + i % p] - S.hub_lo[self.t_base[ti] + i % p] for i in range(d)]
            if min(sizes) == 0:
                continue
            start = int(np.argmin(sizes))
            hs, ranges, _ = self.positions(S, ti, mode, start=start)
            ub_zero.append(t_new[ti])
            for h in set(hs):
                ub_zero.extend(range(nx + S.hub_lo[h], nx + S.hub_hi[h]))
            for a in range(*ranges[0]):
                xa = c0 + n_copy
                n_copy += 1
                copy_obj.append((xa, 6.0 - d))
                add([S.R[a]], [xa], [-1.0])
                for row in self.type_tail[ti]:
                    tail_rows.append(row); tail_cols.append(xa); tail_vals.append(1.0)
                first = [None]
                for k in range(1, d):
                    lo, hi = ranges[k]
                    first.append(c0 + n_copy)
                    add(S.R[lo:hi], c0 + n_copy + np.arange(hi - lo), -np.ones(hi - lo))
                    n_copy += hi - lo
                copies.append((ti, a, xa, [(k, first[k], ranges[k][0], ranges[k][1]) for k in range(1, d)]))
                arc_first = []
                copy_index[(ti, a)] = (xa, start, first, arc_first)
                for k in range(d):
                    rows, arcmap = jcache[hs[k]]
                    arc0 = c0 + n_copy
                    arc_first.append(arc0)
                    n_copy += len(arcmap)
                    k2 = (k + 1) % d
                    for plus, minus, arc_minus, arc_plus in rows:
                        row = r0_j + n_j
                        n_j += 1
                        parts = []
                        # An der Schnittposition 0 gibt es nur den Startknoten a mit der Spalte X^a.
                        plus = np.asarray(plus, dtype=np.int64)
                        minus = np.asarray(minus, dtype=np.int64)
                        parts.append((np.full(int((plus == a).sum()), xa) if k == 0 else first[k] + (plus - ranges[k][0]), 1.0))
                        parts.append((np.full(int((minus == a).sum()), xa) if k2 == 0
                                      else first[k2] + (minus - ranges[k2][0]), -1.0))
                        parts.append((arc0 + np.asarray(arc_minus, dtype=np.int64), -1.0))
                        parts.append((arc0 + np.asarray(arc_plus, dtype=np.int64), 1.0))
                        for cols, sign in parts:
                            if len(cols):
                                add(np.full(len(cols), row), cols, np.full(len(cols), sign))
        r0_tail = r0_j + n_j
        n_rows = r0_tail + N_TAIL
        n1 = c0 + n_copy
        for ti in tcols:
            rows = self.type_tail[ti]
            add(r0_tail + np.array(rows), np.full(len(rows), t_new[ti]), np.ones(len(rows)))
        if tail_rows:
            add(r0_tail + np.array(tail_rows), tail_cols, tail_vals)
        A1 = sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(n_rows, n1)).tocsc()
        Wb = sp.vstack([self.w_block(S), sp.csc_matrix((n_rows - S.nR, nW))]).tocsc()
        blocks = [A1, Wb, sp.vstack([sp.csc_matrix((r0_tail, ny)), self.tail_y]).tocsc()]
        obj1 = np.zeros(n1)
        obj1[:nx] = m.charge_x[tcols]
        for col, val in copy_obj:
            obj1[col] = val
        obj = [obj1, np.zeros(nW), np.full(ny, y_charge)]
        bcols, boff = {}, {}
        off = n1 + nW + ny
        if big_allowed is not None:
            for D in self.big_degrees:
                idx = np.flatnonzero(big_allowed[D])
                bcols[D], boff[D] = idx, off
                blocks.append(sp.vstack([sp.csc_matrix((r0_tail, len(idx))), self.tail_big[D][idx].T]).tocsc())
                obj.append(np.full(len(idx), 6.0 - D))
                off += len(idx)
        A = sp.hstack(blocks).tocsr()
        b = np.zeros(n_rows)
        b[r0_tail + ROW_NORM] = 1.0
        ub = np.full(A.shape[1], np.inf)
        ub[np.asarray(ub_zero, dtype=np.int64)] = 0.0
        # Schnitte: x_tau - Summe(Koeffizient * S_n) <= 0.
        cr, cc, cv = [], [], []
        n_cut = 0
        for ti, coef in cuts:
            if not at[ti]:
                continue
            cr.append(n_cut); cc.append(int(t_new[ti])); cv.append(1.0)
            for h in range(self.t_base[ti], self.t_base[ti] + m.t_period[ti]):
                for n in range(S.hub_lo[h], S.hub_hi[h]):
                    cr.append(n_cut); cc.append(nx + n); cv.append(-coef.get((h, int(S.node_partner[n])), 1.0))
            n_cut += 1
        A_ub = sp.coo_matrix((cv, (cr, cc)), shape=(n_cut, A.shape[1])).tocsr() if n_cut else None
        if self.y_zero:
            ub[n1 + nW:n1 + nW + ny] = 0.0
        return {"A": A, "b": b, "c": np.concatenate(obj), "ub": ub, "A_ub": A_ub, "S": S, "tcols": tcols, "nx": nx, "nn": nn,
                "n_arc": n_arc, "n_copy": n_copy, "copies": copies, "copy_index": copy_index, "jarc": jarc,
                "t_new": t_new, "n1": n1, "nW": nW, "ny": ny, "bcols": bcols,
                "boff": boff, "r0_state": r0_state, "r0_j": r0_j, "r0_tail": r0_tail, "srow": srow}

    def solve_flow(self, at, ap, big_allowed=None, y_charge=-0.5, mode="a", fine=None, flagged=(), cuts=()):
        """Löst ein LP der Fluss-Form."""
        m = self.m
        lp = self.build_flow(at, ap, big_allowed, y_charge, mode, fine, flagged, cuts)
        bounds = np.column_stack([np.zeros(len(lp["ub"])), lp["ub"]])
        A_ub = lp["A_ub"]
        res = linprog(-lp["c"], A_ub=A_ub, b_ub=None if A_ub is None else np.zeros(A_ub.shape[0]),
                      A_eq=lp["A"], b_eq=lp["b"], bounds=bounds, method=self.method)
        if res.status != 0:
            raise RuntimeError(res.message)
        S = lp["S"]
        nx, nn, n1, nW, ny = lp["nx"], lp["nn"], lp["n1"], lp["nW"], lp["ny"]
        z = np.maximum(res.x, 0.0)
        x = np.zeros(m.nT)
        x[lp["tcols"]] = z[:nx]
        flow = z[nx:nx + nn].copy()
        for ti, a, xa, layers in lp["copies"]:
            x[ti] += z[xa]
            flow[a] += z[xa]
            for k, first, lo, hi in layers:
                flow[lo:hi] += z[first:first + hi - lo]
        W = z[n1:n1 + nW]
        y = z[n1 + nW:n1 + nW + ny]
        xb = {}
        for D, idx in lp["bcols"].items():
            zb = np.zeros(len(self.reps[D]))
            zb[idx] = z[lp["boff"][D]:lp["boff"][D] + len(idx)]
            xb[D] = zb
        return {"opt": -res.fun, "x": x, "y": y, "w": self.lift(S, flow, W), "xb": xb, "lp": lp, "S": S,
                "dual": -np.asarray(res.eqlin.marginals), "raw": res.x, "flow": flow, "W": W,
                "agg_classes": S.nR, "agg_pairs": nW}

    def canon_star(self, ti, star):
        """Vertreter eines Sterns unter den Drehungen, die den Typ auf sich abbilden."""
        d = self.m.types[ti][0]
        p = self.m.t_period[ti]
        return min(tuple(star[r:] + star[:r]) for r in range(0, d, p))

    def star_layers(self, S, ti, flow=None):
        """Schichten eines Typs auf der Ebene der Pfeile: je Position die Partnerzustände und
        ihre Knoten, dazu die erlaubten Übergänge. Eine Position mit grossem Nachbarn ist
        eine Schicht mit einem Platzhalter (-1). Mit flow bleiben nur Pfeile mit Zufluss."""
        m = self.m
        d, seq = m.types[ti]
        p = m.t_period[ti]
        parts, nodes = [], []
        for i in range(d):
            if seq[i] == BIG:
                parts.append(np.array([-1]))
                nodes.append(np.array([-1]))
                continue
            h = self.t_base[ti] + i % p
            P, N = S.arr_partner[S.arr_lo[h]:S.arr_hi[h]], S.arr_node[S.arr_lo[h]:S.arr_hi[h]]
            if flow is not None:
                keep = flow[N] > 1e-12
                P, N = P[keep], N[keep]
            parts.append(P)
            nodes.append(N)
        trans = []
        for i in range(d):
            j = (i + 1) % d
            if seq[i] == BIG or seq[j] == BIG:
                trans.append(np.ones((len(parts[i]), len(parts[j])), dtype=bool))
            else:
                trans.append(S.cls_ok[S.cls[self.s_next[parts[i]]]][:, S.cls[self.s_prev[parts[j]]]])
        return parts, nodes, trans

    def decompose_c(self, S, ti, flow, exclude=True):
        """Grösste Masse erlaubter Sterne im Fluss eines Typs mit Einzelknoten.

        Kleines LP mit Spaltenerzeugung: maximiere die Summe der X_s unter
        Summe X_s * Anzahl_s(n) <= Fluss(n). Das Pricing sucht den besten erlaubten Stern
        (ein Umlauf, erlaubte Übergänge, vom Stern-Orakel nicht verboten).
        Rückgabe: (Masse, {Stern: Gewicht}, Dualwerte je Pfeil, erschöpft).
        Für jeden erlaubten Stern über Pfeilen mit Zufluss ist die Summe der Dualwerte
        seiner Pfeile mindestens 1, wenn die Suche erschöpft ist."""
        d = self.m.types[ti][0]
        parts, nodes, trans = self.star_layers(S, ti, flow)
        if any(len(P) == 0 for P in parts):
            return 0.0, {}, {}, True
        used = sorted({int(n) for N in nodes for n in N if n >= 0})
        idx = {n: k for k, n in enumerate(used)}
        loc = [np.array([idx[int(n)] for n in N]) if N[0] >= 0 else None for N in nodes]
        forb = None
        if exclude and self.star_forbidden is not None:
            def forb(seq):
                return self.star_forbidden(ti, tuple(int(parts[i][seq[i]]) for i in range(d)))
        cols, seen = [], set()
        pi = np.zeros(len(used))
        res = None
        exhausted = True
        for _ in range(2000):
            vals = [np.zeros(1) if L is None else -pi[L] for L in loc]
            found, ex = best_closed(vals, trans, 12, -1 + 1e-9, forb)
            exhausted = ex
            new = [tuple(seq) for _, seq in found if tuple(seq) not in seen]
            if not new:
                break
            cols += new
            seen.update(new)
            A = np.zeros((len(used), len(cols)))
            for j, seq in enumerate(cols):
                for i, L in enumerate(loc):
                    if L is not None:
                        A[L[seq[i]], j] += 1
            res = linprog(-np.ones(len(cols)), A_ub=A, b_ub=flow[used], bounds=(0, None), method="highs-ds")
            pi = -res.ineqlin.marginals
        if res is None:
            return 0.0, {}, {}, exhausted
        stars = {}
        for j, v in enumerate(res.x):
            if v > TOL:
                star = self.canon_star(ti, tuple(int(parts[i][cols[j][i]]) for i in range(d)))
                stars[star] = stars.get(star, 0.0) + float(v)
        coef = {(int(S.node_hub[n]), int(S.node_partner[n])): float(pi[k]) for n, k in idx.items()}
        return float(-res.fun), stars, coef, exhausted

    def solve_c(self, at, ap, big_allowed, y_charge=-0.5, max_passes=150):
        """Stern-Modell mit den Verboten des Stern-Orakels, als Fluss-Form mit Schnitten.

        Typen des Trägers erhalten einen Knoten je Partnerzustand. Ihr Fluss wird in
        erlaubte Sterne zerlegt. Gelingt das nicht vollständig, dann liefern die Dualwerte
        der Zerlegung einen Schnitt: Für jeden erlaubten Stern ist die Summe der
        Koeffizienten seiner Pfeile mindestens 1, also gilt für jede Mischung erlaubter
        Sterne x_tau <= Summe(Koeffizient * S_n). Pfeile ohne Zufluss erhalten den
        Koeffizienten 1. Jedes gelöste LP ist eine Lockerung des Modells, sein Wert
        deshalb eine obere Schranke. Zerfällt am Ende der Fluss jedes Typs im Träger in
        erlaubte Sterne, dann ist die Lösung zulässig und der Wert das Optimum."""
        passes = 0
        history = []
        while True:
            passes += 1
            t0 = time.time()
            big_in = {D: self.master_big[D] & big_allowed[D] for D in self.big_degrees}
            sol = self.solve_flow(at, ap, big_in, y_charge, "b", self.fine, (), self.cuts)
            sup = [int(ti) for ti in np.flatnonzero(sol["x"] > TOL)]
            new_single = [ti for ti in sup if not self.single[ti]]
            n_big = 0
            mut = sol["dual"][sol["lp"]["r0_tail"]:]
            for D in self.big_degrees:
                idx = np.flatnonzero(big_allowed[D] & ~self.master_big[D])
                if not len(idx):
                    continue
                rc = (6.0 - D) - self.tail_big[D][idx] @ mut
                good = np.flatnonzero(rc > TOL)
                if len(good):
                    pick = good[np.argsort(-rc[good])[:self.big_batch]]
                    self.master_big[D][idx[pick]] = True
                    n_big += len(pick)
            stars = {}
            new_cuts = 0
            open_search = 0
            worst = 0.0
            for ti in sup:
                if not self.single[ti]:
                    continue
                mass, st, coef, exhausted = self.decompose_c(sol["S"], ti, sol["flow"])
                open_search += not exhausted
                for star, v in st.items():
                    stars[(ti, star)] = v
                if mass < sol["x"][ti] - 1e-8:
                    self.cuts.append((ti, coef))
                    new_cuts += 1
                    worst = max(worst, float(sol["x"][ti] - mass))
            self.fine[new_single] = True
            self.single[new_single] = True
            history.append({"value": float(sol["opt"]), "new_single": len(new_single), "new_cuts": new_cuts,
                            "big_added": n_big})
            if self.log:
                lp = sol["lp"]
                self.log(f"    LP {passes}: Wert {sol['opt']:.6f}, {lp['A'].shape[0]} Zeilen, {lp['A'].shape[1]} Spalten, "
                         f"{len(new_single)} Typen neu mit Einzelknoten (zusammen {int(self.single.sum())}), "
                         f"{new_cuts} Schnitte neu (zusammen {len(self.cuts)}, grösste fehlende Masse {worst:.5f}), "
                         f"{n_big} grosse Typen neu, {time.time() - t0:.0f} s")
            if not new_single and not new_cuts and not n_big or passes >= max_passes:
                break
        sol["passes"] = passes
        sol["exact"] = not new_single and not new_cuts and not n_big and not open_search
        sol["open_searches"] = open_search
        sol["history"] = history
        sol["stars"] = stars
        sol["fine_types"] = int(self.fine.sum())
        sol["flagged_types"] = 0
        sol["single_types"] = int(self.single.sum())
        sol["cuts"] = len(self.cuts)
        sol["big_in_lp"] = int(sum(v.sum() for v in self.master_big.values()))
        return sol

    def solve(self, at, ap, big_allowed=None, y_charge=-0.5, bb_sym=True, max_passes=60):
        """Löst das Modell der eingestellten Stufe mit träger Verfeinerung.

        Nach jeder Lösung:
        - Grosse Typen ausserhalb des LP mit positiven reduzierten Kosten kommen dazu.
        - Typen mit grossem Nachbarn im Träger werden verfeinert.
        - In Stufe b werden Typen ohne grossen Nachbarn markiert, wenn ihr Fluss nicht in
          Sterne mit einem Umlauf zerfällt.
        Ende, wenn nichts davon mehr vorkommt. Die Lösung ist dann optimal für das volle
        Modell mit allen erlaubten grossen Typen."""
        mode = self.stage
        if mode == "c":
            return self.solve_c(at, ap, big_allowed, y_charge)
        typed = big_allowed is not None
        passes = 0
        while True:
            passes += 1
            t0 = time.time()
            big_in = None
            if typed:
                big_in = {D: self.master_big[D] & big_allowed[D] for D in self.big_degrees}
            sol = self.solve_flow(at, ap, big_in, y_charge, mode, self.fine, self.flagged if mode == "b" else ())
            sup = np.flatnonzero(sol["x"] > TOL)
            coarse = [int(ti) for ti in sup if not self.fine[ti]] if mode != "none" else []
            bad = []
            if mode == "b":
                for ti in sup:
                    if self.no_big[ti] and int(ti) not in self.flagged:
                        mass, _ = self.decompose(sol["S"], int(ti), sol["flow"])
                        if mass < sol["x"][ti] - 1e-8:
                            bad.append(int(ti))
            n_big = 0
            worst_big = 0.0
            if typed:
                mut = sol["dual"][sol["lp"]["r0_tail"]:]
                for D in self.big_degrees:
                    idx = np.flatnonzero(big_allowed[D] & ~self.master_big[D])
                    if not len(idx):
                        continue
                    rc = (6.0 - D) - self.tail_big[D][idx] @ mut
                    good = np.flatnonzero(rc > TOL)
                    if len(good):
                        worst_big = max(worst_big, float(rc[good].max()))
                        pick = good[np.argsort(-rc[good])[:self.big_batch]]
                        self.master_big[D][idx[pick]] = True
                        n_big += len(pick)
            if self.log:
                lp = sol["lp"]
                self.log(f"    LP {passes}: Wert {sol['opt']:.6f}, {lp['A'].shape[0]} Zeilen, {lp['A'].shape[1]} Spalten, "
                         f"{len(coarse)} Typen neu verfeinert, {len(bad)} neu markiert (zusammen {len(self.flagged) + len(bad)}), "
                         f"{n_big} grosse Typen neu (grösste reduzierte Kosten {worst_big:.3f}), {time.time() - t0:.0f} s")
            if not coarse and not bad and not n_big or passes >= max_passes:
                break
            self.fine[coarse] = True
            self.flagged.update(bad)
        sol["passes"] = passes
        sol["exact"] = not coarse and not bad and not n_big
        sol["fine_types"] = int(self.fine.sum())
        sol["flagged_types"] = len(self.flagged)
        sol["big_in_lp"] = int(sum(v.sum() for v in self.master_big.values()))
        if typed:
            # Vektoren der grossen Typen in voller Länge.
            for D in self.big_degrees:
                assert len(sol["xb"][D]) == len(self.reps[D])
        return sol
