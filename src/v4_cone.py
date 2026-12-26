"""Zählkegel für Ringfärbungen: NC-Raum, Kempe-System und LP-Hilfen (Versuch V4).

Der Zählvektor N_G einer Fast-Triangulierung G ordnet jedem Ringtyp t die Anzahl
der 4-Färbungen von G zu, die eine konkrete Ringfärbung vom Typ t fortsetzen.
Dieses Modul beschreibt zwei Obermengen der echten Zählvektoren:

- den NC-Raum, aufgespannt von den Vektoren e_pi zu nichtkreuzenden Partitionen
  der Ringpositionen (lineare Relationen aus der Planarität),
- den Kempe-Kegel, beschrieben durch Blockzahlen b >= 0 (Kempe-Tausch ist eine
  Bijektion zwischen den Färbungen mit fester Kettenstruktur).

Kegel (B) ist der Kempe-Kegel, Kegel (P) sein Schnitt mit dem NC-Raum.
"""
from __future__ import annotations

import itertools
import random
from fractions import Fraction
from functools import lru_cache

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from configs import core_from_ops, edge_core, free_completion, vertex_core
from ringlib import (blocks_of, canon, n_types, nc_with_kreweras, ring_types, run_ops,
                     type_index)

# ---------------------------------------------------------------------------
# NC-Raum
# ---------------------------------------------------------------------------


def _noncrossing(blocks):
    """Zwei Blöcke kreuzen sich genau dann, wenn ihre Elemente in sortierter
    Reihenfolge mindestens dreimal die Blockzugehörigkeit wechseln."""
    for x in range(len(blocks)):
        for y in range(x + 1, len(blocks)):
            merged = sorted([(e, 0) for e in blocks[x]] + [(e, 1) for e in blocks[y]])
            changes = sum(1 for a, b in zip(merged, merged[1:]) if a[1] != b[1])
            if changes >= 3:
                return False
    return True


@lru_cache(None)
def nc_ring_partitions(k):
    """Nichtkreuzende Partitionen von 0..k-1, in denen keine zwei zyklisch
    benachbarten Positionen im selben Block liegen."""
    out = []
    blocks = []

    def rec(i):
        if i == k:
            for b in blocks:
                if b[0] == 0 and b[-1] == k - 1:
                    return
            if _noncrossing(blocks):
                out.append(tuple(tuple(b) for b in blocks))
            return
        for b in blocks:
            if b[-1] != i - 1:
                b.append(i)
                rec(i + 1)
                b.pop()
        blocks.append([i])
        rec(i + 1)
        blocks.pop()

    rec(0)
    return tuple(out)


@lru_cache(None)
def nc_basis(k):
    """Matrix B (Typen x Partitionen) mit B[t, pi] = 1, wenn t auf jedem Block von pi konstant ist."""
    types = ring_types(k)
    parts = nc_ring_partitions(k)
    B = np.zeros((len(types), len(parts)), dtype=np.int64)
    for j, p in enumerate(parts):
        for i, t in enumerate(types):
            if all(len({t[x] for x in b}) == 1 for b in p):
                B[i, j] = 1
    return B


def rank_mod_p(M, p=(1 << 61) - 1):
    """Rang einer ganzzahligen Matrix modulo p. Rückgabe: (Rang, Pivotzeilen, Pivotspalten).

    Der Rang modulo p ist eine untere Schranke für den rationalen Rang. Erreicht er
    die Spaltenzahl, ist er exakt."""
    A = [[int(x) % p for x in row] for row in M]
    nr, nc = len(A), len(A[0]) if A else 0
    rows = list(range(nr))
    piv_rows, piv_cols = [], []
    r = 0
    for c in range(nc):
        pr = next((i for i in range(r, nr) if A[i][c]), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [x * inv % p for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        piv_rows.append(rows[r])
        piv_cols.append(c)
        r += 1
        if r == nr:
            break
    return r, piv_rows, piv_cols


def _exact_inverse(M):
    """Exakte Inverse einer quadratischen ganzzahligen Matrix (Gauss-Jordan über Fraction)."""
    n = len(M)
    A = [[Fraction(int(x)) for x in row] + [Fraction(int(i == j)) for j in range(n)]
         for i, row in enumerate(M)]
    for c in range(n):
        pr = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[pr] = A[pr], A[c]
        inv = 1 / A[c][c]
        A[c] = [x * inv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [row[n:] for row in A]


@lru_cache(None)
def nc_relations(k):
    """Exakte Beschreibung des NC-Raums durch Relationen.

    Rückgabe: (rang, piv_rows, coeff). piv_rows sind Typindizes, deren Werte einen
    Vektor des NC-Raums festlegen. coeff[i] ist für jeden anderen Typ i die Liste
    der Brüche c mit N[i] = sum_j c[j] * N[piv_rows[j]]. Ein Vektor liegt genau
    dann im NC-Raum, wenn alle diese Gleichungen gelten."""
    B = nc_basis(k)
    r, piv_rows, piv_cols = rank_mod_p(B.tolist())
    sub = [[int(B[i, c]) for c in piv_cols] for i in piv_rows]
    inv = _exact_inverse(sub)          # exakt, wirft StopIteration bei Singularität
    coeff = {}
    pr = set(piv_rows)
    for i in range(B.shape[0]):
        if i in pr:
            continue
        row = [int(B[i, c]) for c in piv_cols]
        coeff[i] = [sum(row[a] * inv[a][j] for a in range(r) if row[a]) for j in range(r)]
    # Sind nicht alle Spalten Pivotspalten, muss jede weitere Spalte exakt in der Hülle
    # der Pivotspalten liegen. Das wird hier geprüft, damit der Rang exakt ist.
    exact = True
    if r < B.shape[1]:
        for c in range(B.shape[1]):
            if c in piv_cols:
                continue
            col_p = [int(B[i, c]) for i in piv_rows]
            for i in coeff:
                if sum(cf * v for cf, v in zip(coeff[i], col_p)) != int(B[i, c]):
                    exact = False
    return r, tuple(piv_rows), coeff, exact


def in_nc_space(k, N):
    """Exakte Prüfung, ob ein ganzzahliger Vektor im NC-Raum liegt."""
    r, piv_rows, coeff, _ = nc_relations(k)
    vals = [int(N[i]) for i in piv_rows]
    return all(sum(c * v for c, v in zip(cs, vals) if c) == int(N[i]) for i, cs in coeff.items())


# ---------------------------------------------------------------------------
# Kempe-System
# ---------------------------------------------------------------------------

@lru_cache(None)
def kempe_system(k):
    """Kempe-System für Ring k zur Paarung {0,1} | {2,3}, nach Symmetrie reduziert.

    Jede Gleichung gehört zu einer konkreten Ringfärbung c mit nicht konstantem
    Klassenwort und lautet n[Typ(c)] = Summe über alle Kettenstrukturen von
    b[Wort(c), Struktur, Bahn(c)].

    Reduktion: Der Stabilisator der Paarung in S_4 hat Ordnung 8. Die Tausche
    0<->1 und 2<->3 färben alle Läufe einer Klasse um und liegen in jeder
    Blockgruppe. Sie erzeugen deshalb identische Gleichungen. Der Tausch der
    beiden Klassen bildet das Wort auf sein Komplement ab und liefert eine
    isomorphe Kopie des Teilsystems. Es genügen daher Wörter mit w[0] = 0 und
    Färbungen, deren Läufe 0 und 1 das Bit 0 tragen.

    Rückgabe: dict mit row_type (Typindex je Gleichung), row_vars (b-Indizes je
    Gleichung), nb (Anzahl b-Variablen), var_keys (Schlüssel je b-Variable),
    row_col (konkrete Färbung je Gleichung)."""
    idx = type_index(k)
    var_index = {}
    var_keys = []
    row_type, row_vars, row_col = [], [], []
    for word in itertools.product((0, 1), repeat=k):
        if word[0] != 0 or len(set(word)) == 1:
            continue
        s = next(j for j in range(k) if word[j] != word[j - 1])
        runs = []
        cur = [s]
        for d in range(1, k):
            j = (s + d) % k
            if word[j] == word[cur[-1]]:
                cur.append(j)
            else:
                runs.append(cur)
                cur = [j]
        runs.append(cur)
        m = len(runs) // 2
        block_lists = [blocks_of(p, kr) for p, kr in nc_with_kreweras(m)]
        for rest in itertools.product((0, 1), repeat=2 * m - 2):
            bits = (0, 0) + rest
            c = [None] * k
            for r, run in enumerate(runs):
                base = 2 * word[run[0]]
                for a, j in enumerate(run):
                    c[j] = base + ((bits[r] + a) & 1)
            vars_ = []
            for si, blocks in enumerate(block_lists):
                bb = list(bits)
                for blk in blocks:
                    if bb[blk[0]]:
                        for r in blk:
                            bb[r] ^= 1
                key = (word, si, tuple(bb))
                if key not in var_index:
                    var_index[key] = len(var_keys)
                    var_keys.append(key)
                vars_.append(var_index[key])
            row_type.append(idx[canon(c)])
            row_vars.append(vars_)
            row_col.append(tuple(c))
    return {"row_type": row_type, "row_vars": row_vars, "nb": len(var_keys),
            "var_keys": var_keys, "row_col": row_col}


@lru_cache(None)
def lp_matrices(k, with_nc):
    """Gleichungssystem A v = 0 für den Kegel (B) oder (P).

    Variablen: n (T Stück, >= 0), bei with_nc zusätzlich w (frei, eine je
    NC-Partition), dann b (>= 0). Zeilen: Kempe-Gleichungen n[t] - sum b = 0,
    bei with_nc zusätzlich n - B w = 0."""
    T = n_types(k)
    ks = kempe_system(k)
    R = nc_basis(k).shape[1] if with_nc else 0
    nb = ks["nb"]
    rows, cols, vals = [], [], []
    for r, (t, vs) in enumerate(zip(ks["row_type"], ks["row_vars"])):
        rows.append(r)
        cols.append(t)
        vals.append(1.0)
        for v in vs:
            rows.append(r)
            cols.append(T + R + v)
            vals.append(-1.0)
    nrow = len(ks["row_type"])
    if with_nc:
        B = nc_basis(k)
        for t in range(T):
            rows.append(nrow + t)
            cols.append(t)
            vals.append(1.0)
            for j in np.flatnonzero(B[t]):
                rows.append(nrow + t)
                cols.append(T + j)
                vals.append(-1.0)
        nrow += T
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nrow, T + R + nb))
    return A, T, R, nb


def cone_max(k, with_nc, zero_mask=None, objective=None, fixed=None, method="highs", time_limit=None):
    """Maximiert eine lineare Funktion von n über Kegel ∩ {Summe n <= 1}.

    zero_mask: bool-Array, Typen mit n[t] = 0. objective: Gewichte auf n
    (Standard: alle 1). fixed: Vektor, auf den n festgelegt wird (dann reine
    Zulässigkeitsprüfung). Rückgabe: (Wert, n-Vektor oder None, Status)."""
    A, T, R, nb = lp_matrices(k, with_nc)
    nv = T + R + nb
    c = np.zeros(nv)
    c[:T] = -1.0 if objective is None else -np.asarray(objective, dtype=float)
    lo = np.zeros(nv)
    hi = np.full(nv, np.inf)
    lo[T:T + R] = -np.inf
    if zero_mask is not None:
        hi[:T][zero_mask] = 0.0
    A_ub = None
    b_ub = None
    if fixed is not None:
        lo[:T] = fixed
        hi[:T] = fixed
        c[:] = 0.0
    else:
        A_ub = sp.csr_matrix((np.ones(T), (np.zeros(T, dtype=int), np.arange(T))), shape=(1, nv))
        b_ub = [1.0]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A, b_eq=np.zeros(A.shape[0]),
                  bounds=np.column_stack([lo, hi]), method=method,
                  options={"time_limit": time_limit} if time_limit else None)
    if res.status != 0:
        return None, None, res.status
    return -res.fun, res.x[:T].copy(), res.status


def lp_reducible(k, with_nc, phi, method="highs", time_limit=None):
    """Ist {n im Kegel, n = 0 auf phi, Summe n = 1} unzulässig?

    Entschieden über max Summe n unter Summe n <= 1. Der Kegel ist skalierbar,
    das Optimum ist deshalb 0 oder 1. Rückgabe: (reduzierbar, Optimum)."""
    # Das Innere-Punkte-Verfahren meldet vereinzelt numerische Probleme oder einen
    # ungenauen Wert. Dann entscheidet das duale Simplexverfahren.
    for meth in dict.fromkeys((method, "highs-ds")):
        val, _, status = cone_max(k, with_nc, zero_mask=phi, method=meth, time_limit=time_limit)
        if val is None:
            continue
        # Das wahre Optimum ist exakt 0 oder 1. Ein Schwellenwert von 1e-3 lässt dem
        # Innere-Punkte-Verfahren Raum für Abbruchfehler, ohne die Entscheidung zu gefährden.
        if val < 1e-3:
            return True, val
        if val > 1 - 1e-3:
            return False, val
    raise RuntimeError(f"LP nicht entscheidbar: Status {status}, Wert {val}")


def cone_infeasible_by_status(k, with_nc, phi):
    """Zweite Formulierung: reines Zulässigkeits-LP mit Summe n = 1 und n = 0 auf phi.

    Rückgabe True, wenn sowohl das Innere-Punkte- als auch das Simplexverfahren
    Unzulässigkeit melden. Dient nur als Rückfall, wenn die Maximierung nicht
    in der Zeitgrenze endet."""
    A, T, R, nb = lp_matrices(k, with_nc)
    nv = T + R + nb
    lo = np.zeros(nv)
    hi = np.full(nv, np.inf)
    lo[T:T + R] = -np.inf
    hi[:T][phi] = 0.0
    one = sp.csr_matrix((np.ones(T), (np.zeros(T, dtype=int), np.arange(T))), shape=(1, nv))
    A_eq = sp.vstack([A, one]).tocsr()
    b_eq = np.zeros(A.shape[0] + 1)
    b_eq[-1] = 1.0
    stats = []
    for meth in ("highs-ipm", "highs-ds"):
        res = linprog(np.zeros(nv), A_eq=A_eq, b_eq=b_eq, bounds=np.column_stack([lo, hi]),
                      method=meth, options={"time_limit": 120})
        stats.append(res.status)
    return stats == [2, 2]


# ---------------------------------------------------------------------------
# Hilfen
# ---------------------------------------------------------------------------

def random_ops(rng, steps, kmax):
    ops = []
    k = 3
    for _ in range(steps):
        if k >= kmax or (k > 3 and rng.random() < 0.45):
            ops.append(('C', rng.randrange(k)))
            k -= 1
        else:
            ops.append(('E', rng.randrange(k)))
            k += 1
    return ops


def random_real_vectors(k, count, seed, kmax=None, max_steps=26):
    """Verschiedene echte Zählvektoren zum Ring k aus zufälligen Operatorfolgen."""
    rng = random.Random(seed)
    kmax = kmax or min(k + 2, 9)
    seen = {}
    guard = 0
    while len(seen) < count and guard < 400000:
        guard += 1
        ops = random_ops(rng, rng.randrange(max(1, k - 3), max_steps), kmax)
        kk, v = run_ops(ops, dtype=object)
        if kk != k:
            continue
        key = tuple(int(x) for x in v)
        if key not in seen:
            seen[key] = ops
    return [(np.array(key, dtype=object), ops) for key, ops in seen.items()]


def completion_from_entry(entry):
    """Baut die freie Vervollständigung zu einem Eintrag des Zensus aus V2."""
    core = entry["core"]
    if core == "vertex":
        c = vertex_core()
    elif core == "edge":
        c = edge_core()
    else:
        c = core_from_ops(tuple((op, int(i)) for op, i in core))
    return free_completion(c, tuple(entry["gamma"]))


# ---------------------------------------------------------------------------
# Träger von Kegelelementen
# ---------------------------------------------------------------------------

def max_support(k, with_nc, zero_mask=None, method="highs"):
    """Grösster Träger eines Kegelelements mit n = 0 auf zero_mask (bool-Array).

    LP: maximiere sum s mit 0 <= s <= 1 und s <= n. Im Kegel lässt sich jedes
    Element skalieren und Summen haben die Vereinigung der Träger. Das Optimum
    ist deshalb ganzzahlig und gleich der Grösse des grössten Trägers."""
    A, T, R, nb = lp_matrices(k, with_nc)
    nv = T + R + nb
    A_eq = sp.hstack([A, sp.csr_matrix((A.shape[0], T))]).tocsr()
    rows = np.concatenate([np.arange(T), np.arange(T)])
    cols = np.concatenate([nv + np.arange(T), np.arange(T)])
    vals = np.concatenate([np.ones(T), -np.ones(T)])
    A_ub = sp.csr_matrix((vals, (rows, cols)), shape=(T, nv + T))
    c = np.zeros(nv + T)
    c[nv:] = -1.0
    lo = np.zeros(nv + T)
    hi = np.full(nv + T, np.inf)
    lo[T:T + R] = -np.inf
    hi[nv:] = 1.0
    if zero_mask is not None:
        hi[:T][zero_mask] = 0.0
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(T), A_eq=A_eq, b_eq=np.zeros(A.shape[0]),
                  bounds=np.column_stack([lo, hi]), method=method)
    assert res.status == 0, res.status
    s = res.x[nv:]
    assert np.all((s < 1e-6) | (s > 1 - 1e-6)), "Träger-LP nicht ganzzahlig"
    return s > 0.5


def min_support(k, with_nc, zero_mask=None, cuts=(), time_limit=120):
    """Kegelelement mit kleinstem Träger (MILP), optional mit Ausschlussschnitten.

    cuts: Liste von bool-Arrays. Jeder Schnitt verbietet alle Träger, die die
    angegebene Menge enthalten. Rückgabe: (Träger als bool-Array, n) oder None."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    A, T, R, nb = lp_matrices(k, with_nc)
    nv = T + R + nb
    cons = [LinearConstraint(sp.hstack([A, sp.csr_matrix((A.shape[0], T))]).tocsr(), 0.0, 0.0)]
    one = sp.csr_matrix((np.ones(T), (np.zeros(T, dtype=int), np.arange(T))), shape=(1, nv + T))
    cons.append(LinearConstraint(one, 1.0, 1.0))
    rows = np.concatenate([np.arange(T), np.arange(T)])
    cols = np.concatenate([np.arange(T), nv + np.arange(T)])
    vals = np.concatenate([np.ones(T), -np.ones(T)])
    cons.append(LinearConstraint(sp.csr_matrix((vals, (rows, cols)), shape=(T, nv + T)), -np.inf, 0.0))
    if len(cuts):
        cr, cc, ub = [], [], []
        for j, cut in enumerate(cuts):
            idxs = np.flatnonzero(cut)
            cr += [j] * len(idxs)
            cc += list(nv + idxs)
            ub.append(len(idxs) - 1)
        cons.append(LinearConstraint(
            sp.csr_matrix((np.ones(len(cr)), (cr, cc)), shape=(len(cuts), nv + T)), -np.inf, ub))
    lo = np.zeros(nv + T)
    hi = np.full(nv + T, np.inf)
    lo[T:T + R] = -np.inf
    hi[nv:] = 1.0
    if zero_mask is not None:
        hi[:T][zero_mask] = 0.0
        hi[nv:][zero_mask] = 0.0
    c = np.zeros(nv + T)
    c[nv:] = 1.0
    integrality = np.zeros(nv + T)
    integrality[nv:] = 1
    res = milp(c, constraints=cons, integrality=integrality, bounds=Bounds(lo, hi),
               options={"time_limit": time_limit})
    if res.status == 2:        # unzulässig
        return None
    assert res.status == 0, (res.status, res.message)
    z = res.x[nv:] > 0.5
    return z, res.x[:T].copy()
