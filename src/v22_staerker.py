"""V22: Zählungleichung als stärkere Induktionsvoraussetzung.

Die stärkere Aussage S lautet: Für jede Triangulierung T und jeden Knoten v vom
Grad d <= 5 gilt 2^(d-3) c(T) >= c(T - v). S enthält den Vierfarbensatz. In
einem kleinsten Gegenbeispiel T zu S ist S an einem Knoten v verletzt, und S
gilt für jede Triangulierung mit weniger Knoten.

Eine Konfiguration K mit Ring k wird durch kleinere Füllungen K* desselben
Rings ersetzt. Der Rest von T hat einen Zählvektor a im Kempe-Kegel aus V4.

Teil A, K liegt fern von v. Der Rest liefert zwei Vektoren a (mit v) und b
(ohne v). Eine Summe nichtnegativer Vielfacher der Zählvektoren kleinerer
Füllungen auf dem NC-Raum genügt zum Ausschluss von K. Die Umkehrung
gilt für den Trennungstest im betreffenden linearen Raum. Sie liefert
keine Realisierung als echtes Paar. Die zusätzlich in diesem ersten Lauf
verwendeten Randidentifikationen entfallen in v22_dualitaet.py.

Teil B, v liegt in K. Jede kleinere Füllung K* mit einem inneren Knoten w vom
Grad d <= 5 liefert die lineare Bedingung a . (2^(d-3) N(K*) - N(K* - w)) >= 0.
Das LP minimiert q = c(T) / c(T - v) einmal ohne und einmal mit diesen
Bedingungen. Ab q >= 1/4 ist K ausgeschlossen.

Aufruf:  python3 v22_staerker.py [KMAX_A] [KMAX_B]
"""
from __future__ import annotations

import functools
import itertools
import json
from pathlib import Path
import sys
import tempfile
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from ringlib import n_types, ring_types
from v10_induktiv import weights
from v4_cone import completion_from_entry, lp_matrices, nc_basis

RESULTS = Path(__file__).resolve().parents[1] / "results"


def save_result(name, bounds, data):
    """Die Vergleichsdatei ist dem vollständigen Lauf mit Grenzen 7 und 7 vorbehalten."""
    if bounds != (7, 7):
        name += f"_{bounds[0]}_{bounds[1]}"
    target = RESULTS / f"{name}.json"
    with tempfile.TemporaryDirectory(dir=RESULTS) as folder:
        tmp = Path(folder) / target.name
        tmp.write_text(json.dumps(data, indent=1, allow_nan=False))
        tmp.replace(target)
    print(f"Ergebnis in results/{target.name}")


@functools.lru_cache(maxsize=None)
def discs(k, m):
    """Alle schlichten Fast-Triangulierungen mit beschriftetem Ring 0..k-1 und
    genau m inneren Knoten, als Kantenmengen. Das Dreieck an der Ringkante
    (0, 1) hat als Spitze einen Ringknoten oder einen inneren Knoten, daraus
    folgt die Rekursion. Innere Knoten heissen k, k+1, ..."""
    if k == 2:
        return [frozenset()] if m == 0 else []
    out = []
    ringe = frozenset(tuple(sorted((i, (i + 1) % k))) for i in range(k))
    if k == 3 and m == 0:
        return [ringe]
    for p in range(2, k):
        k1, k2 = p, k - p + 1           # Ringe 1..p und p..k-1,0
        for m1 in range(m + 1):
            for d1 in discs(k1, m1):
                map1 = list(range(1, p + 1)) + list(range(k, k + m1))
                e1 = {tuple(sorted((map1[a], map1[b]))) for a, b in d1}
                for d2 in discs(k2, m - m1):
                    map2 = list(range(p, k)) + [0] + list(range(k + m1, k + m))
                    e2 = {tuple(sorted((map2[a], map2[b]))) for a, b in d2}
                    neu = {tuple(sorted((0, p))), tuple(sorted((1, p)))}
                    if len(e1 & e2) == 0:
                        out.append(frozenset(ringe | e1 | e2 | neu))
    if m:
        # Spitze ist ein neuer innerer Knoten x: Ring (0, x, 1, ..., k-1) mit m - 1 inneren Knoten.
        for d in discs(k + 1, m - 1):
            mp = [0, k] + list(range(1, k)) + list(range(k + 1, k + m))
            e = {tuple(sorted((mp[a], mp[b]))) for a, b in d}
            if (0, 1) not in {tuple(sorted((mp[a], mp[b]))) for a, b in d if {a, b} != {0, 1}}:
                out.append(frozenset(e | {(0, 1)}))
    return out


def counts(k, m, edges):
    """Zählvektor N und für jeden inneren Knoten w der Vektor N ohne w."""
    T = np.array(ring_types(k), dtype=np.int8)
    if m == 0:
        col = T[:, None, :]
    else:
        inner = np.array(list(itertools.product(range(4), repeat=m)), dtype=np.int8)
        col = np.concatenate([np.repeat(T[:, None, :], len(inner), 1), np.repeat(inner[None], len(T), 0)], axis=2)
    bad = np.zeros(col.shape[:2], dtype=np.int64)
    touch = np.zeros(col.shape[:2] + (max(m, 1),), dtype=np.int64)
    for a, b in edges:
        same = col[:, :, a] == col[:, :, b]
        bad += same
        for w in (a, b):
            if w >= k:
                touch[:, :, w - k] += same
    N = (bad == 0).sum(axis=1)
    minus = [((bad - touch[:, :, j]) == 0).sum(axis=1) // 4 for j in range(m)]
    return N, minus


def degree(edges, w):
    return sum(w in e for e in edges)


@functools.lru_cache(maxsize=None)
def projector(k):
    """Bildet einen Zählvektor auf die Zahlen c(K/pi) für alle nichtkreuzenden
    Partitionen pi ab. Zwei Vektoren mit gleichem Bild sind auf ebenen Resten
    nicht unterscheidbar."""
    mult, _ = weights(k)
    return (np.asarray(nc_basis(k), dtype=float) * mult[:, None]).T


def fillings(k, m):
    """Vektoren aller kleineren Füllungen mit genau m inneren Knoten: verschiedene
    N und verschiedene Bedingungen (d, 2^(d-3) N - N ohne w)."""
    P = projector(k)
    gen, cond = {}, {}
    for e in discs(k, m):
        N, minus = counts(k, m, e)
        gen[tuple(np.rint(P @ N).astype(np.int64))] = N
        for j in range(m):
            d = degree(e, k + j)
            if d in (4, 5):
                f = 2 ** (d - 3) * N - minus[j]
                key = tuple(np.rint(P @ f).astype(np.int64))
                if any(key):            # auf ebenen Resten identisch null: keine Bedingung
                    cond[key] = f
    return gen, cond


@functools.lru_cache(maxsize=None)
def contracted(k):
    """Füllungen ohne inneren Knoten, bei denen Ringknoten zusammenfallen: Zu
    jeder Zerlegung durch gleichgesetzte Knoten i, j gehört das Produkt der
    Teile."""
    T = ring_types(k)

    @functools.lru_cache(maxsize=None)
    def parts(idx):
        L = len(idx)
        if L <= 2:
            return [np.ones(len(T), dtype=np.int64)]
        out = []
        for e in discs(L, 0):
            v = np.array([all(t[idx[a]] != t[idx[b]] for a, b in e) for t in T], dtype=np.int64)
            out.append(v)
        for i in range(L):
            for j in range(i + 2, L):
                if i == 0 and j == L - 1:
                    continue
                eq = np.array([t[idx[i]] == t[idx[j]] for t in T], dtype=np.int64)
                for a in parts(idx[i:j]):
                    for b in parts(idx[j:] + idx[:i]):
                        out.append(eq * a * b)
        uniq = {tuple(v): v for v in out if v.any()}
        return list(uniq.values())
    return parts(tuple(range(k)))


def relabel(comp):
    """Kantenmenge der freien Vervollständigung mit Ring 0..k-1 und Kern k..k+m-1."""
    ring = list(comp.ring)
    core = [v for v in comp.adj if v not in set(ring)]
    name = {v: i for i, v in enumerate(ring + core)}
    return frozenset(tuple(sorted((name[a], name[b]))) for a, b in comp.edges()), len(core)


def part_a(entry, gens):
    """Liegt der Vektor von K im Kegel der kleineren Füllungen?"""
    k = entry["k"]
    edges, m = relabel(completion_from_entry(entry))
    P = projector(k)
    target = P @ counts(k, m, edges)[0]
    G = np.array([P @ v for v in gens], dtype=float).T
    scale = target.max()
    # Abstand in der Summennorm: 0 heisst, die Darstellung existiert.
    n, r = G.shape[1], G.shape[0]
    norm = np.abs(G).max(axis=0)
    A = sp.hstack([sp.csr_matrix(G / norm), sp.identity(r), -sp.identity(r)], format="csr")
    res = linprog(np.concatenate([np.zeros(n), np.ones(2 * r)]), A_eq=A, b_eq=target / scale, method="highs")
    if not res.success:
        raise RuntimeError(f"Teil A, Ring {k}: {res.message}")
    return float(res.fun)


def part_b(k, edges, m, v, conds):
    """Kleinstes q = c(T)/c(T - v) über den Kempe-Kegel mit den Bedingungen."""
    A, T, _, nb = lp_matrices(k, False)
    mult, _ = weights(k)
    N, minus = counts(k, m, edges)
    pad = np.zeros(nb)
    A_eq = sp.vstack([A, sp.csr_matrix(np.concatenate([mult * minus[v - k], pad]))], format="csr")
    b_eq = np.zeros(A.shape[0] + 1)
    b_eq[-1] = 1.0
    A_ub = b_ub = None
    if len(conds):
        C = np.array(conds, dtype=float) * mult
        C /= np.abs(C).max(axis=1, keepdims=True)
        A_ub = sp.hstack([sp.csr_matrix(-C), sp.csr_matrix((len(C), nb))], format="csr")
        b_ub = np.zeros(len(C))
    res = linprog(np.concatenate([mult * N, pad]), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, method="highs")
    if not res.success:
        raise RuntimeError(f"Teil B, Ring {k}, Knoten {v}: {res.message}")
    return float(res.fun)


def main():
    ka = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    kb = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    limit = {5: 4, 6: 3, 7: 2, 8: 1}    # grösste Zahl innerer Knoten der Füllungen
    census = json.loads((RESULTS / "v2_census.json").read_text())
    out = {"A": [], "B": [], "limit": limit}
    t0 = time.time()
    # Gegenprobe der Aufzählung: Anzahlen und die beiden Zählwege.
    print("Scheiben je (k, m):", {(k, m): len(discs(k, m)) for k in (4, 5, 6) for m in (0, 1, 2)}, flush=True)
    for k in range(5, max(ka, kb) + 1):
        F = [fillings(k, m) for m in range(limit[k] + 1)]
        cont = contracted(k)
        print(f"Ring {k}: Füllungen {[len(g) for g, _ in F]}, Bedingungen {[len(c) for _, c in F]}, "
              f"mit Gleichsetzung {len(cont)}, {time.time() - t0:.0f} s", flush=True)
        for e in [e for e in census if e["k"] == k and e["n"] <= 7]:
            edges, m = relabel(completion_from_entry(e))
            use = range(min(m - 1, limit[k]) + 1)
            name = "-".join(map(str, e["gamma"]))
            if k <= ka:
                gens = [v for j in use for v in F[j][0].values()] + cont
                r = part_a(e, gens)
                out["A"].append(dict(k=k, n=m, gamma=name, d_reducible=e["d_reducible"], distance=r))
            if k <= kb:
                conds = {}
                for j in use:
                    conds.update(F[j][1])
                best = None
                for v in range(k, k + m):
                    if degree(edges, v) != 5:
                        continue
                    q0 = part_b(k, edges, m, v, [])
                    q1 = part_b(k, edges, m, v, list(conds.values()))
                    out["B"].append(dict(k=k, n=m, gamma=name, d_reducible=e["d_reducible"], vertex=v - k,
                                         conditions=len(conds), q_without=q0, q_with=q1))
        a = [r for r in out["A"] if r["k"] == k]
        b = [r for r in out["B"] if r["k"] == k]
        print(f"  A: {sum(r['distance'] < 1e-7 for r in a)} von {len(a)} darstellbar", flush=True)
        for r in b[:14]:
            print("  B:", r, flush=True)
    save_result("v22_staerker", (ka, kb), out)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
