"""V4: Verhältnis von Kempe-Kegel (B) und NC-Raum.

Geprüft wird, ob die Kempe-Gleichungen die planaren Relationen bereits enthalten.

1. Exakt: Jeder lokale Kegel K_m liegt in einem Unterraum (Gleichungen = Funktionale,
   die auf allen Erzeugern verschwinden). Die zurückgezogenen Gleichungen aller
   Wörter definieren einen Unterraum L im Raum der Typen, der (B) enthält.
   a) Jeder Basisvektor e_pi des NC-Raums erfüllt alle Gleichungen (ganzzahlig geprüft).
   b) Der Rang der Gleichungen modulo einer Primzahl ist mindestens T - R (R = Dimension
      des NC-Raums). Der Rang modulo p ist eine untere Schranke für den rationalen Rang.
   Aus a) und b) folgt L = NC-Raum, also liegt (B) im NC-Raum und (P) = (B).
2. Die echten Zählvektoren spannen den NC-Raum auf (Rang einer Stichprobe modulo p).
   Der Kegel (B) hat deshalb die volle Dimension R.
3. Numerische Gegenprobe über das LP: Jede NC-Relation wird über (B) maximiert und
   minimiert. Erwartet wird der Wert 0.

Aufruf: python3 v4_structure.py
Ausgabe: results/v4_structure.json
"""
import itertools
import json
import time
from multiprocessing import Pool

import numpy as np

from ringlib import blocks_of, canon, n_types, nc_with_kreweras, type_index
from v4_cone import cone_max, nc_basis, nc_relations, random_real_vectors, rank_mod_p
from v4_rays import nullspace, primitive

P = (1 << 31) - 1
SEED = 20261224


def local_equalities(m):
    """Funktionale auf den 4^(m-1) Bitmustern eines Wortes, die auf dem lokalen Kegel K_m verschwinden."""
    pats = [(0, 0) + rest for rest in itertools.product((0, 1), repeat=2 * m - 2)]
    cols = {}
    for si, (p, kr) in enumerate(nc_with_kreweras(m)):
        blocks = blocks_of(p, kr)
        for r, bits in enumerate(pats):
            bb = list(bits)
            for blk in blocks:
                if bb[blk[0]]:
                    for x in blk:
                        bb[x] ^= 1
            cols.setdefault((si, tuple(bb)), set()).add(r)
    gens = [tuple(int(r in s) for r in range(len(pats))) for s in cols.values()]
    return pats, nullspace(gens, len(pats))


def lifted_equalities(k):
    """Alle Gleichungen der lokalen Kegel, zurückgezogen in den Raum der Typen."""
    idx = type_index(k)
    T = n_types(k)
    cache = {}
    eqs = set()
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
        if m not in cache:
            cache[m] = local_equalities(m)
        pats, leqs = cache[m]
        row_type = []
        for bits in pats:
            c = [None] * k
            for r, run in enumerate(runs):
                base = 2 * word[run[0]]
                for a, j in enumerate(run):
                    c[j] = base + ((bits[r] + a) & 1)
            row_type.append(idx[canon(c)])
        for f in leqs:
            v = [0] * T
            for coef, t in zip(f, row_type):
                v[t] += coef
            if any(v):
                v = primitive(v)
                eqs.add(max(v, tuple(-x for x in v)))
    return np.array(sorted(eqs), dtype=np.int64)


def rank_mod_p_numpy(M, p=P):
    """Rang modulo p mit vektorisierten Zeilenoperationen. Einträge bleiben unter 2^31,
    Produkte unter 2^62."""
    A = np.array(M, dtype=np.int64) % p
    nr, nc = A.shape
    r = 0
    for c in range(nc):
        nz = np.flatnonzero(A[r:, c])
        if len(nz) == 0:
            continue
        pr = r + nz[0]
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        f = A[r + 1:, c].copy()
        rows = np.flatnonzero(f) + r + 1
        if len(rows):
            A[rows] = (A[rows] - (f[rows - r - 1][:, None] * A[r][None, :]) % p) % p
        r += 1
        if r == nr:
            break
    return r


def exact_check(k):
    T = n_types(k)
    B = nc_basis(k)
    R = B.shape[1]
    E = lifted_equalities(k)
    a = bool((E @ B == 0).all())
    rk = rank_mod_p_numpy(E)
    return {"k": k, "types": T, "nc_dim": int(R), "equalities": int(E.shape[0]),
            "nc_basis_satisfies_equalities": a, "rank_mod_p": int(rk),
            "rank_needed": int(T - R), "subspace_equals_nc": bool(a and rk >= T - R)}


def real_span(k, count):
    vecs = random_real_vectors(k, count, SEED + 10 * k, kmax=min(k + 2, 10), max_steps=30)
    M = [[int(x) for x in v] for v, _ in vecs]
    r = rank_mod_p(M)[0]
    return {"k": k, "vectors": len(M), "rank_mod_p": int(r), "nc_dim": int(nc_basis(k).shape[1])}


def relation_extreme(args):
    k, i = args
    T = n_types(k)
    _, piv, coeff, _ = nc_relations(k)
    obj = np.zeros(T)
    obj[i] = 1.0
    for c, p in zip(coeff[i], piv):
        obj[p] -= float(c)
    scale = np.abs(obj).sum()
    worst = 0.0
    for sgn in (1, -1):
        val, _, status = cone_max(k, False, objective=sgn * obj)
        assert status == 0
        worst = max(worst, abs(val) / scale)
    return worst


if __name__ == "__main__":
    out = {"seed": SEED, "prime": P, "exact": [], "real_span": [], "lp_relations": []}
    for k in range(4, 10):
        t0 = time.time()
        res = exact_check(k)
        out["exact"].append(res)
        print(f"k = {k}: {res['equalities']} Gleichungen, NC-Basis erfüllt sie: "
              f"{res['nc_basis_satisfies_equalities']}, Rang mod p {res['rank_mod_p']} "
              f"(nötig {res['rank_needed']}), Unterraum = NC-Raum: {res['subspace_equals_nc']} "
              f"({time.time() - t0:.0f}s)", flush=True)
    for k, count in ((4, 50), (5, 100), (6, 200), (7, 300), (8, 500)):
        res = real_span(k, count)
        out["real_span"].append(res)
        print(f"k = {k}: Rang von {res['vectors']} echten Zählvektoren {res['rank_mod_p']}, "
              f"Dimension des NC-Raums {res['nc_dim']}", flush=True)
    with Pool(8) as pool:
        for k in range(4, 8):
            t0 = time.time()
            idxs = sorted(nc_relations(k)[2])
            worst = max(pool.imap_unordered(relation_extreme, [(k, i) for i in idxs], chunksize=4))
            out["lp_relations"].append({"k": k, "relations": len(idxs), "max_abs_value": float(worst)})
            print(f"k = {k}: {len(idxs)} Relationen über (B) maximiert und minimiert, "
                  f"grösster Betrag {worst:.1e} ({time.time() - t0:.0f}s)", flush=True)
    with open("../results/v4_structure.json", "w") as f:
        json.dump(out, f, indent=1)
    print("geschrieben: results/v4_structure.json")
