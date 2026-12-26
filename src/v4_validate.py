"""V4, Punkte 1 und 2: Rang des NC-Raums, exakte Zugehörigkeit echter Zählvektoren,
Zulässigkeit echter Zählvektoren im Kempe-Kegel.

Aufruf: python3 v4_validate.py
Ausgabe: results/v4_validate.json
"""
import json
import time

import numpy as np

from ringlib import n_types, ring_types, type_index
from v4_cone import (cone_max, in_nc_space, kempe_system, nc_basis, nc_relations,
                     random_real_vectors, rank_mod_p)

RIORDAN = {4: 3, 5: 6, 6: 15, 7: 36, 8: 91, 9: 232}
SEED = 20261223


def rank_table():
    rows = []
    for k in range(4, 10):
        B = nc_basis(k)
        r, _, _ = rank_mod_p(B.tolist())
        # Voller Spaltenrang modulo p ist ein exakter Nachweis des rationalen Rangs.
        rows.append({"k": k, "types": int(B.shape[0]), "partitions": int(B.shape[1]),
                     "riordan": RIORDAN[k], "rank": int(r),
                     "rank_exact": bool(r == B.shape[1]),
                     "codim": int(B.shape[0] - r)})
        print(f"k = {k}: Typen {B.shape[0]:4d}, Partitionen {B.shape[1]:4d}, Rang {r:4d}, "
              f"Relationen {B.shape[0] - r}")
    return rows


def relation_k4():
    types = ring_types(4)
    r, piv, coeff, exact = nc_relations(4)
    (i, cs), = coeff.items()
    terms = {"".join(map(str, types[i])): -1}
    for c, p in zip(cs, piv):
        if c:
            terms["".join(map(str, types[p]))] = str(c)
    print("k = 4, Relation: N(" + "".join(map(str, types[i])) + ") = " +
          " + ".join(f"{c}*N({''.join(map(str, types[p]))})" for c, p in zip(cs, piv) if c))
    idx = type_index(4)
    expect = {idx[(0, 1, 0, 1)]: 1, idx[(0, 1, 2, 3)]: 1, idx[(0, 1, 0, 2)]: -1, idx[(0, 1, 2, 1)]: -1}
    got = {i: -1}
    for c, p in zip(cs, piv):
        if c:
            got[p] = c
    # Die Relation ist bis auf einen Faktor bestimmt.
    f = got[idx[(0, 1, 0, 1)]]
    same = all(got.get(t, 0) == f * v for t, v in expect.items()) and set(got) == set(expect)
    print("  entspricht N(0101) + N(0123) = N(0102) + N(0121):", same)
    return {"relation": {k: str(v) for k, v in terms.items()}, "matches_expected": bool(same)}


def membership(count=200):
    out = []
    for k in range(4, 9):
        t0 = time.time()
        vecs = random_real_vectors(k, count, SEED + k)
        r, _, _, exact = nc_relations(k)
        in_nc = sum(in_nc_space(k, v) for v, _ in vecs)
        feas_b = feas_p = 0
        worst = 0.0
        for v, _ in vecs:
            x = np.array([float(a) for a in v])
            x /= x.sum()
            for with_nc in (False, True):
                val, sol, status = cone_max(k, with_nc, fixed=x)
                if status == 0:
                    if with_nc:
                        feas_p += 1
                    else:
                        feas_b += 1
        inner = [len([1 for op, _ in ops if op == 'C']) for _, ops in vecs]
        out.append({"k": k, "vectors": len(vecs), "in_nc_space_exact": int(in_nc),
                    "feasible_B": feas_b, "feasible_P": feas_p,
                    "max_interior_vertices": int(max(inner)),
                    "max_count": str(max(int(max(v)) for v, _ in vecs))})
        print(f"k = {k}: {len(vecs)} echte Vektoren, im NC-Raum (exakt) {in_nc}, "
              f"zulässig in (B) {feas_b}, in (P) {feas_p}, {time.time() - t0:.1f}s")
    return out


def negative_controls():
    """Vektoren, die nicht im Kegel liegen sollen, müssen abgelehnt werden."""
    rng = np.random.default_rng(SEED)
    out = []
    for k in range(4, 9):
        T = n_types(k)
        rej_b = 0
        trials = 50
        for _ in range(trials):
            x = rng.random(T)
            x /= x.sum()
            _, _, status = cone_max(k, False, fixed=x)
            rej_b += status != 0
        # Gestörter echter Vektor: ein Eintrag wird auf 0 gesetzt.
        vecs = random_real_vectors(k, 30, SEED + 100 + k)
        rej_pert = tot_pert = 0
        nc_pert = 0
        for v, _ in vecs:
            nz = np.flatnonzero(np.array([int(a) for a in v]))
            if len(nz) < 2:
                continue
            w = v.copy()
            w[nz[int(rng.integers(len(nz)))]] = 0
            tot_pert += 1
            nc_pert += not in_nc_space(k, w)
            x = np.array([float(a) for a in w])
            x /= x.sum()
            _, _, status = cone_max(k, False, fixed=x)
            rej_pert += status != 0
        out.append({"k": k, "random_trials": trials, "random_rejected_B": int(rej_b),
                    "perturbed_trials": tot_pert, "perturbed_rejected_B": int(rej_pert),
                    "perturbed_outside_nc": int(nc_pert)})
        print(f"k = {k}: Zufallsvektoren abgelehnt von (B) {rej_b}/{trials}, gestörte echte Vektoren "
              f"abgelehnt von (B) {rej_pert}/{tot_pert}, ausserhalb NC-Raum {nc_pert}/{tot_pert}")
    return out


if __name__ == "__main__":
    res = {"seed": SEED}
    res["rank_table"] = rank_table()
    res["relation_k4"] = relation_k4()
    res["kempe_system_size"] = [
        {"k": k, "equations": len(kempe_system(k)["row_type"]), "block_variables": kempe_system(k)["nb"]}
        for k in range(4, 11)]
    res["membership"] = membership()
    res["negative_controls"] = negative_controls()
    with open("../results/v4_validate.json", "w") as f:
        json.dump(res, f, indent=1)
    print("geschrieben: results/v4_validate.json")
