"""V4, Punkt 4: Pseudo-Lösungen des Kegels (P) für nicht reduzierbare Konfigurationen.

Für eine Konfiguration K ist die Seite F_K = {n in (P) : n = 0 auf Phi(K)} die Menge
der Zählvektoren, die ein hypothetischer Rest eines minimalen Gegenbeispiels haben
dürfte. Das Skript bestimmt für die Kontrollfälle Dimension, grössten und kleinsten
Träger und eine Beispiel-Lösung. Für alle nicht reduzierbaren Konfigurationen des
Zensus vergleicht es den grössten Träger mit der Restmenge der mengenbasierten
Prüfung.

Aufruf: python3 v4_pseudo.py
Ausgabe: results/v4_pseudo.json
"""
import json
import time
from fractions import Fraction
from multiprocessing import Pool

import numpy as np

from configs import d_reducible, free_completion, named_examples
from ringlib import n_types, ring_types
from v4_cone import completion_from_entry, cone_max, max_support, min_support

SEED = 20261224
CENSUS = "../results/v2_census.json"


def face_vertices(k, zero_mask, rng, with_nc=True):
    """Stichprobe von Ecken der Seite und ihre lineare Dimension.

    Jede neue Zielfunktion steht senkrecht auf der bisherigen Hülle. Enthält die
    Seite einen Punkt ausserhalb der Hülle, ist das Maximum oder das Minimum
    fast sicher ungleich 0 und liefert eine neue Richtung."""
    T = n_types(k)
    sols = []
    Q = np.zeros((0, T))
    stale = 0
    while stale < 4:
        g = rng.normal(size=T)
        g[zero_mask] = 0.0
        if len(Q):
            g -= Q.T @ (Q @ g)
        g /= np.linalg.norm(g)
        grew = False
        for sgn in (1, -1):
            val, sol, status = cone_max(k, with_nc, zero_mask=zero_mask, objective=sgn * g)
            if sol is None or sol.sum() < 0.5:
                continue
            resid = sol - (Q.T @ (Q @ sol) if len(Q) else 0)
            if np.linalg.norm(resid) > 1e-7:
                sols.append(sol)
                Q = np.vstack([Q, resid / np.linalg.norm(resid)])
                grew = True
        stale = 0 if grew else stale + 1
    return sols, len(Q)


def type_str(t):
    return "".join(str(x) for x in t)


def describe(name, comp, rng):
    k = comp.k
    types = ring_types(k)
    phi = comp.phi()
    s, rest = d_reducible(comp, phi)
    val, _, _ = cone_max(k, True, zero_mask=phi)
    info = {"name": name, "k": k, "types": len(types), "phi_size": int(phi.sum()),
            "rest_size": int(rest.sum()), "S": bool(s), "P_feasible": bool(val > 0.5)}
    if val < 0.5:
        return info
    sols, dim = face_vertices(k, phi, rng)
    supp = max_support(k, True, zero_mask=phi)
    mn = min_support(k, True, zero_mask=phi)
    centre = np.mean(sols, axis=0)
    centre /= centre.sum()
    info.update({
        "face_dimension": int(dim),
        "sampled_vertices": len(sols),
        "max_support_size": int(supp.sum()),
        "max_support_equals_rest": bool((supp == rest).all()),
        "min_support_size": int(mn[0].sum()),
        "min_support_solution": {type_str(types[t]): str(Fraction(float(mn[1][t])).limit_denominator(1000))
                                 for t in np.flatnonzero(mn[0])},
        "centre_solution": {type_str(types[t]): round(float(centre[t]), 6)
                            for t in np.flatnonzero(centre > 1e-9)},
    })
    if dim == 1:
        info["unique_solution"] = {type_str(types[t]): str(Fraction(float(sols[0][t])).limit_denominator(1000))
                                   for t in np.flatnonzero(sols[0] > 1e-9)}
    return info


def census_work(args):
    i, entry = args
    comp = completion_from_entry(entry)
    k = comp.k
    phi = comp.phi()
    s, rest = d_reducible(comp, phi)
    meth = "highs-ipm" if k >= 9 else "highs"
    try:
        supp_b = max_support(k, False, zero_mask=phi, method=meth)
    except AssertionError:
        supp_b = max_support(k, False, zero_mask=phi, method="highs-ds")
    assert not (supp_b & ~rest).any(), "Träger verlässt die Restmenge"
    rng = np.random.default_rng(SEED + i)
    dim = face_vertices(k, phi, rng, with_nc=False)[1] if k <= 8 else None
    return {"idx": i, "k": k, "n": entry["n"], "gamma": entry["gamma"], "core": entry["core"],
            "rest_size": int(rest.sum()), "max_support_size": int(supp_b.sum()),
            "face_dimension": dim}


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    out = {"seed": SEED, "named": []}
    want = ("Knoten Grad 5", "Knoten Grad 6", "Kante 5-5", "Kante 5-6", "Dreieck 5-5-5")
    for name, core, gamma in named_examples():
        if name not in want:
            continue
        info = describe(name, free_completion(core, gamma), rng)
        out["named"].append(info)
        print(f"{name}: Ring {info['k']}, Rest {info['rest_size']}, Dimension der Seite "
              f"{info.get('face_dimension')}, grösster Träger {info.get('max_support_size')}, "
              f"kleinster Träger {info.get('min_support_size')}")
        if "unique_solution" in info:
            print("   einzige Lösung:", info["unique_solution"])

    census = json.load(open(CENSUS))
    tasks = [(i, e) for i, e in enumerate(census) if not e["d_reducible"] and e["k"] <= 9]
    t0 = time.time()
    with Pool(8) as pool:
        rows = pool.map(census_work, tasks, chunksize=2)
    rows.sort(key=lambda r: r["idx"])
    smaller = [r for r in rows if r["max_support_size"] < r["rest_size"]]
    out["census_nonreducible"] = rows
    out["census_summary"] = {
        "configs": len(rows),
        "support_smaller_than_rest": len(smaller),
        "by_k": {str(k): {"configs": sum(r["k"] == k for r in rows),
                          "support_smaller_than_rest": sum(r["k"] == k for r in smaller)}
                 for k in sorted({r["k"] for r in rows})},
    }
    print(f"Zensus: {len(rows)} nicht reduzierbare Konfigurationen mit Ring <= 9, "
          f"bei {len(smaller)} ist der grösste Träger in (B) kleiner als die Restmenge "
          f"({time.time() - t0:.0f}s)")
    for k, d in out["census_summary"]["by_k"].items():
        print(f"   Ring {k}: {d['support_smaller_than_rest']} von {d['configs']}")
    with open("../results/v4_pseudo.json", "w") as f:
        json.dump(out, f, indent=1)
    print("geschrieben: results/v4_pseudo.json")
