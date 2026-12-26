"""V9: Der Kegel der echten Zählvektoren von innen.

Die Kempe-Bedingungen beschreiben den Kegel der Zählvektoren von aussen. Dieser
Versuch nähert ihn von innen an: Er zählt echte Zählvektoren auf, behält die
Extremstrahlen ihrer konvexen Hülle und prüft, ob spätere, grössere Graphen noch
neue Strahlen liefern. Für den 5-Ring vermuten Dvořák und Lidický (2022), dass
11 Strahlen genügen.

Ablauf je Ringgrösse k:
1. Alle Zählvektoren aufzählen, die mit höchstens MAX_OPS Schritten und
   Ring <= K_CAP erreichbar sind (bis auf Diedersymmetrie).
2. Extremstrahlen bestimmen: Ein Vektor ist ein Erzeuger, wenn er nicht im Kegel
   der übrigen liegt (LP, zusammen mit allen Diederbildern).
3. Probe mit langen Zufallsfolgen: Liegt jeder weitere Zählvektor im Kegel der
   Erzeuger?
"""
from __future__ import annotations

import json
import random
import sys
import time

import numpy as np
from scipy.optimize import linprog

from ringlib import C_table, E_table, dihedral_perms, n_types, ring_types

TOL = 1e-9


def apply(v, k, op, i):
    if op == 'E':
        e = E_table(k, i)
        out = np.zeros(len(e), dtype=v.dtype)
        m = e >= 0
        out[m] = v[e[m]]
        return k + 1, out
    a, b = C_table(k, i)
    return k - 1, v[a] + v[b]


def images(v, k):
    """Alle verschiedenen Diederbilder eines Vektors."""
    out = {}
    for _, _, perm in dihedral_perms(k):
        img = np.zeros_like(v)
        img[perm] = v
        out[tuple(img)] = img
    return list(out.values())


def canon(v, k):
    return min(tuple(int(x) for x in img) for img in images(v, k))


def enumerate_vectors(max_ops, k_cap):
    """Breitensuche. Rückgabe: dict k -> Liste (Vektor, Operatorfolge), kürzeste zuerst."""
    start = np.ones(1, dtype=object)
    seen = {(3, canon(start, 3))}
    frontier = [(3, start, ())]
    found = {3: [(start, ())]}
    for _ in range(max_ops):
        nxt = []
        for k, v, ops in frontier:
            cand = [('E', i) for i in range(k)] if k < k_cap else []
            if k >= 4:
                cand += [('C', i) for i in range(k)]
            for op, i in cand:
                k2, v2 = apply(v, k, op, i)
                key = (k2, canon(v2, k2))
                if key not in seen:
                    seen.add(key)
                    ops2 = ops + ((op, i),)
                    nxt.append((k2, v2, ops2))
                    found.setdefault(k2, []).append((v2, ops2))
        frontier = nxt
    return found


def in_cone(v, gens):
    """Liegt v im Kegel der Spalten gens (Liste von float-Vektoren mit Summe 1)?"""
    if not gens:
        return False
    A = np.array(gens).T
    res = linprog(np.zeros(A.shape[1]), A_eq=A, b_eq=v, bounds=(0, None), method="highs")
    if res.status != 0:
        return False
    return bool(np.abs(A @ res.x - v).max() < TOL)


def norm(v):
    f = np.array([float(x) for x in v])
    return f / f.sum()


def extreme_rays(vectors, k):
    """Gieriges Einfügen, danach Ausdünnen. vectors: Liste (Vektor, ops).

    Rückgabe: Liste von Erzeugerklassen (Vektor, ops). Der Kegel wird stets von
    allen Diederbildern der Klassen aufgespannt."""
    classes = []
    gens = []
    for v, ops in vectors:
        if not in_cone(norm(v), gens):
            classes.append((v, ops))
            gens += [norm(x) for x in images(v, k)]
    changed = True
    while changed:
        changed = False
        for idx in range(len(classes)):
            v, _ = classes[idx]
            own = {tuple(norm(x)) for x in images(v, k)}
            rest = [g for g in gens if tuple(g) not in own]
            # Ein Bild der Klasse im Kegel der anderen Klassen heisst: Klasse ist entbehrlich.
            if in_cone(norm(v), rest):
                classes.pop(idx)
                gens = rest
                changed = True
                break
    return classes, gens


def random_vectors(k_target, n, k_cap, max_ops, rng):
    out = []
    while len(out) < n:
        k, v = 3, np.ones(1, dtype=float)
        steps = rng.randrange(20, max_ops)
        for _ in range(steps):
            if k >= k_cap or (k > 3 and rng.random() < 0.5):
                k, v = apply(v, k, 'C', rng.randrange(k))
            else:
                k, v = apply(v, k, 'E', rng.randrange(k))
            if v.max() > 1e200:
                v = v / v.max()
        while k > k_target:
            k, v = apply(v, k, 'C', rng.randrange(k))
        while k < k_target:
            k, v = apply(v, k, 'E', rng.randrange(k))
        out.append(v / v.sum())
    return out


def describe(ops):
    """Knotenzahl und innere Knoten des Zeugen."""
    n, k = 3, 3
    for op, _ in ops:
        if op == 'E':
            n += 1
            k += 1
        else:
            k -= 1
    return n, n - k


def main():
    max_ops = int(sys.argv[1]) if len(sys.argv) > 1 else 15
    k_cap = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    k_list = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [4, 5, 6, 7]
    rng = random.Random(9)
    t0 = time.time()
    found = enumerate_vectors(max_ops, k_cap)
    print(f"Aufzählung: " + ", ".join(f"k={k}: {len(v)}" for k, v in sorted(found.items()))
          + f"   ({time.time() - t0:.0f} s)", flush=True)
    out = {"max_ops": max_ops, "k_cap": k_cap, "rings": {}}
    for k in k_list:
        vecs = found.get(k, [])
        classes, gens = extreme_rays(vecs, k)
        probe = random_vectors(k, 1500, 9, 200, rng)
        outside = sum(0 if in_cone(p, gens) else 1 for p in probe)
        info = []
        for v, ops in classes:
            n, inner = describe(ops)
            supp = int(sum(1 for x in v if x))
            info.append({"ops": [list(o) for o in ops], "vertices": n, "interior": inner,
                         "support": supp, "images": len(images(v, k)),
                         "vector": [int(x) for x in v]})
        info.sort(key=lambda d: (d["interior"], d["support"]))
        out["rings"][str(k)] = {"sampled": len(vecs), "classes": len(classes), "rays": len(gens),
                                "probe": len(probe), "probe_outside": outside, "generators": info}
        print(f"k={k}: {len(vecs)} Vektoren, {len(classes)} Erzeugerklassen, {len(gens)} Strahlen, "
              f"innere Knoten der Zeugen: {sorted(d['interior'] for d in info)}, "
              f"Probe ausserhalb: {outside} von {len(probe)}   ({time.time() - t0:.0f} s)", flush=True)
    json.dump(out, open(f"../results/v9_inner_cone_{max_ops}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
