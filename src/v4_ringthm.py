"""V4, Punkt 5: Ring-Sätze im Kegel. Gibt es zwei Kegelelemente mit disjunkten Trägern?

Zwei echte Fast-Triangulierungen G und H mit gemeinsamem Ring ergeben genau dann
einen nicht 4-färbbaren Graphen, wenn die Träger von N_G und N_H disjunkt sind.
Im Kegel können solche Paare existieren. Sie zeigen, wo die Relaxation
Pseudo-Gegenbeispiele zulässt.

Teil A: MILP-Existenzprüfung im Kegel (P) für k = 4 bis 7, ohne Zusatzbedingung.
Teil B: Aufzählung der inklusionsminimalen Träger per MILP (k = 4, 5, 6) und
        Abgleich mit den Extremstrahlen aus results/v4_rays.json.
Teil C: Exakte Auswertung über die Extremstrahlen (k = 4, 5, 6) mit
        Reduzenten-Bedingung. In einem minimalen Gegenbeispiel, in dem beide
        Seiten des Rings mehr als j innere Knoten haben, muss jede Seite mit
        jeder echten Fast-Triangulierung mit höchstens j inneren Knoten
        gemeinsam färbbar sein. Stufe j fragt, ob dann noch ein disjunktes Paar
        existiert. Stufe -1 stellt keine Bedingung.
        Variante mit Kontraktionen: zusätzlich Reduzenten, die Ringknoten
        identifizieren (ohne neue Knoten).
Teil D: Paare disjunkter Extremstrahlen und ihr Bezug zu echten Zählvektoren.

Aufruf: python3 v4_ringthm.py
Ausgabe: results/v4_ringthm.json
"""
import json
import time
from math import gcd

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

from configs import free_completion, named_examples
from ringlib import apply_C, apply_E, dihedral_perms, n_types, ring_types, start_vec
from v4_cone import lp_matrices, max_support, min_support

RAYS = "../results/v4_rays.json"


def disjoint_pair(k, time_limit=300):
    """MILP: x, y im Kegel (P), Summe je 1, x_t <= z_t, y_t <= 1 - z_t, z binär.

    Ein Diederbild von y ist nicht nötig. Der Kegel ist invariant unter der
    Diedergruppe, weil das Kempe-System und der NC-Raum nur von der zyklischen
    Struktur des Rings abhängen. Mit y durchläuft auch jedes Bild von y den Kegel."""
    A, T, R, nb = lp_matrices(k, True)
    nv = T + R + nb
    tot = 2 * nv + T
    A2 = sp.block_diag([A, A]).tocsr()
    cons = [LinearConstraint(sp.hstack([A2, sp.csr_matrix((A2.shape[0], T))]).tocsr(), 0.0, 0.0)]
    rows = np.concatenate([np.zeros(T), np.ones(T)]).astype(int)
    cols = np.concatenate([np.arange(T), nv + np.arange(T)])
    cons.append(LinearConstraint(sp.csr_matrix((np.ones(2 * T), (rows, cols)), shape=(2, tot)), 1.0, 1.0))
    r = np.concatenate([np.arange(T), np.arange(T)])
    c1 = np.concatenate([np.arange(T), 2 * nv + np.arange(T)])
    cons.append(LinearConstraint(
        sp.csr_matrix((np.concatenate([np.ones(T), -np.ones(T)]), (r, c1)), shape=(T, tot)), -np.inf, 0.0))
    c2 = np.concatenate([nv + np.arange(T), 2 * nv + np.arange(T)])
    cons.append(LinearConstraint(
        sp.csr_matrix((np.ones(2 * T), (r, c2)), shape=(T, tot)), -np.inf, 1.0))
    lo = np.zeros(tot)
    hi = np.full(tot, np.inf)
    lo[T:T + R] = -np.inf
    lo[nv + T:nv + T + R] = -np.inf
    hi[2 * nv:] = 1.0
    integrality = np.zeros(tot)
    integrality[2 * nv:] = 1
    res = milp(np.zeros(tot), constraints=cons, integrality=integrality, bounds=Bounds(lo, hi),
               options={"time_limit": time_limit})
    if res.status == 2:
        return None
    assert res.status == 0, (res.status, res.message)
    x, y = res.x[:T], res.x[nv:nv + T]
    return x > 1e-9, y > 1e-9


def enumerate_minimal_supports(k, max_orbits=8):
    """Inklusionsminimale Träger des Kegels (P) per MILP mit Ausschlussschnitten.

    Nach jedem Fund werden alle Diederbilder des Trägers ausgeschlossen. Die
    Aufzählung endet, wenn das MILP unzulässig wird (vollständig) oder max_orbits
    Diederbahnen gefunden sind. Rückgabe: (Funde, Anzahl Träger, vollständig)."""
    perms = [p for _, _, p in dihedral_perms(k)]
    found = []
    cuts = []
    complete = False
    while len(found) < max_orbits:
        res = min_support(k, True, cuts=cuts)
        if res is None:
            complete = True
            break
        z = res[0]
        orbit = set()
        for p in perms:
            img = np.zeros_like(z)
            img[p] = z
            orbit.add(tuple(np.flatnonzero(img)))
        found.append((tuple(np.flatnonzero(z)), len(orbit)))
        for s in orbit:
            cut = np.zeros(len(z), dtype=bool)
            cut[list(s)] = True
            cuts.append(cut)
    return found, len(cuts), complete


def real_vectors(k, max_interior, k_cap):
    """Zählvektoren aller Fast-Triangulierungen mit Ring k und höchstens max_interior
    inneren Knoten, die sich mit Zwischenringen bis k_cap aufbauen lassen.
    Rückgabe: Liste von (Vektor, kleinste Zahl innerer Knoten)."""
    start = (3, tuple(int(x) for x in start_vec(object)))
    best = {start: 0}
    frontier = [start]
    while frontier:
        nxt = []
        for state in frontier:
            kk, vec = state
            inner = best[state]
            v = np.array(vec, dtype=object)
            moves = []
            if kk < k_cap:
                moves += [("E", i) for i in range(kk)]
            if kk >= 4 and inner < max_interior:
                moves += [("C", i) for i in range(kk)]
            for op, i in moves:
                if op == "E":
                    w, k2, inner2 = apply_E(v, kk, i), kk + 1, inner
                else:
                    w, k2, inner2 = apply_C(v, kk, i), kk - 1, inner + 1
                st = (k2, tuple(int(x) for x in w))
                if st not in best or best[st] > inner2:
                    best[st] = inner2
                    nxt.append(st)
        frontier = nxt
    return [(np.array(vec, dtype=object), inner) for (kk, vec), inner in best.items() if kk == k]


def primitive(v):
    g = 0
    for x in v:
        g = gcd(g, int(x))
    return tuple(int(x) // g for x in v)


def pair_with_reducers(rays, hit_sets, time_limit=120):
    """Exakte kombinatorische Prüfung auf den Extremstrahlen.

    Gesucht sind zwei Mengen von Strahlen X und Y, deren Trägervereinigungen
    disjunkt sind und die beide jede Menge aus hit_sets treffen. Jedes
    Kegelelement ist eine nichtnegative Kombination von Extremstrahlen, sein
    Träger ist die Vereinigung ihrer Träger. Die Prüfung ist deshalb exakt."""
    nr = len(rays)
    T = len(rays[0])
    supp = [[t for t, x in enumerate(r) if x] for r in rays]
    # Variablen: a_r, b_r (binär), u_t, v_t (binär)
    tot = 2 * nr + 2 * T
    rows, cols, vals, lo, hi = [], [], [], [], []
    nrow = 0

    def add(entries, lb, ub):
        nonlocal nrow
        for c, v in entries:
            rows.append(nrow)
            cols.append(c)
            vals.append(v)
        lo.append(lb)
        hi.append(ub)
        nrow += 1

    for r in range(nr):
        for t in supp[r]:
            add([(r, 1), (2 * nr + t, -1)], -np.inf, 0)             # a_r <= u_t
            add([(nr + r, 1), (2 * nr + T + t, -1)], -np.inf, 0)    # b_r <= v_t
    for t in range(T):
        add([(2 * nr + t, 1), (2 * nr + T + t, 1)], -np.inf, 1)     # u_t + v_t <= 1
    add([(r, 1) for r in range(nr)], 1, np.inf)
    add([(nr + r, 1) for r in range(nr)], 1, np.inf)
    for s in hit_sets:
        touching = [r for r in range(nr) if any(t in s for t in supp[r])]
        add([(r, 1) for r in touching], 1, np.inf)
        add([(nr + r, 1) for r in touching], 1, np.inf)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nrow, tot))
    res = milp(np.zeros(tot), constraints=[LinearConstraint(A, lo, hi)], integrality=np.ones(tot),
               bounds=Bounds(np.zeros(tot), np.ones(tot)), options={"time_limit": time_limit})
    if res.status == 2:
        return None
    assert res.status == 0, (res.status, res.message)
    xa = [r for r in range(nr) if res.x[r] > 0.5]
    xb = [r for r in range(nr) if res.x[nr + r] > 0.5]
    sa = sorted({t for r in xa for t in supp[r]})
    sb = sorted({t for r in xb for t in supp[r]})
    assert not set(sa) & set(sb)
    return sa, sb


def polygon_triangulations(verts):
    """Alle Triangulierungen des Polygons mit den Ecken verts, je als Liste von Diagonalen."""
    if len(verts) < 4:
        return [[]]
    out = []
    a, b = verts[0], verts[-1]
    for j in range(1, len(verts) - 1):
        left = polygon_triangulations(verts[: j + 1])
        right = polygon_triangulations(verts[j:])
        extra = []
        if j > 1:
            extra.append((a, verts[j]))
        if j < len(verts) - 2:
            extra.append((verts[j], b))
        for l in left:
            for r in right:
                out.append(l + r + extra)
    return out


def contraction_hit_sets(k):
    """Trägermengen von Reduzenten ohne neue Knoten, mit Identifikation von Ringknoten.

    Jede Diagonale einer Triangulierung des Ring-Polygons wird entweder zur Kante
    (Farben verschieden) oder zur Identifikation (Farben gleich). Der Rest G des
    minimalen Gegenbeispiels bleibt mit diesen Zusätzen eben und hat weniger
    Knoten als das Gegenbeispiel, ist also 4-färbbar. Voraussetzung für die
    Identifikation: Die betroffenen Ringknoten sind in G nicht benachbart.
    Rückgabe: Liste nichtleerer Typmengen (frozenset), mindestens eine Identifikation."""
    import itertools as it
    types = ring_types(k)
    out = set()
    for diags in polygon_triangulations(list(range(k))):
        for labels in it.product((0, 1), repeat=len(diags)):
            if not any(labels):
                continue                                   # reine Sehnen: Stufe 0
            s = frozenset(i for i, t in enumerate(types)
                          if all((t[a] == t[b]) == bool(lab) for (a, b), lab in zip(diags, labels)))
            if s:
                out.add(s)
    return sorted(out, key=len)


def reducer_levels(k, rays, real, max_level, extra_hits=()):
    """Stufe j: Beide Seiten treffen den Träger jedes echten Vektors mit höchstens j inneren
    Knoten. extra_hits: weitere Mengen, die ab Stufe 0 getroffen werden müssen."""
    out = []
    types = ring_types(k)
    for j in range(-1, max_level + 1):
        hits = {frozenset(i for i, x in enumerate(v) if x) for v, inner in real if inner <= j}
        if j >= 0:
            hits |= set(extra_hits)
        hits = [s for s in hits if not any(o < s for o in hits)]      # minimale genügen
        res = pair_with_reducers(rays, hits)
        entry = {"level": j, "hit_sets": len(hits), "pair_exists": res is not None}
        if res is not None:
            entry["support_sizes"] = [len(res[0]), len(res[1])]
            entry["support_x"] = ["".join(map(str, types[t])) for t in res[0]]
            entry["support_y"] = ["".join(map(str, types[t])) for t in res[1]]
        out.append(entry)
    return out


def analyse_pairs(k, rays, real):
    """Paare von Extremstrahlen mit disjunkten Trägern und ihr Bezug zu echten Vektoren."""
    supp = [frozenset(i for i, x in enumerate(r) if x) for r in rays]
    ray_index = {tuple(r): j for j, r in enumerate(rays)}
    real_ray = {}
    for v, inner in real:
        key = primitive(v)
        if key in ray_index:
            j = ray_index[key]
            real_ray[j] = min(real_ray.get(j, 99), inner)
    pairs = [(a, b) for a in range(len(rays)) for b in range(a + 1, len(rays)) if not (supp[a] & supp[b])]
    classes = {"beide Strahlen echt": 0, "ein Strahl echt": 0, "kein Strahl echt": 0}
    for a, b in pairs:
        n_real = (a in real_ray) + (b in real_ray)
        classes[("kein Strahl echt", "ein Strahl echt", "beide Strahlen echt")[n_real]] += 1
    in_pair = {a for a, _ in pairs} | {b for _, b in pairs}
    return {"k": k, "rays": len(rays), "real_vectors": len(real),
            "rays_realised": len(real_ray),
            "rays_realised_by_interior": {str(i): sum(1 for v in real_ray.values() if v == i)
                                          for i in sorted(set(real_ray.values()))},
            "disjoint_ray_pairs": len(pairs), "rays_in_some_pair": len(in_pair),
            "pair_classes": classes}


def named_partners(k, rays):
    """Für die Kontrollfälle mit Ring k: Strahlen, die Phi(K) meiden."""
    out = []
    rayset = {tuple(r) for r in rays}
    for name, core, gamma in named_examples():
        comp = free_completion(core, gamma)
        if comp.k != k:
            continue
        nv = comp.nvec()
        phi = nv > 0
        partners = [r for r in rays if not any(x and phi[i] for i, x in enumerate(r))]
        out.append({"name": name, "phi_size": int(phi.sum()), "partner_rays": len(partners),
                    "own_vector_is_extreme_ray": bool(primitive(nv) in rayset)})
    return out


if __name__ == "__main__":
    out = {"milp_existence": [], "minimal_supports": [], "reducer_levels": {}, "pairs": [], "named": {}}
    for k in (4, 5, 6, 7):
        t0 = time.time()
        res = disjoint_pair(k)
        types = ring_types(k)
        entry = {"k": k, "exists": res is not None}
        if res is not None:
            entry["support_x"] = ["".join(map(str, types[t])) for t in np.flatnonzero(res[0])]
            entry["support_y"] = ["".join(map(str, types[t])) for t in np.flatnonzero(res[1])]
        out["milp_existence"].append(entry)
        print(f"k = {k}: disjunktes Paar im Kegel (P) {'existiert' if res is not None else 'existiert nicht'}"
              + (f" (Trägergrössen {int(res[0].sum())} und {int(res[1].sum())})" if res is not None else "")
              + f"  ({time.time() - t0:.1f}s)", flush=True)

    rays_data = {c["k"]: c for c in json.load(open(RAYS))["cones"]}
    for k in (4, 5, 6):
        t0 = time.time()
        found, total, complete = enumerate_minimal_supports(k)
        ray_supports = {tuple(i for i, x in enumerate(r) if x) for r in rays_data[k]["ray_list"]}
        minimal_from_rays = {s for s in ray_supports if not any(set(o) < set(s) for o in ray_supports)}
        all_minimal = all(s in minimal_from_rays for s, _ in found)
        agree = all_minimal and (total == len(minimal_from_rays) if complete else True)
        out["minimal_supports"].append({"k": k, "orbits": len(found), "total": total,
                                        "complete": complete, "from_rays": len(minimal_from_rays),
                                        "agree": bool(agree),
                                        "sizes": sorted(len(s) for s, _ in found)})
        print(f"k = {k}: {total} inklusionsminimale Träger in {len(found)} Diederbahnen per MILP "
              f"({'vollständig' if complete else 'nach 8 Bahnen beendet'}), "
              f"{len(minimal_from_rays)} aus den Extremstrahlen, alle MILP-Funde darunter: {all_minimal} "
              f"({time.time() - t0:.1f}s)", flush=True)

    for k, max_interior in ((4, 3), (5, 4), (6, 5)):
        t0 = time.time()
        rays = [tuple(r) for r in rays_data[k]["ray_list"]]
        real = real_vectors(k, max_interior, k + 2)
        levels = reducer_levels(k, rays, real, max_interior)
        contr = contraction_hit_sets(k)
        levels_c = reducer_levels(k, rays, real, max_interior, extra_hits=contr)
        out["reducer_levels"][str(k)] = {"real_vectors": len(real), "ring_cap": k + 2,
                                         "by_interior": {str(j): sum(1 for _, i in real if i == j)
                                                         for j in range(max_interior + 1)},
                                         "levels": levels,
                                         "contraction_hit_sets": len(contr),
                                         "levels_with_contractions": levels_c}
        txt = ", ".join(f"Stufe {e['level']}: {'ja' if e['pair_exists'] else 'nein'}" for e in levels)
        print(f"k = {k}: disjunktes Paar mit Reduzenten-Bedingung? {txt}  "
              f"({len(real)} echte Vektoren, {time.time() - t0:.1f}s)", flush=True)
        txt = ", ".join(f"Stufe {e['level']}: {'ja' if e['pair_exists'] else 'nein'}" for e in levels_c)
        print(f"   zusätzlich mit {len(contr)} Kontraktions-Reduzenten: {txt}", flush=True)
        last = levels_c[-1]
        if last["pair_exists"]:
            # Gegenprobe für das überlebende Paar der höchsten Stufe, unabhängig von den Strahlen:
            # Per LP gibt es Kegelelemente mit genau diesen Trägern, die Träger sind disjunkt und
            # treffen jeden echten Träger und jede Kontraktionsmenge.
            types = ring_types(k)
            tidx = {"".join(map(str, t)): i for i, t in enumerate(types)}
            sx = np.zeros(len(types), dtype=bool)
            sy = np.zeros(len(types), dtype=bool)
            sx[[tidx[t] for t in last["support_x"]]] = True
            sy[[tidx[t] for t in last["support_y"]]] = True
            real_hits = [np.array([int(v) > 0 for v in vec]) for vec, _ in real]
            check = {
                "disjoint": bool(not (sx & sy).any()),
                "lp_support_x_exact": bool((max_support(k, False, zero_mask=~sx) == sx).all()),
                "lp_support_y_exact": bool((max_support(k, False, zero_mask=~sy) == sy).all()),
                "x_hits_all_real": bool(all((h & sx).any() for h in real_hits)),
                "y_hits_all_real": bool(all((h & sy).any() for h in real_hits)),
                "x_hits_all_contractions": bool(all(any(sx[i] for i in c) for c in contr)),
                "y_hits_all_contractions": bool(all(any(sy[i] for i in c) for c in contr)),
                "real_vectors": len(real_hits),
            }
            out["reducer_levels"][str(k)]["verification_top_level"] = check
            print(f"   Gegenprobe für das Paar auf Stufe {last['level']}: {check}", flush=True)
        res = analyse_pairs(k, rays, real)
        out["pairs"].append(res)
        out["named"][str(k)] = named_partners(k, rays)
        print(f"   {res['disjoint_ray_pairs']} Paare disjunkter Extremstrahlen, {res['pair_classes']}, "
              f"{res['rays_realised']} von {res['rays']} Strahlen sind echte Zählvektoren "
              f"{res['rays_realised_by_interior']}", flush=True)
        for e in out["named"][str(k)]:
            print(f"   {e['name']}: {e['partner_rays']} Strahlen meiden Phi(K), "
                  f"eigener Vektor ist Extremstrahl: {e['own_vector_is_extreme_ray']}")
    with open("../results/v4_ringthm.json", "w") as f:
        json.dump(out, f, indent=1)
    print("geschrieben: results/v4_ringthm.json")
