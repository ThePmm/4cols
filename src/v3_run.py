"""V3: alle Läufe. Schreibt results/v3_reach.json und results/v3_minimal_sets.json.

Aufruf: python3 v3_run.py [K_FULL_MAX] [K_ANTI_MAX]
Vorgabe: volle Erreichbarkeit bis K = 7, Antichain bis K = 9.
"""
from __future__ import annotations

from fractions import Fraction
import heapq
import json
import random
import sys
import time

import numpy as np
from scipy.optimize import linprog

from ringlib import (apply_C, apply_E, dihedral_perms, is_consistent, mask_to_int, n_types,
                     ring_types)
from v3_core import (Antichain, all_images, antichain_reach, canon_batch, eq_mask, full_reach,
                     int_to_bool, int_to_words, keys_of, n_words, psi, successors,
                     type_multiplicity, witness)

RES = "../results"
K_FULL_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
K_ANTI_MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 9


def tstr(t):
    return "".join(str(x) for x in t)


def popcount_rows(words):
    return np.bitwise_count(words).sum(axis=-1)


# ---------------------------------------------------------------------------
# Hilfen
# ---------------------------------------------------------------------------

def minimal_of_family(keys, k):
    """Minimale Elemente einer Familie kanonischer Schlüssel unter «ein
    Diederbild liegt in». Unabhängig von der Suchreihenfolge des Antichain-Laufs."""
    arr = np.stack([int_to_bool(x, k) for x in keys])
    order = np.argsort(arr.sum(axis=1), kind="stable")
    ch = Antichain(k)
    for j in order:
        im = all_images(arr[j][None, :], k)[:, 0, :]
        s = int_to_words(keys[j], n_words(k))
        if not ch.has_subset_of(s):
            ch.add(keys[j], im)
    return set(ch.keys())


def minimal_of_family_plain(keys, k):
    """Dasselbe mit Python-Ganzzahlen und ringlib allein (Gegenprobe für kleine Familien)."""
    perms = [p for (_, _, p) in dihedral_perms(k)]
    T = n_types(k)

    def images(x):
        m = np.array([(x >> j) & 1 for j in range(T)], bool)
        out = set()
        for p in perms:
            img = np.zeros(T, bool)
            img[p] = m
            out.add(mask_to_int(img))
        return out

    imgs = {x: images(x) for x in keys}
    res = set()
    for s in keys:
        dominated = False
        for a in keys:
            if a == s:
                continue
            if any((ia & ~s) == 0 for ia in imgs[a]):
                dominated = True
                break
        if not dominated:
            res.add(s)
    return res


def full_reach_parents(K):
    """Volle Suche in Runden mit Elternzeigern. Die Runde ist die kleinste
    Anzahl von Operatoren, mit der ein Zustand erreicht wird."""
    seen = {(3, 1): None}
    frontier = [(3, 1)]
    depth = {(3, 1): 0}
    d = 0
    while frontier:
        d += 1
        nxt = []
        by_k = {}
        for (k, key) in frontier:
            by_k.setdefault(k, []).append(key)
        for k, keys in by_k.items():
            arr = np.stack([int_to_bool(x, k) for x in keys])
            for k2, op, i, idx, out in successors(arr, k, K):
                can, g = canon_batch(out, k2)
                ck = keys_of(can)
                for j in range(len(ck)):
                    st = (k2, ck[j])
                    if st not in seen:
                        seen[st] = (k, keys[idx[j]], op, i, int(g[j]))
                        depth[st] = d
                        nxt.append(st)
        frontier = nxt
    return seen, depth


def kill_search(k0, key0, K):
    """Ist die leere Menge von (k0, key0) aus mit Ring <= K erreichbar?

    Antichain-Suche vom gegebenen Start. Wegen der Monotonie genügt es, die
    minimalen Mengen zu verfolgen. Rückgabe: (bool, Anzahl expandierter Mengen)."""
    chains = {k: Antichain(k) for k in range(3, K + 1)}
    arr0 = int_to_bool(key0, k0)[None, :]
    chains[k0].add(key0, all_images(arr0, k0)[:, 0, :])
    heap = [(int(arr0.sum()), k0, key0)]
    pops = 0
    while heap:
        _, k, key = heapq.heappop(heap)
        if key not in chains[k].key_to_id:
            continue
        pops += 1
        arr = int_to_bool(key, k)[None, :]
        for k2, op, i, _, out in successors(arr, k, K):
            if not out.any():
                return True, pops
            im = all_images(out, k2)[:, 0, :]
            ints = keys_of(im)
            g = min(range(len(ints)), key=lambda j: ints[j])
            ch = chains[k2]
            if ints[g] in ch.key_to_id or ch.has_subset_of(im[g]):
                continue
            ch.remove_supersets_of(im[g])
            ch.add(ints[g], im)
            heapq.heappush(heap, (int(out.sum()), k2, ints[g]))
    return False, pops


def all_subset_orbits(k):
    """Alle nichtleeren Teilmengen der Typen bis auf Diedersymmetrie (nur k <= 5)."""
    T = n_types(k)
    masks = np.array([[(x >> j) & 1 for j in range(T)] for x in range(1, 1 << T)], bool)
    can, _ = canon_batch(masks, k)
    return sorted(set(keys_of(can)))


def orbit_images(key, k):
    im = all_images(int_to_bool(key, k)[None, :], k)[:, 0, :]
    return sorted(set(keys_of(im)))



# ---------------------------------------------------------------------------
# Lineare Relationen von Birkhoff und Lewis für den 4- und den 5-Ring
# ---------------------------------------------------------------------------

def bl_names(k):
    """Ordnet jedem Typ des 4- oder 5-Rings seinen Namen in der Relation zu.

    k = 4: a = 0101, b = 0102, c = 0121, d = 0123 mit a + d = b + c.
    k = 5: x_i ist der vierfarbige Typ mit c(i) = c(i+2), y_i der dreifarbige
    Typ mit c(i) = c(i+2) und c(i+1) = c(i+3). Es gilt
    N(y_i) = N(x_i) + N(x_{i+1}) - g mit einer von i unabhängigen Zahl g."""
    types = ring_types(k)
    if k == 4:
        return {t: n for t, n in zip(types, "abcd")}
    out = {}
    for t in types:
        eq = [i for i in range(5) if t[i] == t[(i + 2) % 5]]
        if max(t) == 3:
            out[t] = ("x", eq[0])
        else:
            i = next(i for i in eq if (i + 1) % 5 in eq)
            out[t] = ("y", i)
    return out


def bl_feasible(k, mask):
    """Gibt es einen Zählvektor N >= 0 mit Träger genau `mask`, der die
    linearen Relationen erfüllt? Notwendige Bedingung für Realisierbarkeit."""
    types = ring_types(k)
    names = bl_names(k)
    if k == 4:
        # Variablen a, b, c, d.
        col = {"a": 0, "b": 1, "c": 2, "d": 3}
        A_eq = [[1, -1, -1, 1]]
        b_eq = [0]
        bounds = [(1, None) if mask[j] else (0, 0) for j in range(4)]
        assert [col[names[t]] for t in types] == [0, 1, 2, 3]
        res = linprog(np.zeros(4), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return res.status == 0
    # Variablen x_0..x_4, g. y_i = x_i + x_{i+1} - g.
    A_ub, b_ub, A_eq, b_eq = [], [], [], []
    bounds = [(0, None)] * 5 + [(None, None)]
    for j, t in enumerate(types):
        kind, i = names[t]
        row = [0.0] * 6
        if kind == "x":
            row[i] = 1.0
        else:
            row[i] += 1.0
            row[(i + 1) % 5] += 1.0
            row[5] = -1.0
        if mask[j]:
            A_ub.append([-v for v in row])
            b_ub.append(-1.0)
        else:
            A_eq.append(row)
            b_eq.append(0.0)
    res = linprog(np.zeros(6), A_ub=A_ub or None, b_ub=b_ub or None,
                  A_eq=A_eq or None, b_eq=b_eq or None, bounds=bounds, method="highs")
    return res.status == 0


def bl_check_on_real_graphs(trials=400, seed=5):
    """Prüft die Relationen auf Zählvektoren echter Graphen."""
    from ringlib import run_ops
    rng = random.Random(seed)
    checked = {4: 0, 5: 0}
    for _ in range(trials):
        for target in (4, 5):
            ops = []
            k = 3
            for _ in range(rng.randrange(4, 30)):
                if k >= 8 or (k > 3 and rng.random() < 0.45):
                    ops.append(('C', rng.randrange(k)))
                    k -= 1
                else:
                    ops.append(('E', rng.randrange(k)))
                    k += 1
            while k > target:
                ops.append(('C', rng.randrange(k)))
                k -= 1
            while k < target:
                ops.append(('E', rng.randrange(k)))
                k += 1
            _, v = run_ops(ops, dtype=object)
            names = bl_names(target)
            types = ring_types(target)
            if target == 4:
                val = {names[t]: v[j] for j, t in enumerate(types)}
                assert val["a"] + val["d"] == val["b"] + val["c"], ops
            else:
                val = {names[t]: v[j] for j, t in enumerate(types)}
                g = {val[("x", i)] + val[("x", (i + 1) % 5)] - val[("y", i)] for i in range(5)}
                assert len(g) == 1, ops
            checked[target] += 1
    return checked

# ---------------------------------------------------------------------------
# Kandidaten für Invarianten (Punkt 8)
# ---------------------------------------------------------------------------

def prop_a(mask, k):
    """Phi enthält einen Typ mit höchstens drei Farben."""
    few = np.array([max(t) <= 2 for t in ring_types(k)], bool)
    return bool((mask & few).any())


def prop_b(mask, k):
    """Für jede Position i enthält Phi einen Typ mit c(i-1) != c(i+1)."""
    if k == 3:
        return bool(mask.any())
    return all(bool((mask & ~eq_mask(k, i)).any()) for i in range(k))


def prop_c(mask, k):
    """Phi ist nicht leer und Kempe-konsistent."""
    return bool(mask.any()) and is_consistent(k, mask)


def prop_d(mask, k):
    return prop_b(mask, k) and prop_c(mask, k)


def prop_e(mask, k):
    """Schranke von Albertson und Wilf: mindestens 3 * 2^k konkrete Ringfärbungen."""
    return int(type_multiplicity(k)[mask].sum()) >= 3 * 2 ** k


PROPS = {"a": prop_a, "b": prop_b, "c": prop_c, "d": prop_d, "e": prop_e}


def closure_test(prop, k, masks, K_E=True):
    """Zählt Mengen mit der Eigenschaft, deren Bild unter einem E_i oder C_i sie verliert."""
    out = {"with_property": 0, "E_violations": 0, "C_violations": 0,
           "C_empty": 0, "example_E": None, "example_C": None}
    types = ring_types(k)
    for m in masks:
        if not prop(m, k):
            continue
        out["with_property"] += 1
        if K_E:
            for i in range(k):
                img = apply_E(m, k, i)
                if not prop(img, k + 1):
                    out["E_violations"] += 1
                    if out["example_E"] is None:
                        out["example_E"] = {"set": [tstr(types[t]) for t in np.flatnonzero(m)],
                                            "i": i,
                                            "image": [tstr(ring_types(k + 1)[t])
                                                      for t in np.flatnonzero(img)]}
                    break
        if k >= 4:
            for i in range(k):
                img = apply_C(m, k, i)
                if not prop(img, k - 1):
                    out["C_violations"] += 1
                    if not img.any():
                        out["C_empty"] += 1
                    if out["example_C"] is None or (not img.any() and out["example_C"]["image"]):
                        out["example_C"] = {"set": [tstr(types[t]) for t in np.flatnonzero(m)],
                                            "i": i,
                                            "image": [tstr(ring_types(k - 1)[t])
                                                      for t in np.flatnonzero(img)]}
                    break
    return out


# ---------------------------------------------------------------------------
# Hauptlauf
# ---------------------------------------------------------------------------

def main():
    t_all = time.time()
    R = {"params": {"K_FULL_MAX": K_FULL_MAX, "K_ANTI_MAX": K_ANTI_MAX},
         "types_per_k": {k: n_types(k) for k in range(3, K_ANTI_MAX + 1)}}

    # --- 1. volle Erreichbarkeit -------------------------------------------
    full = {}
    R["full"] = {}
    R["full_strict"] = {}
    for K in range(4, K_FULL_MAX + 1):
        seen, st = full_reach(K)
        full[K] = seen
        R["full"][K] = {"counts": {k: len(s) for k, s in seen.items()}, **st}
        seen_s, st_s = full_reach(K, strict=True)
        same_min = all(
            minimal_of_family(sorted(seen[k]), k) == minimal_of_family(sorted(seen_s[k]), k)
            for k in range(3, K + 1))
        R["full_strict"][K] = {"counts": {k: len(s) for k, s in seen_s.items()},
                               "subset_of_full": all(seen_s[k] <= seen[k] for k in seen),
                               "same_minimal_sets": same_min, **st_s}
        print(f"1. voll K={K}: {R['full'][K]['counts']}  strikt: {R['full_strict'][K]['counts']}"
              f"  gleiche Minima: {same_min}", flush=True)

    # --- 2. Antichain --------------------------------------------------------
    anti = {}
    parents = {}
    R["antichain"] = {}
    for K in range(4, K_ANTI_MAX + 1):
        chains, par, st = antichain_reach(K)
        anti[K] = {k: set(c.keys()) for k, c in chains.items()}
        parents[K] = par
        R["antichain"][K] = {"counts": {k: len(c.elems) for k, c in chains.items()}, **st}
        print(f"2. Antichain K={K}: {R['antichain'][K]['counts']}  {st['seconds']:.1f}s", flush=True)
    R["antichain_check"] = {}
    for K in range(4, K_FULL_MAX + 1):
        ok = all(minimal_of_family(sorted(full[K][k]), k) == anti[K][k] for k in range(3, K + 1))
        ok_plain = None
        if K <= 6:
            ok_plain = all(minimal_of_family_plain(sorted(full[K][k]), k) == anti[K][k]
                           for k in range(3, K + 1))
        R["antichain_check"][K] = {"equals_minima_of_full": ok, "equals_plain_python": ok_plain}
        print(f"   Gegenprobe K={K}: {ok} {ok_plain}", flush=True)

    # --- 3. Stabilisierung ---------------------------------------------------
    R["stabilisation"] = {}
    for k in range(4, K_ANTI_MAX + 1):
        rows = []
        prev = None
        for K in range(max(k, 4), K_ANTI_MAX + 1):
            cur = anti[K][k]
            row = {"K": K, "minimal": len(cur),
                   "full": len(full[K][k]) if K in full else None}
            if prev is not None:
                row["kept"] = len(cur & prev)
                row["new"] = len(cur - prev)
                row["dropped"] = len(prev - cur)
            rows.append(row)
            prev = cur
        R["stabilisation"][k] = rows

    # --- 4. Paarweise Schnitte ----------------------------------------------
    R["pairwise"] = {}
    K = K_ANTI_MAX
    for k in range(4, K + 1):
        keys = sorted(anti[K][k])
        W = n_words(k)
        reps = np.stack([int_to_words(x, W) for x in keys])
        imgs = np.concatenate([all_images(int_to_bool(x, k)[None, :], k)[:, 0, :] for x in keys])
        mn = None
        viol = 0
        hist = {}
        for a in reps:
            pc = popcount_rows(imgs & a)
            m = int(pc.min())
            viol += int((pc == 0).sum())
            mn = m if mn is None else min(mn, m)
            hist[m] = hist.get(m, 0) + 1
        R["pairwise"][k] = {"K": K, "sets": len(keys), "image_rows": int(len(imgs)),
                            "min_intersection": mn, "violations": viol,
                            "sets_by_own_min": dict(sorted(hist.items()))}
        print(f"4. k={k}: kleinster Schnitt {mn}, Verletzungen {viol}", flush=True)

    # --- 5. Echte gegen Pseudo-Objekte --------------------------------------
    R["bl_relation_checked_graphs"] = bl_check_on_real_graphs()
    R["classes"] = {}
    Kf = K_FULL_MAX
    for k in (4, 5):
        orbs = all_subset_orbits(k)
        cons = [x for x in orbs if is_consistent(k, int_to_bool(x, k))]
        real = set(full[Kf][k])
        real_by_K = {K2: len(full[K2][k]) for K2 in full if K2 >= k}
        min_imgs = np.concatenate([all_images(int_to_bool(x, k)[None, :], k)[:, 0, :]
                                   for x in sorted(anti[K_ANTI_MAX][k])])
        W = n_words(k)
        rows = []
        for x in cons:
            xw = int_to_words(x, W)
            disjoint = bool((popcount_rows(min_imgs & xw) == 0).any())
            # Enthält x ein Bild einer minimalen realisierbaren Menge, kann wegen der
            # Monotonie keine Operatorfolge x leeren.
            contains = bool(((min_imgs & ~xw) == 0).all(axis=1).any())
            killed_at = None
            for K2 in range(max(k, 4), K_ANTI_MAX):
                if kill_search(k, x, K2)[0]:
                    killed_at = K2
                    break
            rows.append({"key": x, "size": int(int_to_bool(x, k).sum()),
                         "linear_ok": bool(bl_feasible(k, int_to_bool(x, k))),
                         "realizable": x in real, "disjoint_from_realizable": disjoint,
                         "contains_realizable": contains,
                         "killed_at_K": killed_at,
                         "types": [tstr(ring_types(k)[t]) for t in np.flatnonzero(int_to_bool(x, k))]})
        n_real = sum(r["realizable"] for r in rows)
        n_pseudo = sum(r["disjoint_from_realizable"] for r in rows)
        n_killed = sum(r["killed_at_K"] is not None for r in rows)
        n_open = sum((not r["realizable"]) and (not r["disjoint_from_realizable"])
                     and r["killed_at_K"] is None for r in rows)
        R["classes"][k] = {
            "all_nonempty_orbits": len(orbs), "consistent_orbits": len(cons),
            "realizable_orbits": n_real, "realizable_all_consistent": real <= set(cons),
            "realizable_by_K": real_by_K,
            "pseudo_disjoint": n_pseudo, "killed_within_ring_bound": n_killed,
            "kill_bound_tested": K_ANTI_MAX - 1,
            "killed_by_K": {K2: sum(r["killed_at_K"] == K2 for r in rows)
                            for K2 in range(max(k, 4), K_ANTI_MAX)},
            "disjoint_equals_killed": all(r["disjoint_from_realizable"] == (r["killed_at_K"] is not None)
                                          for r in rows),
            "realizable_and_killed": sum(r["realizable"] and r["killed_at_K"] is not None for r in rows),
            "undecided": n_open,
            "undecided_superset_of_realizable": sum(
                r["contains_realizable"] for r in rows if (not r["realizable"])
                and (not r["disjoint_from_realizable"]) and r["killed_at_K"] is None),
            "realizable_contains_minimal": all(r["contains_realizable"] for r in rows
                                               if r["realizable"]),
            "pseudo_contains_minimal": sum(r["contains_realizable"] for r in rows
                                           if r["disjoint_from_realizable"]),
            "consistent_linear_ok": sum(r["linear_ok"] for r in rows),
            "realizable_linear_ok": sum(r["linear_ok"] for r in rows if r["realizable"]),
            "pseudo_linear_ok": sum(r["linear_ok"] for r in rows if r["disjoint_from_realizable"]),
            "undecided_linear_ok": sum(r["linear_ok"] for r in rows if (not r["realizable"])
                                       and (not r["disjoint_from_realizable"])
                                       and r["killed_at_K"] is None),
            "undecided_sets": [r["types"] for r in rows if (not r["realizable"])
                               and (not r["disjoint_from_realizable"]) and r["killed_at_K"] is None],
            "sets": rows}
        print(f"5. k={k}: Bahnen {len(orbs)}, konsistent {len(cons)}, realisierbar {n_real}, "
              f"disjunkt {n_pseudo}, tötbar {n_killed}, offen {n_open}", flush=True)

    # --- 6. Mehrheitsmass ----------------------------------------------------
    R["majority"] = {}
    for k in range(4, K_ANTI_MAX + 1):
        keys = sorted(anti[K_ANTI_MAX][k])
        T = n_types(k)
        # Das Mass darf diederinvariant gewählt werden (Mittelung erhält das Minimum).
        orbit_of = -np.ones(T, int)
        n_orb = 0
        perms = [p for (_, _, p) in dihedral_perms(k)]
        for t in range(T):
            if orbit_of[t] < 0:
                for p in perms:
                    orbit_of[p[t]] = n_orb
                n_orb += 1
        sizes = np.bincount(orbit_of, minlength=n_orb)
        A = np.zeros((len(keys), n_orb + 1))
        for r, x in enumerate(keys):
            m = int_to_bool(x, k)
            A[r, :n_orb] = -np.bincount(orbit_of[m], minlength=n_orb)
            A[r, n_orb] = 1.0
        c = np.zeros(n_orb + 1)
        c[n_orb] = -1.0
        Aeq = np.concatenate([sizes, [0]])[None, :].astype(float)
        res = linprog(c, A_ub=A, b_ub=np.zeros(len(keys)), A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * n_orb + [(None, None)], method="highs")
        v = float(-res.fun)
        fr = Fraction(v).limit_denominator(1000)
        R["majority"][k] = {"v": v, "fraction_guess": f"{fr.numerator}/{fr.denominator}",
                            "fraction_error": abs(float(fr) - v),
                            "minimal_sets": len(keys), "type_orbits": int(n_orb),
                            "status": res.message}
        print(f"6. k={k}: v = {v:.6f} (ungefähr {fr})", flush=True)

    # --- 7. Zeugen -----------------------------------------------------------
    R["witness_check"] = {}
    rng = random.Random(3)
    K = K_ANTI_MAX
    replay_ok = 0
    replay_n = 0
    brute = []
    for k in range(4, K + 1):
        for key in sorted(anti[K][k]):
            g, steps = witness(parents[K], k, key)
            # Wiedergabe der Schritte mit den Tabellen aus ringlib.
            m = np.ones(1, bool)
            kk = 3
            for (op, i, f, r) in steps:
                if op == 'E':
                    m = apply_E(m, kk, i)
                    kk += 1
                else:
                    m = apply_C(m, kk, i)
                    kk -= 1
                idx = next(j for j, (ff, rr, _) in enumerate(dihedral_perms(kk)) if (ff, rr) == (f, r))
                img = np.zeros_like(m)
                img[dihedral_perms(kk)[idx][2]] = m
                m = img
            replay_n += 1
            replay_ok += int(mask_to_int(m) == key and kk == k)
            if k <= 8 and len(g.interior()) <= 12:
                brute.append((k, key))
    rng.shuffle(brute)
    bf_ok = 0
    bf_n = 0
    for (k, key) in brute[:60]:
        g, _ = witness(parents[K], k, key)
        bf_n += 1
        bf_ok += int(mask_to_int(g.nvec() > 0) == key)
    R["witness_check"] = {"replay_checked": replay_n, "replay_ok": replay_ok,
                          "bruteforce_checked": bf_n, "bruteforce_ok": bf_ok}
    print(f"7. Zeugen: Wiedergabe {replay_ok}/{replay_n}, Brute-Force {bf_ok}/{bf_n}", flush=True)

    # Kürzeste Zeugen für k <= 6 aus der vollen Suche.
    Kw = min(K_FULL_MAX, 7)
    seenp, depth = full_reach_parents(Kw)
    assert {k: sum(1 for (kk, _) in seenp if kk == k) for k in range(3, Kw + 1)} == \
        R["full"][Kw]["counts"]
    M = {"K_witness": Kw, "K_minimal": K_ANTI_MAX, "sets": {}}
    for k in range(3, min(Kw, 7) + 1):
        lst = []
        for key in sorted(anti[K_ANTI_MAX][k]):
            m = int_to_bool(key, k)
            entry = {"key": str(key), "size": int(m.sum()), "types_total": n_types(k),
                     "types": [tstr(ring_types(k)[t]) for t in np.flatnonzero(m)],
                     "consistent": is_consistent(k, m)}
            # Kürzester Zeuge aus der vollen Suche, sonst der Zeuge des Antichain-Laufs.
            shortest = (k, key) in seenp
            g, steps = witness(seenp if shortest else parents[K_ANTI_MAX], k, key)
            entry.update({"ops": steps, "n_ops": len(steps), "shortest": shortest,
                          "vertices": g.n, "interior": len(g.interior()),
                          "multi_edge": g.multi,
                          "bruteforce_ok": bool(mask_to_int(g.nvec() > 0) == key)})
            if shortest:
                assert len(steps) == depth[(k, key)]
            lst.append(entry)
        M["sets"][k] = lst
    with open(f"{RES}/v3_minimal_sets.json", "w") as f:
        json.dump(M, f, indent=1)
    R["witness_shortest"] = {
        k: {"sets": len(v), "with_witness": sum("ops" in e for e in v),
            "shortest": sum(e.get("shortest", False) for e in v),
            "interior_counts": sorted(e.get("interior", 0) for e in v),
            "multi_edge": sum(e.get("multi_edge", False) for e in v),
            "bruteforce_ok": sum(e.get("bruteforce_ok", False) for e in v),
            "max_interior": max((e.get("interior", 0) for e in v), default=0),
            "max_ops": max((e.get("n_ops", 0) for e in v), default=0),
            "sizes": sorted(e["size"] for e in v)}
        for k, v in M["sets"].items()}
    print("7. kürzeste Zeugen:", {k: (v["sets"], v["with_witness"], v["multi_edge"], v["bruteforce_ok"])
                                  for k, v in R["witness_shortest"].items()}, flush=True)

    # Dichte der minimalen Mengen.
    R["density"] = {}
    for k in range(3, K_ANTI_MAX + 1):
        sz = sorted(int(int_to_bool(x, k).sum()) for x in anti[K_ANTI_MAX][k])
        ps_ = sorted(psi(x, k) for x in anti[K_ANTI_MAX][k])
        R["density"][k] = {"types": n_types(k), "sizes": sz, "min": sz[0], "max": sz[-1],
                           "two_pow_k_minus_3": 2 ** (k - 3),
                           "sets_of_min_size": sz.count(sz[0]),
                           # Albertson und Wilf: Anzahl zulässiger Randfärbungen >= 3 * 2^k.
                           "psi_min": ps_[0], "psi_bound": 3 * 2 ** k,
                           "sets_with_psi_min": ps_.count(ps_[0]),
                           "sets_below_bound": sum(p < 3 * 2 ** k for p in ps_)}

    # --- 8. Kandidaten für Invarianten --------------------------------------
    R["candidates"] = {}
    # Gültigkeit auf den minimalen Mengen (a und b vererben sich auf Obermengen)
    # und auf allen erreichbaren Mengen der vollen Suche.
    for name, prop in PROPS.items():
        holds_min = all(prop(int_to_bool(x, k), k)
                        for k in range(3, K_ANTI_MAX + 1) for x in anti[K_ANTI_MAX][k])
        holds_full = all(prop(int_to_bool(x, k), k)
                         for k in range(3, K_FULL_MAX + 1) for x in full[K_FULL_MAX][k])
        R["candidates"][name] = {"holds_on_minimal_sets": holds_min,
                                 "holds_on_all_reachable_full": holds_full, "closure": {}}
    for k in (4, 5):
        T = n_types(k)
        masks = [np.array([(x >> j) & 1 for j in range(T)], bool) for x in range(1, 1 << T)]
        for name, prop in PROPS.items():
            R["candidates"][name]["closure"][k] = {"scope": "alle nichtleeren Teilmengen",
                                                   "tested": len(masks),
                                                   **closure_test(prop, k, masks)}
    # k = 6: Stichprobe (grösste konsistente Teilmengen zufälliger Mengen und zufällige Mengen).
    rng2 = np.random.default_rng(11)
    T = n_types(6)
    from ringlib import largest_consistent_subset
    sample = []
    for p in (0.3, 0.5, 0.7, 0.85):
        for _ in range(200):
            m = rng2.random(T) < p
            sample.append(m)
            sample.append(largest_consistent_subset(6, m))
    sample = [m for m in sample if m.any()]
    for name, prop in PROPS.items():
        R["candidates"][name]["closure"][6] = {"scope": "Stichprobe", "tested": len(sample),
                                               **closure_test(prop, 6, sample)}
    for name in PROPS:
        cl = R["candidates"][name]["closure"]
        print(f"8. Kandidat {name}: gilt minimal {R['candidates'][name]['holds_on_minimal_sets']}, "
              + ", ".join(f"k={k}: {cl[k]['with_property']} Mengen, E-Verl. {cl[k]['E_violations']}, "
                          f"C-Verl. {cl[k]['C_violations']} (leer {cl[k]['C_empty']})" for k in cl),
              flush=True)

    # Der Weg, auf dem die fünf vierfarbigen Typen des 5-Rings sterben.
    k = 5
    X = np.array([max(t) == 3 for t in ring_types(5)], bool)
    path = []
    m = X
    kk = 5
    for (op, i) in (('E', 0), ('C', 2), ('C', 2), ('C', 2)):
        m = apply_E(m, kk, i) if op == 'E' else apply_C(m, kk, i)
        kk += 1 if op == 'E' else -1
        path.append({"op": op, "i": i, "k": kk, "size": int(m.sum()),
                     "a": prop_a(m, kk), "b": prop_b(m, kk), "c": prop_c(m, kk),
                     "consistent": is_consistent(kk, m)})
    R["x5_path"] = {"start": {"size": int(X.sum()), "a": prop_a(X, 5), "b": prop_b(X, 5),
                              "c": prop_c(X, 5)}, "steps": path}
    print("8. Weg der Menge X:", path, flush=True)

    R["seconds_total"] = time.time() - t_all
    with open(f"{RES}/v3_reach.json", "w") as f:
        json.dump(R, f, indent=1, default=int)
    print(f"fertig in {R['seconds_total']:.1f}s")


if __name__ == "__main__":
    main()
