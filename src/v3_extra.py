"""V3: Einzelläufe, getrennt vom Hauptlauf.

Aufruf:
  python3 v3_extra.py full8 [Sekunden]       volle Erreichbarkeit für K = 8 mit Zeitlimit
  python3 v3_extra.py consistent6            alle Kempe-konsistenten Mengen des 6-Rings
  python3 v3_extra.py structure              Strukturproben an den minimalen Mengen

Jeder Lauf schreibt results/v3_<name>.json. Die Antichain für K = 10 berechnet
v3_parallel.py.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time

import numpy as np

from ringlib import kempe_orbits, n_types, ring_types
from v3_core import all_images, antichain_reach, canon_batch, full_reach, int_to_bool

RES = "../results"


def run_full8(limit):
    seen, st = full_reach(8, time_limit=limit, verbose=True)
    out = {"K": 8, "time_limit": limit, "counts": {k: len(s) for k, s in seen.items()}, **st}
    json.dump(out, open(f"{RES}/v3_full8.json", "w"), indent=1, default=int)
    print(out)


# ---------------------------------------------------------------------------
# Konsistente Mengen des 6-Rings
# ---------------------------------------------------------------------------

def orbit_masks(k):
    orbs = kempe_orbits(k)
    return [[[sum(1 << u for u in orb) for orb in orbs[t][th]] for th in range(3)]
            for t in range(n_types(k))]


def lcs_int(om, cur):
    """Grösste konsistente Teilmenge, Mengen als Python-Ganzzahlen."""
    changed = True
    while changed:
        changed = False
        x = cur
        while x:
            low = x & -x
            t = low.bit_length() - 1
            x ^= low
            for th in range(3):
                if not any((o & cur) == o for o in om[t][th]):
                    cur ^= low
                    changed = True
                    break
    return cur


_OM = None


def _enum_subtree(node):
    """Zählt alle konsistenten Mengen S mit I in S in U auf (ohne die leere Menge)."""
    om = _OM
    out = []
    stack = [node]
    while stack:
        U, I = stack.pop()
        if I == U:
            if U:
                out.append(U)
            continue
        rest = U & ~I
        low = rest & -rest
        stack.append((U, I | low))
        U2 = lcs_int(om, U & ~low)
        if (I & U2) == I:
            stack.append((U2, I))
    return out


def enumerate_consistent(k, workers=12, split_depth=10):
    """Alle Kempe-konsistenten Mengen (ohne die leere Menge).

    Verzweigung über die Zugehörigkeit einzelner Typen. Ein Knoten (U, I) steht
    für alle konsistenten Mengen S mit I in S in U. Er wird nur verfolgt, wenn I
    in der grössten konsistenten Teilmenge von U liegt. Dann enthält er
    mindestens eine Lösung, die Suche hat also keine Sackgassen. Die obersten
    Ebenen des Suchbaums werden im Hauptprozess aufgeteilt, die Teilbäume laufen
    parallel."""
    global _OM
    _OM = orbit_masks(k)
    T = n_types(k)
    nodes = [(lcs_int(_OM, (1 << T) - 1), 0)]
    leaves = []
    for _ in range(split_depth):
        nxt = []
        for (U, I) in nodes:
            if I == U:
                if U:
                    leaves.append(U)
                continue
            rest = U & ~I
            low = rest & -rest
            nxt.append((U, I | low))
            U2 = lcs_int(_OM, U & ~low)
            if (I & U2) == I:
                nxt.append((U2, I))
        nodes = nxt
    if workers > 1 and len(nodes) > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_enum_subtree, nodes, chunksize=4)
    else:
        parts = [_enum_subtree(nd) for nd in nodes]
    return leaves + [x for part in parts for x in part]


def run_consistent6():
    t0 = time.time()
    k = 6
    T = n_types(k)
    sets = enumerate_consistent(k)
    t_enum = time.time() - t0
    assert len(sets) == len(set(sets))
    arr = np.array(sets, dtype=np.uint64)
    bits = ((arr[:, None] >> np.arange(T, dtype=np.uint64)[None, :]) & np.uint64(1)).astype(bool)
    can, _ = canon_batch(bits, k)
    orbits = np.unique(can[:, 0])
    print(f"{len(sets)} konsistente Mengen, {len(orbits)} Bahnen, {t_enum:.0f}s", flush=True)

    full7, _ = full_reach(7)
    real = np.array(sorted(full7[k]), dtype=np.uint64)
    is_real = np.isin(orbits, real)
    chains, _, _ = antichain_reach(9)
    minimal = sorted(chains[k].keys())
    imgs = np.unique(np.concatenate(
        [all_images(int_to_bool(x, k)[None, :], k)[:, 0, 0] for x in minimal]))
    disjoint = np.zeros(len(orbits), bool)
    for im in imgs:
        disjoint |= (orbits & im) == 0
    # Obermengen einer minimalen realisierbaren Menge kann keine Operatorfolge leeren.
    contains = np.zeros(len(orbits), bool)
    for im in imgs:
        contains |= (orbits & im) == im
    undecided = ~is_real & ~disjoint
    sizes = np.bitwise_count(orbits)
    # Bahnen, die jede einzelne Ecke überleben (Kandidat b).
    types = ring_types(k)
    neq = [sum(1 << t for t in range(T) if types[t][(i - 1) % k] != types[t][(i + 1) % k])
           for i in range(k)]
    prop_b = np.ones(len(orbits), bool)
    for m in neq:
        prop_b &= (orbits & np.uint64(m)) != 0
    out = {
        "k": k, "types": T,
        "consistent_sets": len(sets), "consistent_orbits": int(len(orbits)),
        "realizable_orbits_K7": int(is_real.sum()),
        "realizable_all_consistent": bool(np.isin(real, orbits).all()),
        "minimal_sets_used": len(minimal), "minimal_K": 9,
        "pseudo_disjoint_orbits": int(disjoint.sum()),
        "realizable_and_disjoint": int((is_real & disjoint).sum()),
        "undecided_orbits": int(undecided.sum()),
        "undecided_superset_of_realizable": int((undecided & contains).sum()),
        "undecided_other": int((undecided & ~contains).sum()),
        "realizable_contains_minimal": bool(contains[is_real].all()),
        "pseudo_contains_minimal": int((disjoint & contains).sum()),
        "size_hist_pseudo": {int(s): int((sizes[disjoint] == s).sum())
                             for s in np.unique(sizes[disjoint])},
        "size_hist_undecided_other": {int(s): int((sizes[undecided & ~contains] == s).sum())
                                      for s in np.unique(sizes[undecided & ~contains])},
        "undecided_with_prop_b": int((undecided & prop_b).sum()),
        "consistent_with_prop_b": int(prop_b.sum()),
        "pseudo_with_prop_b": int((disjoint & prop_b).sum()),
        "size_min_consistent": int(sizes.min()),
        "size_min_undecided": int(sizes[undecided].min()) if undecided.any() else None,
        "size_min_realizable": int(sizes[is_real].min()),
        "size_hist_consistent": {int(s): int((sizes == s).sum()) for s in np.unique(sizes)},
        "size_hist_undecided": {int(s): int((sizes[undecided] == s).sum())
                                for s in np.unique(sizes[undecided])},
        "size_hist_realizable": {int(s): int((sizes[is_real] == s).sum())
                                 for s in np.unique(sizes[is_real])},
        "seconds_enumeration": t_enum, "seconds_total": time.time() - t0,
    }
    json.dump(out, open(f"{RES}/v3_consistent6.json", "w"), indent=1, default=int)
    print({k2: v for k2, v in out.items() if not k2.startswith("size_hist")})


def run_structure():
    """Zwei Strukturproben an den minimalen Mengen (Ringschranke 9).

    1. Die Mengen kleinster Grösse sind genau die Mengen der triangulierten
       k-Ecke ohne innere Knoten. Diese entstehen aus dem Dreieck allein durch
       E-Schritte.
    2. Welche klassischen Konfigurationen aus configs.py haben eine minimale
       Menge als Phi(K)?"""
    import itertools

    from configs import free_completion, named_examples
    from ringlib import apply_E, canonical_mask
    from v3_core import psi

    chains, _, _ = antichain_reach(9)
    minimal = {k: set(c.keys()) for k, c in chains.items()}
    out = {"K": 9, "polygons": {}, "configs": []}
    level = {3: {1}}
    for k in range(3, 9):
        nxt = set()
        for key in level[k]:
            m = int_to_bool(key, k)
            for i in range(k):
                nxt.add(canonical_mask(apply_E(m, k, i), k + 1)[0])
        level[k + 1] = nxt
    for k in range(4, 10):
        sizes = {x: int(int_to_bool(x, k).sum()) for x in minimal[k]}
        smallest = {x for x, sz in sizes.items() if sz == min(sizes.values())}
        out["polygons"][k] = {
            "polygon_sets": len(level[k]),
            "all_polygon_sets_minimal": level[k] <= minimal[k],
            "equal_to_sets_of_min_size": level[k] == smallest,
            "min_size": min(sizes.values()), "psi": sorted({psi(x, k) for x in level[k]}),
        }
    for name, core, gamma in named_examples():
        comp = free_completion(core, gamma)
        phi = comp.phi()
        key = canonical_mask(phi, comp.k)[0]
        out["configs"].append({"name": name, "k": comp.k, "phi_size": int(phi.sum()),
                               "is_minimal_set": key in minimal[comp.k],
                               "contains_minimal_set": any(
                                   bool(((im & ~int(key)) == 0))
                                   for x in minimal[comp.k]
                                   for im in set(all_images(int_to_bool(x, comp.k)[None, :],
                                                            comp.k)[:, 0, 0].tolist()))
                               if comp.k <= 6 else None})
    # Gegenprobe der Aufzählung konsistenter Mengen für k = 4 und 5.
    from ringlib import is_consistent
    out["consistent_enumeration_check"] = {}
    for k in (4, 5):
        T = n_types(k)
        brute = {x for x in range(1, 1 << T)
                 if is_consistent(k, np.array([(x >> j) & 1 for j in range(T)], bool))}
        seq = set(enumerate_consistent(k, workers=1))
        par = set(enumerate_consistent(k, workers=4, split_depth=3))
        out["consistent_enumeration_check"][k] = {
            "brute_force": len(brute), "sequential_equal": seq == brute,
            "parallel_equal": par == brute}
    json.dump(out, open(f"{RES}/v3_structure.json", "w"), indent=1, default=int)
    print(out)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "full8":
        run_full8(float(sys.argv[2]) if len(sys.argv) > 2 else 420.0)
    elif mode == "consistent6":
        run_consistent6()
    elif mode == "structure":
        run_structure()
