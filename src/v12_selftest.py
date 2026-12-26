"""V12: Selbsttests für Fragmente, Schlüssel und die vektorisierte Kempe-Hülle.

Aufruf: python3 v12_selftest.py
"""
import random
import time

import numpy as np

from ringlib import largest_consistent_subset, n_types
from v6_disks import phi_from_ops
from v12_frag import candidates, closure_fast, disk_key, pair_fragment, reducible_ops, type_fragment, warm
from v12_model import Model


def test_closure(rng):
    """closure_fast gegen ringlib.largest_consistent_subset auf Zufallsmengen und Scheiben."""
    n = 0
    for k in (5, 6, 7, 8, 9):
        for _ in range(40):
            dens = rng.choice([0.3, 0.6, 0.85, 0.95])
            mask = np.array([rng.random() < dens for _ in range(n_types(k))])
            assert (closure_fast(k, mask) == largest_consistent_subset(k, mask)).all()
            n += 1
    print(f"ok  vektorisierte Hülle stimmt mit ringlib überein ({n} Zufallsmengen)")


def test_known():
    """Kontrollfälle: Birkhoff-Diamant reduzierbar, Dreieck 5-5-5 und Kante 5-5 nicht."""
    fr = type_fragment(5, (5, 5, 5, 8, 8))
    key, k, ops = disk_key(fr, [0, 1, 2, 3])
    assert k == 6 and reducible_ops(ops)
    key, k, ops = disk_key(fr, [0, 1, 2])
    assert k == 6 and not reducible_ops(ops)
    key, k, ops = disk_key(fr, [0, 1])
    assert k == 6 and not reducible_ops(ops)
    key, k, ops = disk_key(fr, [0])
    assert k == 5 and not reducible_ops(ops)
    print("ok  Kontrollfälle (Birkhoff-Diamant, Dreieck 5-5-5, Kante 5-5, Knoten 5)")


def test_fragments(model, rng):
    vec = model.pattern_vectors()
    n = 0
    sizes = []
    for pi in rng.sample(range(model.nP), 400):
        fr = pair_fragment(vec[pi])
        du, dv = int(vec[pi][0]), int(vec[pi][1])
        assert fr.deg(0) == du and fr.deg(1) == dv
        # Euler: Das Fragment ist eine Scheibe.
        edges = {(min(a, b), max(a, b)) for a in fr.adj for b in fr.adj[a]}
        assert len(fr.adj) - len(edges) + len(fr.tris) == 1
        sizes.append(len(fr.adj))
        n += 1
    print(f"ok  {n} Paarfragmente: Grade stimmen, Euler-Charakteristik 1, {min(sizes)} bis {max(sizes)} Knoten")


def timing(model, rng):
    vec = model.pattern_vectors()
    for k_ring in (9, 10, 11):
        t0 = time.time()
        nc = nk = 0
        by_k = {}
        for pi in rng.sample(range(model.nP), 60):
            fr = pair_fragment(vec[pi])
            cands = candidates(fr, k_ring, exclude_within=([0] + list(fr.adj[0]), [1] + list(fr.adj[1])))
            nc += len(cands)
            for S, ring in cands:
                dk = disk_key(fr, S)
                if dk is not None and dk[2] is not None:
                    nk += 1
                    by_k.setdefault(dk[1], []).append(dk[2])
        t1 = time.time()
        print(f"Ring <= {k_ring}: {nc} Kandidaten, {nk} Scheiben in 60 Paarmustern, {t1 - t0:.1f} s")
    for k in sorted(by_k):
        ops = by_k[k][0]
        t0 = time.time()
        r = reducible_ops(ops)
        t1 = time.time()
        kk, phi = phi_from_ops(list(ops))
        t2 = time.time()
        ref = not largest_consistent_subset(kk, ~phi).any()
        t3 = time.time()
        assert r == ref
        print(f"  Ring {k}: Test {t1 - t0:.2f} s (vektorisiert), ringlib {t3 - t2:.2f} s, reduzierbar {r}")


if __name__ == "__main__":
    rng = random.Random(12)
    t0 = time.time()
    warm(11)
    print(f"Tabellen bis Ring 11: {time.time() - t0:.1f} s")
    model = Model()
    test_closure(rng)
    test_known()
    test_fragments(model, rng)
    timing(model, rng)
