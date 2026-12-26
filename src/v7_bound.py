"""Untere Schranke für F(T, v) ohne Bedingung an die übrigen Grade.

Teil 1: vollständige Aufzählung aller Triangulierungen mit n <= 12 über den
        Flip-Graphen. Für jeden Knoten wird F(T, v) = c(T) / c(T - v) exakt
        bestimmt und nach dem Grad d von v getrennt minimiert.
Teil 2: Simulated Annealing auf F(T, v) ohne Gradbedingung für grössere n.
Teil 3: Turm aus Tetraedern mit je einem Ikosaeder an beiden Enden. Die Familie
        hat Minimalgrad 5 und konstantes c(T).

Schreibt results/v7_bound.json. Verglichen wird mit 2^(3-d).
"""
import json
import math
import multiprocessing as mp
import random
import time
from fractions import Fraction

from triangulations import Triangulation, icosahedron, random_triangulation
from v7_count import brute_c, count_c, find_order, frontier_counts, remove_vertex, ring_vector
from v7_lib import canonical_code

NMAX = 12
SIZES = [14, 17, 20, 24, 28]
RUNS = 8
STEPS = 12000


def total(adj, tris):
    return sum(frontier_counts(adj, find_order(adj, tris, (), 2)).values())


def neighbours(tris):
    """Isomorphieklassen, die durch einen Kantenflip erreichbar sind."""
    n = 1 + max(map(max, tris))
    out = {}
    for e in Triangulation(n, tris).edges():
        t = Triangulation(n, tris)
        if t.flip(*e):
            out.setdefault(canonical_code(t), sorted(t.tris))
    return out


def fvalues(tris):
    """Minimum von c(T) / c(T - v) und vom Anteil der fortsetzbaren Färbungen je
    Grad. Beide unterscheiden sich nur bei geradem Grad, weil zweifarbige
    Ringfärbungen zwei Fortsetzungen auf v haben."""
    n = 1 + max(map(max, tris))
    t = Triangulation(n, tris)
    c = count_c(t)
    best, share = {}, {}
    for v in range(n):
        d = t.deg(v)
        _, vec = ring_vector(t, v)
        tot = sum(vec.values())
        good = sum(a for k, a in vec.items() if max(k) <= 2)
        assert sum(a * (3 - max(k)) for k, a in vec.items() if max(k) <= 2) == c
        f = Fraction(c, tot)
        share[d] = min(share.get(d, 2), Fraction(good, tot))
        if d not in best or f < best[d][0]:
            best[d] = (f, 1)
        elif f == best[d][0]:
            best[d] = (f, best[d][1] + 1)
    return best, share


def exhaustive(pool):
    out = []
    for n in range(5, NMAX + 1):
        # Doppelpyramide über dem Kreis der Länge n - 2 als Startpunkt.
        m = n - 2
        start = [(i, (i + 1) % m, p) for i in range(m) for p in (m, m + 1)]
        t = Triangulation(n, start)
        t.check()
        known = {canonical_code(t): sorted(t.tris)}
        layer = list(known.values())
        while layer:
            new = {}
            for r in pool.imap_unordered(neighbours, layer, chunksize=4):
                for k, v in r.items():
                    if k not in known:
                        new[k] = v
            known.update(new)
            layer = list(new.values())
        best, share = {}, {}
        for r, sh in pool.imap_unordered(fvalues, list(known.values()), chunksize=16):
            for d, f in sh.items():
                share[d] = min(share.get(d, 2), f)
            for d, (f, m) in r.items():
                if d not in best or f < best[d][0]:
                    best[d] = [f, m]
                elif f == best[d][0]:
                    best[d][1] += m
        rec = {"n": n, "klassen": len(known),
               "min_F": {d: [str(best[d][0]), best[d][1]] for d in sorted(best)},
               "min_Anteil": {d: str(share[d]) for d in sorted(share)},
               "verletzt": [d for d in best if best[d][0] < Fraction(1, 2 ** (d - 3))]}
        print(rec, flush=True)
        out.append(rec)
    return out


def anneal(a):
    d, n, run = a
    rng = random.Random(f"v7-bound-{d}-{n}-{run}")
    while True:
        t = random_triangulation(n, rng)
        vs = [v for v in range(n) if t.deg(v) == d]
        if vs:
            break
    v = rng.choice(vs)

    def ev(t):
        return Fraction(count_fast(t), total(*remove_vertex(t, v)))

    val = ev(t)
    best = (val, sorted(t.tris))
    for s in range(STEPS):
        temp = 0.25 * (0.02 / 0.25) ** (s / STEPS)
        old = set(t.tris)
        moved = False
        for _ in range(rng.choice((1, 1, 2, 3))):
            u, w = rng.choice(t.edges())
            if v in (u, w) or v in t.opp[(u, w)] or min(t.deg(u), t.deg(w)) <= 3:
                continue
            moved |= t.flip(u, w)
        if not moved:
            continue
        new = ev(t)
        if new <= val or rng.random() < math.exp(-math.log(new / val) / temp):
            val = new
            if val < best[0]:
                best = (val, sorted(t.tris))
        else:
            t = Triangulation(n, old)
    t = Triangulation(n, best[1])
    t.check()
    return {"d": d, "n": n, "run": run, "min_F": str(best[0]), "wert": float(best[0]),
            "mindeg": min(t.degrees()), "tris": best[1]}


def count_fast(t):
    return frontier_counts(t.adj, find_order(t.adj, t.tris, (), 2)).get((), 0)


def tower(k):
    """Turm: Knoten i ist mit i+1, i+2, i+3 verbunden. An beide Endflächen wird
    ein Ikosaeder geklebt. Ergebnis: n = k + 18."""
    cnt = {}
    for i in range(k - 3):
        q = (i, i + 1, i + 2, i + 3)
        for f in ((q[0], q[1], q[2]), (q[0], q[1], q[3]), (q[0], q[2], q[3]), (q[1], q[2], q[3])):
            cnt[f] = cnt.get(f, 0) + 1
    tris = {f for f, c in cnt.items() if c == 1}
    n = k
    for face in ((0, 1, 2), (k - 3, k - 2, k - 1)):
        tris.discard(face)
        lab = {0: face[0], 1: face[1], 2: face[2]}
        for x in range(3, 12):
            lab[x] = n
            n += 1
        tris |= {tuple(sorted(lab[x] for x in t)) for t in icosahedron().tris if t != (0, 1, 2)}
    t = Triangulation(n, tris)
    t.check()
    return t


def main():
    t0 = time.time()
    out = {}
    with mp.Pool(18) as pool:
        out["aufzaehlung"] = exhaustive(pool)
        print(round(time.time() - t0), "s", flush=True)
        jobs = [(d, n, r) for n in reversed(SIZES) for d in (4, 5, 6, 7) for r in range(RUNS)]
        res = pool.map(anneal, jobs, chunksize=1)
    out["suche"] = sorted(res, key=lambda r: (r["d"], r["n"], r["run"]))
    for d in (4, 5, 6, 7):
        for n in SIZES:
            f = [Fraction(r["min_F"]) for r in res if r["d"] == d and r["n"] == n]
            print(d, n, "Minimum", min(f), "erreicht", f.count(min(f)), "von", len(f),
                  "Schranke", Fraction(1, 2 ** (d - 3)))
    fam = []
    for k in list(range(4, 23)) + [32, 42, 62, 82]:
        t = tower(k)
        c = count_c(t)
        if k <= 6:
            assert c == brute_c(t)
        rec = {"n": t.n, "c": c, "mindeg": min(t.degrees())}
        inner = [v for v in range(k) if t.deg(v) == 6 and 3 <= v < k - 3]
        if inner:
            v = inner[len(inner) // 2]
            adj, tris = remove_vertex(t, v)
            rec["F6"] = str(Fraction(c, total(adj, tris)))
        fam.append(rec)
    out["turm"] = fam
    print(fam)
    out["sekunden"] = round(time.time() - t0)
    json.dump(out, open("../results/v7_bound.json", "w"), separators=(",", ":"))
    print(out["sekunden"], "s")


if __name__ == "__main__":
    main()
