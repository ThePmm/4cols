"""V6: Reduzierbarkeit ganzer Scheiben in Triangulierungen mit Minimalgrad 5.

Der Versuch schneidet aus zufälligen Triangulierungen Scheiben H aus (eine
zusammenhängende Knotenmenge S samt aller anliegenden Dreiecke) und fragt, ob H
als Ganzes D-reduzierbar ist: Trifft Phi(H) jede nichtleere Kempe-konsistente
Menge von Ringfärbungen, kann H in keinem minimalen Gegenbeispiel liegen.

Phi(H) wird über eine Schälfolge berechnet. Die Scheibe wird dazu Dreieck für
Dreieck aufgebaut, und die Operatoren aus ringlib liefern den Zählvektor.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import random
import time

import numpy as np

from ringlib import apply_C, apply_E, kempe_orbits, largest_consistent_subset, ring_types
from triangulations import random_min5

K_REPORT_MAX = 11     # grösster Ring, für den die Kempe-Hülle gerechnet wird
K_WORK_MAX = 12       # grösster Zwischenring beim Schälen


def disk_of(t, S):
    """Scheibe aus allen Dreiecken, die S berühren.

    Rückgabe (ring, tris) oder None, wenn der Rand kein einfacher Kreis ist."""
    S = set(S)
    tris = [tr for tr in t.tris if any(v in S for v in tr)]
    cnt = {}
    for a, b, c in tris:
        for e in ((a, b), (a, c), (b, c)):
            e = (min(e), max(e))
            cnt[e] = cnt.get(e, 0) + 1
    bedges = [e for e, m in cnt.items() if m == 1]
    nb = {}
    for u, v in bedges:
        nb.setdefault(u, []).append(v)
        nb.setdefault(v, []).append(u)
    if not bedges or any(len(x) != 2 for x in nb.values()):
        return None
    if any(v in S for v in nb):
        return None
    start = bedges[0][0]
    ring = [start]
    prev, cur = None, start
    while True:
        nx = [x for x in nb[cur] if x != prev]
        nxt = nx[0]
        if nxt == start:
            break
        ring.append(nxt)
        prev, cur = cur, nxt
        if len(ring) > len(nb):
            return None
    if len(ring) != len(nb):
        return None           # Rand zerfällt in mehrere Kreise
    verts = {v for tr in tris for v in tr}
    if len(verts) - len(cnt) + len(tris) != 1:
        return None           # keine Scheibe
    if verts != S | set(ring):
        return None
    return ring, tris


def shelling_ops(ring_target, tris):
    """Schälfolge für eine triangulierte Scheibe.

    Baut die Scheibe von einem Dreieck aus auf. C-Schritte haben Vorrang, damit
    der Zwischenring kurz bleibt. Rückgabe (ops, ring) mit dem Endring in der
    Reihenfolge, die die Operatoren erzeugen, oder None bei zu langem Zwischenring."""
    across = {}
    for tr in tris:
        a, b, c = tr
        for u, v, w in ((a, b, c), (a, c, b), (b, c, a)):
            across.setdefault((min(u, v), max(u, v)), []).append((w, tr))
    # Start an einem Dreieck, das den Zielring berührt, damit die Front durchläuft.
    rs = set(ring_target)
    start = next((tr for tr in tris if sum(v in rs for v in tr) >= 2), tris[0])
    used = {start}
    ring = list(start)
    inside = set(start)
    ops = []
    total = len(tris)
    while len(used) < total:
        k = len(ring)
        move = None
        e_moves = []
        for i in range(k):
            u, v = ring[i], ring[(i + 1) % k]
            for w, tr in across[(min(u, v), max(u, v))]:
                if tr in used:
                    continue
                if w == ring[(i + 2) % k] and k >= 4:
                    move = ('C', (i + 1) % k, tr)
                elif w == ring[i - 1] and k >= 4:
                    move = ('C', i, tr)
                elif w not in inside:
                    e_moves.append(('E', i, tr, w))
            if move:
                break
        if move:
            _, i, tr = move
            ops.append(('C', i))
            ring.pop(i)
            used.add(tr)
            continue
        if not e_moves:
            return None
        if k >= K_WORK_MAX:
            return None
        # E-Schritt bevorzugen, dessen neuer Knoten viele Nachbarn in der Scheibe hat.
        _, i, tr, w = e_moves[0]
        ops.append(('E', i))
        ring.insert(i + 1, w)
        inside.add(w)
        used.add(tr)
    return ops, ring


def phi_from_ops(ops):
    v = np.ones(1, dtype=np.float64)
    k = 3
    for op, i in ops:
        if op == 'E':
            v = apply_E(v, k, i)
            k += 1
        else:
            v = apply_C(v, k, i)
            k -= 1
    return k, v > 0


def analyse_disk(t, S):
    d = disk_of(t, S)
    if d is None:
        return None
    ring, tris = d
    k = len(ring)
    if k < 4 or k > K_REPORT_MAX:
        return None
    sh = shelling_ops(ring, tris)
    if sh is None:
        return None
    ops, ring2 = sh
    assert sorted(ring2) == sorted(ring)
    k2, phi = phi_from_ops(ops)
    assert k2 == k
    rest = largest_consistent_subset(k, ~phi)
    degs = sorted(t.deg(v) for v in S)
    rs = set(ring)
    legs = [sum(1 for u in t.adj[v] if u in rs) for v in S]
    return {
        "max_legs": max(legs),
        "k": k,
        "n_int": len(S),
        "phi": int(phi.sum()),
        "types": int(len(phi)),
        "d_reducible": bool(not rest.any()),
        "rest": int(rest.sum()),
        "deg5": degs.count(5),
        "deg6": degs.count(6),
        "deg7p": sum(1 for x in degs if x >= 7),
        "ops": ops,
    }


def selftest(rng, trials=40):
    """Vergleicht Phi aus der Schälfolge mit Brute-Force auf dem expliziten Graphen."""
    done = 0
    while done < trials:
        t = random_min5(rng.choice([16, 20, 24]), rng)
        S = grow(t, rng, rng.randrange(1, 5))
        d = disk_of(t, S)
        if d is None or len(d[0]) > 7:
            continue
        ring, tris = d
        sh = shelling_ops(ring, tris)
        if sh is None:
            continue
        ops, ring2 = sh
        k, phi = phi_from_ops(ops)
        adj = {}
        for a, b, c in tris:
            for u, v in ((a, b), (a, c), (b, c)):
                adj.setdefault(u, set()).add(v)
                adj.setdefault(v, set()).add(u)
        inner = sorted(S)
        for ti, typ in enumerate(ring_types(k)):
            col = dict(zip(ring2, typ))
            ok_ring = all(col[u] != col[v] for u in ring2 for v in adj[u] if v in col)

            def rec(j):
                if j == len(inner):
                    return True
                v = inner[j]
                used = {col[u] for u in adj[v] if u in col}
                for c in range(4):
                    if c not in used:
                        col[v] = c
                        if rec(j + 1):
                            return True
                        del col[v]
                return False

            assert (ok_ring and rec(0)) == bool(phi[ti]), (ops, typ)
        done += 1
    print(f"ok  Phi aus Schälfolge stimmt mit Brute-Force überein ({trials} Scheiben)")


def grow(t, rng, size):
    """Zufällige zusammenhängende Knotenmenge, kompakt gewachsen."""
    v = rng.randrange(t.n)
    S = {v}
    while len(S) < size:
        # Kandidaten mit vielen Nachbarn in S bevorzugen, das hält die Scheibe rund.
        cand = {}
        for u in S:
            for w in t.adj[u]:
                if w not in S:
                    cand[w] = cand.get(w, 0) + 1
        if not cand:
            break
        best = max(cand.values())
        pool = [w for w, m in cand.items() if m >= best - 1]
        S.add(rng.choice(pool))
    return S


def worker(args):
    seed, n, samples = args
    rng = random.Random(seed)
    out = []
    t = random_min5(n, rng)
    for _ in range(samples):
        size = rng.randrange(2, 40)
        v = rng.randrange(t.n)
        S = {v}
        while len(S) < size:
            cand = {}
            for u in S:
                for w in t.adj[u]:
                    if w not in S:
                        cand[w] = cand.get(w, 0) + 1
            if not cand:
                break
            best = max(cand.values())
            pool = [w for w, m in cand.items() if m >= best - 1]
            S.add(rng.choice(pool))
            if len(S) < t.n - 6:
                r = analyse_disk(t, S)
                if r is not None:
                    r["n"] = n
                    r["seed"] = seed
                    out.append(r)
    return out


def main():
    rng = random.Random(11)
    selftest(rng)
    t0 = time.time()
    # Tabellen und Kempe-Bahnen im Elternprozess füllen. Mit dem Startverfahren
    # fork erben die Kindprozesse die gefüllten Caches.
    for k in range(4, K_REPORT_MAX + 1):
        kempe_orbits(k)
    print(f"Kempe-Bahnen bis Ring {K_REPORT_MAX}: {time.time() - t0:.1f} s")
    jobs = []
    seed = 1000
    for n in (14, 16, 20, 24, 30, 40, 60, 80, 120):
        for _ in range(160):
            jobs.append((seed, n, 12))
            seed += 1
    with mp.get_context("fork").Pool(16) as pool:
        res = pool.map(worker, jobs, chunksize=4)
    rows = [r for part in res for r in part]
    print(f"{len(rows)} Scheiben in {time.time() - t0:.1f} s")
    with open("../results/v6_disks.json", "w") as f:
        json.dump(rows, f)
    agg = {}
    for r in rows:
        a = agg.setdefault((r["k"], r["n_int"]), [0, 0, 0.0])
        a[0] += 1
        a[1] += r["d_reducible"]
        a[2] += r["phi"] / r["types"]
    print("k  n_int  Anzahl  Anteil D-reduzierbar  mittlerer Anteil fortsetzbarer Typen")
    for (k, n_int) in sorted(agg):
        c, d, p = agg[(k, n_int)]
        print(f"{k:2d} {n_int:5d} {c:7d} {d / c:10.3f} {p / c:10.3f}")
    # Ausnahmen: dicke Scheiben (k - n_int <= 1), die nicht D-reduzierbar sind.
    exc = [r for r in rows if not r["d_reducible"] and r["k"] - r["n_int"] <= 1]
    print(f"nicht D-reduzierbare Scheiben mit k - n_int <= 1: {len(exc)}")
    by_legs = {}
    for r in exc:
        by_legs[r["max_legs"]] = by_legs.get(r["max_legs"], 0) + 1
    print("  davon nach maximaler Zahl von Ringnachbarn eines Kernknotens:", dict(sorted(by_legs.items())))
    fat = [r for r in rows if r["k"] - r["n_int"] <= 1]
    for lim in (3, 4, 5):
        sub = [r for r in fat if r["max_legs"] <= lim]
        if sub:
            print(f"  dicke Scheiben mit höchstens {lim} Ringnachbarn je Kernknoten: {len(sub)}, "
                  f"davon D-reduzierbar {sum(r['d_reducible'] for r in sub)}")


if __name__ == "__main__":
    main()
