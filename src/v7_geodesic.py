"""c(T) und F(T, v) für ikosaedrische Triangulierungen. Schreibt results/v7_geodesic.json.

f = 1, 2, 3 laufen direkt durch den Zähler. Für f = 4 wird die Kugel am Äquator
um einen Knoten vom Grad 5 geteilt. Beide Hälften gehen durch die antipodale
Abbildung ineinander über, deshalb genügt ein Lauf bis zum Äquator. Dasselbe
Verfahren wird an f = 2 gegen den direkten Zähler geprüft.

Aufruf: python3 v7_geodesic.py [groesstes f]
"""
import ctypes
import json
import sys
import time

import numpy as np

from triangulations import icosahedron
from v7_count import _run, brute_c, count_c, lib
from v7_lib import distances, gammas, geodesic, ring5, ring6

THREADS = 14


def half_count(f, stats):
    """c(T) für gerades f über den Zählvektor des Äquatorrings (5f Knoten)."""
    t, keys = geodesic(f)
    ico = icosahedron()
    anti_ico = {v: next(u for u, d in distances(ico, v).items() if d == 3) for v in range(12)}
    ids = {k: j for j, k in enumerate(keys)}
    anti = [ids[tuple(sorted((anti_ico[v], w) for v, w in k))] for k in keys]
    pole = ids[((0, f),)]
    d = distances(t, pole)
    m = 3 * f // 2
    top = {v for v in range(t.n) if d[v] <= m}
    adj = {v: t.adj[v] & top for v in top}
    equator = [v for v in top if d[v] == m]
    assert len(equator) == 5 * f and {anti[v] for v in equator} == set(equator)
    # Ringweise Reihenfolge ab dem Pol. Jeder Ring beginnt neben dem Start des
    # vorigen Rings, damit die Frontier höchstens einen Knoten breiter wird.
    order = [pole]
    prev = pole
    for r in range(1, m + 1):
        s = min(v for v in t.adj[prev] if d[v] == r)
        ring = [s]
        while True:
            nx = [v for v in t.adj[ring[-1]] if d[v] == r and v not in ring]
            if not nx:
                break
            if len(ring) == 1:
                # Richtung so wählen, dass der nächste Knoten am alten Start hängt,
                # falls das möglich ist.
                nx.sort(key=lambda v: (prev not in t.adj[v], v))
            ring.append(nx[0])
        assert len(ring) == 5 * min(r, f)
        order += ring
        prev = s
    front, (K, V, n) = _run(adj, order, equator, THREADS, stats, raw=True)
    assert set(front) == set(equator)
    perm = np.array([front.index(anti[v]) for v in front], dtype=np.int32)
    hi, lo = ctypes.c_uint64(), ctypes.c_uint64()
    L = lib()
    miss = L.v7_dot(K, V, ctypes.c_uint64(n), len(front), perm.ctypes.data_as(ctypes.c_void_p),
                    THREADS, ctypes.byref(hi), ctypes.byref(lo))
    stats.update(equator_states=n, miss=miss)
    L.v7_free(K)
    L.v7_free(V)
    return (hi.value << 64) + lo.value


def main():
    fmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    out = []
    for f in (1, 2, 3):
        t, _ = geodesic(f)
        t0, st = time.time(), {}
        c = count_c(t, st)
        rec = {"f": f, "n": t.n, "c": c, "stats": st}
        if f == 1:
            assert c == brute_c(t)
        if f == 2:
            st2 = {}
            rec["half"] = half_count(2, st2)
            rec["brute"] = brute_c(t)
            assert rec["half"] == c == rec["brute"]
        v5 = next(v for v in range(t.n) if t.deg(v) == 5)
        x, y = ring5(t, v5)
        assert sum(y) == c and len(set(gammas(x, y))) == 1
        rec["ring5"] = [x, y]
        # Ein Vertreter pro Abstandsprofil zu den zwölf Knoten vom Grad 5.
        reps = {}
        fives = [v for v in range(t.n) if t.deg(v) == 5]
        ds = [distances(t, s) for s in fives]
        for v in range(t.n):
            if t.deg(v) == 6:
                reps.setdefault(tuple(sorted(d[v] for d in ds)), v)
        rec["ring6"] = []
        for v in reps.values():
            good, tot, c6 = ring6(t, v)
            assert c6 == c
            rec["ring6"].append([good, tot])
        rec["sekunden"] = round(time.time() - t0, 1)
        out.append(rec)
        print(rec, flush=True)
        json.dump(out, open("../results/v7_geodesic.json", "w"), indent=1)
    if fmax >= 4:
        t0, st = time.time(), {}
        c = half_count(4, st)
        out.append({"f": 4, "n": 162, "c": c, "stats": st, "sekunden": round(time.time() - t0, 1)})
        print(out[-1], flush=True)
        json.dump(out, open("../results/v7_geodesic.json", "w"), indent=1)


if __name__ == "__main__":
    main()
