"""V12: Die untere Schranke 1/6 des Modells und die Triangulierung, die sie annimmt.

Ab Ringschranke 12 besteht der Träger der Optimallösung aus dem einen Typ
(5; 5,5,8+,5,8+) und Kantenenden grosser Knoten. Diese Lösung gehört zu einer
echten Triangulierung: dem abgestumpften Würfel mit einem zusätzlichen Knoten in
jedem Achteck (24 Knoten vom Grad 5, 6 Knoten vom Grad 8).

Das Skript baut diese Triangulierung, zählt sie im Modell aus, prüft sie gegen
die Endzustände der Läufe und sucht in ihr reduzierbare Scheiben. Scheiben, die
einen Knoten vom Grad 8 enthalten, kann das Modell mit der Klasse «8+» nicht
verbieten.

Aufruf: python3 v12_floor.py
Schreibt results/v12_floor.json.
"""
from __future__ import annotations

from fractions import Fraction
import glob
import itertools
import json
import os
from types import SimpleNamespace

import numpy as np
from scipy.spatial import ConvexHull

import fastred
from triangulations import Triangulation, four_color
from v6_disks import disk_of
import v12_frag
from v12_frag import candidates, disk_key, key_of_disk, pair_fragment, type_fragment
from v12_model import Model
from v12_real import counts, oriented_links
from v12_run import key_hash, load_published

K_SEARCH = 14
SIZE_MAX = 7


def truncated_cube_kis():
    a = 2 ** 0.5 - 1
    pts = set()
    for perm in set(itertools.permutations((1.0, 1.0, a))):
        for sg in itertools.product((1, -1), repeat=3):
            pts.add(tuple(s * c for s, c in zip(sg, perm)))
    pts = sorted(pts)
    assert len(pts) == 24
    for axis in range(3):
        for s in (1, -1):
            p = [0.0, 0.0, 0.0]
            p[axis] = 1.05 * s
            pts.append(tuple(p))
    hull = ConvexHull(np.array(pts))
    t = Triangulation(len(pts), [tuple(int(x) for x in s) for s in hull.simplices])
    t.check()
    return t


def connected_sets(adj, root, size_max, allowed):
    """Alle zusammenhängenden Mengen mit `root`, höchstens size_max Knoten, nur aus `allowed`."""
    seen = set()
    out = []
    stack = [frozenset([root])]
    while stack:
        S = stack.pop()
        if S in seen:
            continue
        seen.add(S)
        out.append(S)
        if len(S) < size_max:
            for v in S:
                for w in adj[v]:
                    if w not in S and w in allowed:
                        stack.append(S | {w})
    return out


def search(t, real, root, allowed, pub, label):
    """Sucht D-reduzierbare oder veröffentlichte Scheiben um `root`."""
    res = {"sets": 0, "disks": 0, "d_reducible": 0, "published": 0, "smallest_d_reducible": None,
           "smallest_published": None, "by_ring": {}}
    seen_keys = {}
    for S in connected_sets(t.adj, root, SIZE_MAX, allowed):
        res["sets"] += 1
        d = disk_of(real, S)
        if d is None or not 4 <= len(d[0]) <= K_SEARCH:
            continue
        dk = key_of_disk(*d)
        if dk is None:
            continue
        h = key_hash(dk[0])
        if h in seen_keys:
            continue
        k = dk[1]
        red = bool(fastred.check(list(dk[2]))["d_reducible"]) if dk[2] is not None else None
        seen_keys[h] = red
        res["disks"] += 1
        a = res["by_ring"].setdefault(str(k), [0, 0])
        a[0] += 1
        degs = sorted(t.deg(v) for v in S)
        entry = {"ring": k, "size": len(S), "degrees": degs}
        if red:
            a[1] += 1
            res["d_reducible"] += 1
            best = res["smallest_d_reducible"]
            if best is None or (k, len(S)) < (best["ring"], best["size"]):
                res["smallest_d_reducible"] = entry
        if h in pub:
            res["published"] += 1
            best = res["smallest_published"]
            if best is None or (k, len(S)) < (best["ring"], best["size"]):
                res["smallest_published"] = dict(entry, source=pub[h][0])
    res["by_ring"] = dict(sorted(res["by_ring"].items(), key=lambda kv: int(kv[0])))
    print(f"{label}: {res['sets']} Mengen, {res['disks']} verschiedene Scheiben mit Ring <= {K_SEARCH}, "
          f"{res['d_reducible']} D-reduzierbar, {res['published']} in den veröffentlichten Listen")
    return res


def main():
    t = truncated_cube_kis()
    degs = t.degrees()
    out = {"n": t.n, "degree_5": degs.count(5), "degree_8": degs.count(8),
           "four_colourable": four_color(t) is not None}
    assert degs.count(5) == 24 and degs.count(8) == 6
    model = Model()
    x, y, Z, links, info = counts(model, t)
    out["types"] = {model.type_label(ti): c for ti, c in x.items()}
    Y = sum(y.values())
    charge = Fraction(sum((6 - model.types[ti][0]) * c for ti, c in x.items())) - Fraction(Y, 4)
    norm = sum(x.values()) + Y
    out["model_charge"] = str(charge)
    out["normalised_charge"] = str(charge / norm)
    print(f"Triangulierung: n = {t.n}, Typen {out['types']}, Ladung {charge}, normiert {charge / norm}")

    # Zulässigkeit in den Endzuständen: alle Typen und Paarmuster der Triangulierung sind erlaubt.
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(model.p_a, model.p_b))}
    pairs = {pidx[(min(h, h2), max(h, h2))] for (h, h2) in Z}
    out["pair_patterns"] = len(pairs)
    feas = {}
    for path in sorted(glob.glob("../results/v12_*_state_K*.npz")):
        st = np.load(path)
        ok = all(st["at"][ti] for ti in x) and all(st["ap"][pi] for pi in pairs)
        feas[os.path.basename(path)[:-4]] = bool(ok)
    out["feasible_in_final_state"] = feas
    print("zulässig in den Endzuständen:", feas)

    fastred.prepare(*range(4, K_SEARCH + 1))
    v12_frag.SHELLING = "fastred"

    # Generische Fragmente des Typs und der Paarmuster dieser Triangulierung: alle
    # zusammenhängenden Mengen kleiner Knoten, ohne den Filter Ring - |S| <= 4.
    # Ist keine D-reduzierbar, bleibt der Punkt für jede Ringschranke zulässig.
    vec = model.pattern_vectors()
    frags = [("Typ", type_fragment(*model.types[ti])) for ti in x]
    frags += [("Paarmuster", pair_fragment(vec[pi])) for pi in sorted(pairs)]
    saved = v12_frag.K_DIFF_MAX
    v12_frag.K_DIFF_MAX = 99
    gen = {"fragments": len(frags), "candidates": 0, "tested": 0, "d_reducible": 0, "largest_ring": 0}
    for name, frag in frags:
        for S, ring in candidates(frag, 18):
            gen["candidates"] += 1
            dk = disk_key(frag, S)
            if dk is None or dk[2] is None:
                continue
            gen["tested"] += 1
            gen["largest_ring"] = max(gen["largest_ring"], dk[1])
            gen["d_reducible"] += bool(fastred.check(list(dk[2]))["d_reducible"])
    v12_frag.K_DIFF_MAX = saved
    out["generic_fragments"] = gen
    print("generische Fragmente:", gen)

    # Reduzierbare Scheiben in der echten Triangulierung.
    pub = load_published()
    _, otris = oriented_links(t)
    real = SimpleNamespace(tris=otris)
    five = {v for v in range(t.n) if t.deg(v) == 5}
    root5 = min(five)
    root8 = min(v for v in range(t.n) if t.deg(v) == 8)
    out["only_degree_5"] = search(t, real, root5, five, pub, "nur Knoten vom Grad 5")
    out["with_degree_8"] = search(t, real, root8, set(range(t.n)), pub, "mit einem Knoten vom Grad 8")
    with open("../results/v12_floor.json", "w") as f:
        json.dump(out, f, indent=1)
    print("geschrieben: results/v12_floor.json")


if __name__ == "__main__":
    main()
