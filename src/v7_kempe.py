"""Quantitative Fassung des Kempe-Arguments, geprüft durch vollständige Aufzählung.

Grad 4: Jede Ringfärbung mit vier Farben geht durch genau einen Kempe-Tausch in
eine mit höchstens drei Farben über, und die Zuordnung ist injektiv. Daraus
folgt F(T, v) >= 1/2.

Grad 5: Z zählt die Färbungen von T - v mit vier Ringfarben, bei denen beide
Ketten vom Mittelknoten aus geschlossen sind (Kempe-Sackgasse). Die übrigen
Färbungen gehen in eine mit drei Ringfarben über, jedes Ziel wird höchstens
zweimal getroffen. Daraus folgt X <= 2 Y + Z.

Schreibt results/v7_kempe.json.
"""
import json
import multiprocessing as mp
import random
from collections import Counter

from triangulations import random_triangulation
from v7_count import remove_vertex
from v7_lib import canonical_code, sample


def colourings(adj, ring):
    """Alle 4-Färbungen von T - v mit fester Farbe des ersten Ringknotens und
    kanonischer Benennung auf dem Ring."""
    order = list(ring)
    while len(order) < len(adj):
        order.append(max((v for v in adj if v not in order), key=lambda v: len(adj[v] & set(order))))
    col = {}

    def rec(j, mx):
        if j == len(order):
            yield dict(col)
            return
        v = order[j]
        used = {col[u] for u in adj[v] if u in col}
        for c in range(4 if j >= len(ring) else min(3, mx + 1) + 1):
            if c not in used:
                col[v] = c
                yield from rec(j + 1, max(mx, c))
                del col[v]

    yield from rec(0, -1)


def component(adj, col, s, pair):
    comp, todo = {s}, [s]
    while todo:
        for u in adj[todo.pop()]:
            if u not in comp and col[u] in pair:
                comp.add(u)
                todo.append(u)
    return comp


def swapped(col, comp, pair):
    """Gefärbtes Bild nach dem Tausch, als Tupel über alle Knoten."""
    a, b = pair
    return tuple((b if col[v] == a else a) if v in comp else col[v] for v in sorted(col))


def analyse(t, v):
    adj, _ = remove_vertex(t, v)
    r = t.link(v)
    few = full = stuck = 0
    hits = Counter()
    # Bei höchstens drei Ringfarben ist die Zählung bis auf Farbpermutation:
    # zwei Ringfarben haben unter S_4 nur 12 Bilder und zählen deshalb halb.
    two = 0
    for col in colourings(adj, r):
        q = [col[u] for u in r]
        m = len(set(q))
        if m < 4:
            few += 1
            two += m == 2
            continue
        full += 1
        if len(r) == 4:
            comp = component(adj, col, r[0], (q[0], q[2]))
            if r[2] not in comp:
                img = swapped(col, comp, (q[0], q[2]))
            else:
                comp = component(adj, col, r[1], (q[1], q[3]))
                assert r[3] not in comp
                img = swapped(col, comp, (q[1], q[3]))
        else:
            i = next(i for i in range(5) if q[i] == q[(i + 2) % 5])
            mid = r[(i + 1) % 5]
            for j in ((i + 3) % 5, (i + 4) % 5):
                pair = (col[mid], q[j])
                comp = component(adj, col, mid, pair)
                if r[j] not in comp:
                    img = swapped(col, comp, pair)
                    break
            else:
                stuck += 1
                continue
        # Bild auf kanonische Farbnamen bringen, damit Vielfachheiten stimmen.
        names = {}
        pos = {u: k for k, u in enumerate(sorted(col))}
        for u in r:
            names.setdefault(img[pos[u]], len(names))
        for c in range(4):
            names.setdefault(c, len(names))
        hits[tuple(names[c] for c in img)] += 1
    return {"d": len(r), "wenige": few - two / 2, "vier": full, "sackgasse": stuck,
            "max_treffer": max(hits.values(), default=0)}


def job(a):
    kind, n, i = a
    t = sample(n, i) if kind == "min5" else random_triangulation(n, random.Random(f"v7-kempe-{n}-{i}"))
    return kind, n, canonical_code(t), [analyse(t, v) for v in range(n) if t.deg(v) in (4, 5)]


def main():
    jobs = [("min5", n, i) for n in range(14, 21) for i in range(100)]
    jobs += [("frei", n, i) for n in range(6, 15) for i in range(150)]
    with mp.Pool(18) as pool:
        res = pool.map(job, jobs, chunksize=4)
    seen, d4, d5, worst = set(), 0, 0, None
    lo4 = 1.0
    eq = 0
    for kind, n, code, rs in res:
        if code in seen:
            continue
        seen.add(code)
        for q in rs:
            if q["d"] == 4:
                assert q["max_treffer"] <= 1 and q["vier"] <= q["wenige"]
                lo4 = min(lo4, q["wenige"] / (q["wenige"] + q["vier"]))
                d4 += 1
            else:
                assert q["max_treffer"] <= 2 and q["vier"] <= 2 * q["wenige"] + q["sackgasse"]
                z = q["sackgasse"] / q["wenige"]
                eq += q["vier"] == 3 * q["wenige"]
                d5 += 1
                if worst is None or z > worst[0]:
                    worst = (z, kind, n, q)
    out = {"klassen": len(seen), "knoten_grad4": d4, "min_F4": lo4, "knoten_grad5": d5,
           "F5_gleich_1/4": eq, "max_Z_durch_Y": worst}
    json.dump(out, open("../results/v7_kempe.json", "w"), indent=1)
    print(out)


if __name__ == "__main__":
    main()
