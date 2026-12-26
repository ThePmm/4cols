"""Gezielte Suche nach kleinem F(T, v) und kleinem c(T) durch Simulated Annealing.

Zustand ist eine Triangulierung mit fester Knotenzahl, Zug ist ein Kantenflip.
Der Minimalgrad 5 geht als Strafterm ein. Gewertet werden nur Zustände, die ihn
einhalten. Varianten:

- F5, F6: Anteil der fortsetzbaren Färbungen an einem festen Knoten v vom Grad 5
  oder 6. Der Grad von v bleibt während der Suche unverändert.
- c: c(T) selbst.

Mit Zusatz "z" sind trennende Dreiecke und sehnenlose 4-Kreise ebenfalls
verboten. Schreibt results/v7_anneal.json.
"""
import json
import math
import multiprocessing as mp
import random
import time

from v7_count import count_c, find_order, frontier_counts, remove_vertex
from v7_lib import XT, YT, ring5, ring6, separating
from triangulations import Triangulation, random_min5

SIZES = [17, 20, 24, 28, 32, 36, 40]
MODES = ["F5", "F5z", "F6", "F6z", "c", "cz"]
RUNS = 10
STEPS = 20000


def evaluate(t, v, mode):
    if mode[0] == "c":
        # Schnellere Reihenfolge mit weniger Startdreiecken.
        d = frontier_counts(t.adj, find_order(t.adj, t.tris, (), 2))
        return math.log(d.get((), 0) or 1e-9)
    adj, tris = remove_vertex(t, v)
    ring = t.link(v)
    d = frontier_counts(adj, find_order(adj, tris, ring, 2), ring)
    good = sum(a for k, a in d.items() if max(k) <= 2)
    return math.log((good or 1e-9) / sum(d.values()))


def penalty(t, mode):
    p = 1.0 * sum(max(0, 5 - x) for x in t.degrees())
    if mode.endswith("z"):
        s3, s4 = separating(t)
        p += 0.5 * s3 + 0.25 * s4
    return p


def job(a):
    mode, n, run = a
    rng = random.Random(f"v7-anneal-{mode}-{n}-{run}")
    want = 6 if mode.startswith("F6") else 5
    while True:
        t = random_min5(n, rng)
        vs = [v for v in range(n) if t.deg(v) == want]
        if vs:
            break
    v = rng.choice(vs)
    val, pen = evaluate(t, v, mode), penalty(t, mode)
    best = (val, set(t.tris)) if pen == 0 else None
    for s in range(STEPS):
        temp = 0.25 * (0.02 / 0.25) ** (s / STEPS)
        old = set(t.tris)
        moved = False
        for _ in range(rng.choice((1, 1, 2, 3))):
            u, w = rng.choice(t.edges())
            if mode[0] == "F":
                x, y = t.opp[(u, w)]
                if v in (u, w, x, y):
                    continue
            if min(t.deg(u), t.deg(w)) <= 4:
                continue
            moved |= t.flip(u, w)
        if not moved:
            continue
        p2 = penalty(t, mode)
        ok = False
        if p2 - pen < 12 * temp:
            v2 = evaluate(t, v, mode)
            delta = (v2 + p2) - (val + pen)
            ok = delta <= 0 or rng.random() < math.exp(-delta / temp)
        if ok:
            val, pen = v2, p2
            if pen == 0 and (best is None or val < best[0] - 1e-12):
                best = (val, set(t.tris))
        else:
            t = Triangulation(n, old)
    if best is None:
        return {"mode": mode, "n": n, "run": run, "best": None}
    t = Triangulation(n, best[1])
    t.check()
    assert min(t.degrees()) == 5
    c = count_c(t)
    s3, s4 = separating(t)
    out = {"mode": mode, "n": n, "run": run, "v": v, "c": c, "s3": s3, "s4": s4,
           "degrees": sorted(t.degrees()), "tris": sorted(t.tris)}
    if mode[0] == "c":
        out["best"] = c
    elif want == 5:
        x, y = ring5(t, v)
        assert sum(y) == c
        out.update(best=c / (sum(x) + c), x=x, y=y)
    else:
        good, tot, c6 = ring6(t, v)
        assert c6 == c
        out.update(best=good / tot, good=good, tot=tot)
    return out


def main():
    t0 = time.time()
    jobs = [(m, n, r) for n in reversed(SIZES) for m in MODES for r in range(RUNS)]
    with mp.Pool(18) as pool:
        res = pool.map(job, jobs, chunksize=1)
    res.sort(key=lambda r: (r["mode"], r["n"], r["run"]))
    json.dump({"sekunden": round(time.time() - t0), "steps": STEPS, "daten": res},
              open("../results/v7_anneal.json", "w"), separators=(",", ":"))
    for m in MODES:
        for n in SIZES:
            b = [r["best"] for r in res if r["mode"] == m and r["n"] == n and r["best"] is not None]
            print(m, n, len(b), min(b) if b else None, sorted(b)[len(b) // 2] if b else None)
    print(round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
