"""Sucht erschöpfend die kleinsten Instanzen, in denen der Doppeltausch scheitert.

Vier Teile:

1. Alle Triangulierungen der Sphäre mit 4 bis 10 Knoten, erzeugt durch
   Kantenflips (der Flip-Graph ist nach Wagner zusammenhängend). Für jeden
   Knoten v mit Grad 5 werden alle eigentlichen 4-Färbungen des Graphen ohne v
   geprüft.
2. Alle ebenen Graphen mit höchstens 8 Knoten als Teilgraphen dieser
   Triangulierungen. Kempes Verfahren arbeitet nach dem Entfernen von Knoten
   auch auf Graphen, die keine Triangulierungen sind.
3. Triangulierungen mit Minimalgrad 5 und 12 bis 18 Knoten, gesammelt aus
   `random_min5`, mit derselben Prüfung wie in Teil 1.
4. Auswahl der gezeichneten Instanz und Wiedergabe mit `kempe_color`.

Ergebnis: ../results/v1_minimal.json
"""
import itertools
import json
import multiprocessing as mp
import random
import time

from triangulations import Triangulation, four_color, random_min5, random_triangulation
from v1_kempe import (chain, chain_path, double_swap, elimination_order, is_proper,
                      kempe_color, links, normal_form)

SEED = 1879


def canonical(t):
    """Kanonische Form: kleinster Breitensuche-Code über alle Fahnen."""
    lk = links(t)
    # Einheitlicher Umlaufsinn: (v, u, w) positiv orientiert, wenn w in lk[v] auf u folgt.
    done, stack = {0}, [0]
    while stack:
        v = stack.pop()
        L = lk[v]
        for j, u in enumerate(L):
            if u not in done:
                w = L[(j + 1) % len(L)]
                M = lk[u]               # Dreieck (v,u,w): in lk[u] muss v auf w folgen
                if M[(M.index(w) + 1) % len(M)] != v:
                    lk[u] = M[::-1]
                done.add(u)
                stack.append(u)
    best = None
    for sign in (1, -1):
        rot = [L[::sign] for L in lk]
        pos = [{u: j for j, u in enumerate(L)} for L in rot]
        for a in range(t.n):
            for b in rot[a]:
                num = {a: 0, b: 1}
                ref = {a: b, b: a}
                queue = [a, b]
                code = []
                for v in queue:
                    L = rot[v]
                    s = pos[v][ref[v]]
                    for u in L[s:] + L[:s]:
                        if u not in num:
                            num[u] = len(num)
                            ref[u] = v
                            queue.append(u)
                        code.append(num[u])
                    code.append(-1)
                code = tuple(code)
                if best is None or code < best:
                    best = code
    return best


def all_triangulations(n):
    """Alle Isomorphieklassen (Spiegelbilder identifiziert) durch Flips ab einer Bipyramide."""
    m = n - 2
    tris = [(p, j, (j + 1) % m) for p in (m, m + 1) for j in range(m)] if m >= 3 else \
        [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    start = Triangulation(n, tris)
    seen = {canonical(start): start}
    stack = [start]
    while stack:
        t = stack.pop()
        for u, w in t.edges():
            s = Triangulation(n, t.tris)
            if s.flip(u, w):
                key = canonical(s)
                if key not in seen:
                    s.check()
                    seen[key] = s
                    stack.append(s)
    return [seen[k] for k in sorted(seen)]


def colorings_without(t, v, w):
    """Eigentliche 4-Färbungen von t ohne v mit Muster r, x, r, y, z = 0, 1, 0, 2, 3 auf w."""
    col = dict(zip(w, (0, 1, 0, 2, 3)))
    if any(col[a] == col[b] for a in w for b in t.adj[a] if b in col):
        return
    inner = [u for u in range(t.n) if u != v and u not in col]
    # Reihenfolge entlang gefärbter Nachbarn, damit Konflikte früh auffallen.
    order, placed = [], set(w)
    while inner:
        u = max(inner, key=lambda q: len(t.adj[q] & placed))
        inner.remove(u)
        order.append(u)
        placed.add(u)

    def rec(j):
        if j == len(order):
            yield dict(col)
            return
        u = order[j]
        used = {col[q] for q in t.adj[u] if q in col}
        for c in range(4):
            if c not in used:
                col[u] = c
                yield from rec(j + 1)
                del col[u]

    yield from rec(0)


def scan(t):
    """Zählt für alle Knoten mit Grad 5 die Doppeltausch-Situationen und Fehlschläge.

    Jede Färbung wird mit einem festen Umlaufsinn geprüft. Der andere Umlaufsinn
    entspricht der umgekehrten Tauschreihenfolge und steht in `rev`."""
    cnt = dict(colorings=0, double=0, fail=0, rev=0, either=0, both=0, sim=0)
    found = []
    for v in range(t.n):
        if t.deg(v) != 5:
            continue
        L = t.link(v)
        for s in range(5):
            w = L[s:] + L[:s]
            for col in colorings_without(t, v, w):
                cnt["colorings"] += 1
                if (w[3] not in chain(t.adj, col, w[1], 1, 2)
                        or w[4] not in chain(t.adj, col, w[1], 1, 3)):
                    continue
                d = double_swap(t.adj, col, w)
                cnt["double"] += 1
                cnt["fail"] += d["fail"]
                cnt["rev"] += d["fail_rev"]
                cnt["either"] += d["fail"] or d["fail_rev"]
                cnt["both"] += d["fail"] and d["fail_rev"]
                cnt["sim"] += bool(d["sim_bad"] or d["overlap"])
                if d["fail"] or d["fail_rev"]:
                    ww, cc = w, col
                    if not d["fail"]:       # spiegeln, damit die feste Reihenfolge scheitert
                        ww = [w[2], w[1], w[0], w[4], w[3]]
                    found.append((v, ww, cc, d["fail"] and d["fail_rev"]))
    return cnt, found


def summarize(ts, pool):
    res = pool.map(scan, ts, chunksize=1)
    tot = {k: sum(c[k] for c, _ in res) for k in res[0][0]}
    tot["classes"] = len(ts)
    tot["classes_with_deg5"] = sum(5 in t.degrees() for t in ts)
    for k in ("double", "either", "both", "sim"):
        tot[f"classes_{k}"] = sum(c[k] > 0 for c, _ in res)
    return tot, res


def scan_subgraphs(t):
    """Teil 2: alle Teilgraphen von t, in denen v genau fünf Nachbarn hat."""
    out = dict(double=0, fail=0, sim=0)
    for v in range(t.n):
        L0 = t.link(v)
        for nb in itertools.combinations(range(len(L0)), 5):
            L = [L0[j] for j in nb]
            rest = [u for u in range(t.n) if u != v and u not in L]
            for s in range(5):
                w = L[s:] + L[:s]
                for cs in itertools.product(range(4), repeat=len(rest)):
                    col = dict(zip(w, (0, 1, 0, 2, 3)))
                    col.update(zip(rest, cs))
                    edges = [(a, b) for a, b in t.edges() if v not in (a, b) and col[a] != col[b]]
                    full = _adj(t.n, edges)
                    # Weniger Kanten ergeben kleinere Ketten. Fehlt eine Kette hier, fehlt sie immer.
                    if (w[3] not in chain(full, col, w[1], 1, 2)
                            or w[4] not in chain(full, col, w[1], 1, 3)):
                        continue
                    for mask in range(1 << len(edges)):
                        adj = _adj(t.n, [e for j, e in enumerate(edges) if mask >> j & 1])
                        if (w[3] not in chain(adj, col, w[1], 1, 2)
                                or w[4] not in chain(adj, col, w[1], 1, 3)):
                            continue
                        d = double_swap(adj, col, w)
                        out["double"] += 1
                        out["fail"] += d["fail"] or d["fail_rev"]
                        out["sim"] += bool(d["sim_bad"] or d["overlap"])
    return out


def _adj(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    return adj


def replay(t, v, w, col):
    """Eliminationsreihenfolge mit v zuerst, so dass `kempe_color` genau `col` erzeugt.

    Die Farbe col[u] ist bei jedem Einsetzen frei, weil col eigentlich ist. Zu
    jeder eigentlichen Färbung gehört deshalb eine zulässige Folge freier Farbwahlen."""
    for seed in range(1000):
        order = elimination_order(t, random.Random(seed))
        if order[0] == v:
            break
    seq = iter([col[u] for u in reversed(order[1:])])

    def pick(free):
        c = next(seq)
        assert c in free
        return c

    # Umlaufsinn von w übernehmen: er bestimmt, welcher Tausch zuerst kommt.
    lk = links(t)
    lk[v] = w
    _, stat, err = kempe_color(t, order, pick, lk)
    return order, stat, err


def triaugmented_prism():
    """Dreiecksprisma mit einer Pyramide auf jeder Vierecksfläche (Fritsch-Graph)."""
    tris = [(0, 1, 2), (3, 4, 5)]
    for j in range(3):
        a, b, c = j, (j + 1) % 3, 6 + j
        tris += [(a, b, c), (b, b + 3, c), (b + 3, a + 3, c), (a + 3, a, c)]
    t = Triangulation(9, tris)
    t.check()
    return t


def instance(t, v, w, col):
    d = double_swap(t.adj, col, w)
    order, stat, err = replay(t, v, w, col)
    c4 = four_color(t)
    assert is_proper(t.adj, d["c2"]) and all(c4[a] != c4[b] for a, b in t.edges())
    return dict(
        n=t.n, degrees=sorted(t.degrees()), tris=sorted(t.tris), critical=v, w=w,
        color_before=[col.get(u) for u in range(t.n)],
        color_after_first=[d["c1"].get(u) for u in range(t.n)],
        color_after_second=[d["c2"].get(u) for u in range(t.n)],
        path_xy=chain_path(t.adj, col, w[1], w[3], 1, 2),
        path_xz=chain_path(t.adj, col, w[1], w[4], 1, 3),
        chain_xy=sorted(chain(t.adj, col, w[1], 1, 2)),
        chain_xz=sorted(chain(t.adj, col, w[1], 1, 3)),
        swap1_rz=sorted(d["A"]), swap2_ry=sorted(d["B1"]), ry_before_first=sorted(d["B"]),
        xz_broken_after_first=d["xz_broken"], fail_rev=d["fail_rev"],
        path_ry_after_first=chain_path(t.adj, d["c1"], w[0], w[3], 0, 2),
        replay_order=order, replay_fails=err is not None and err["node"] == v,
        four_coloring=[c4[u] for u in range(t.n)])


def pick_example(found):
    """Bevorzugt eine Färbung, bei der beide Tauschreihenfolgen scheitern."""
    return max(found, key=lambda e: e[3])[:3]


def small_run(args):
    n, j = args
    rng = random.Random(f"{SEED}-klein-{n}-{j}")
    t = random_triangulation(n, rng)
    _, stat, err = kempe_color(t, elimination_order(t, rng), rng.choice)
    return stat["double"], err is not None


def main():
    t0 = time.time()
    out = dict(seed=SEED, triangulations={}, plane_graphs_8={}, min5={}, small_runs={})
    first = None
    with mp.Pool() as pool:
        for n in range(4, 11):
            ts = all_triangulations(n)
            tot, res = summarize(ts, pool)
            out["triangulations"][n] = tot
            print("alle", n, tot, f"({time.time() - t0:.0f}s)", flush=True)
            if n == 8:
                sub = pool.map(scan_subgraphs, ts, chunksize=1)
                out["plane_graphs_8"] = {k: sum(s[k] for s in sub) for k in sub[0]}
                print("ebene Graphen, 8 Knoten", out["plane_graphs_8"], f"({time.time() - t0:.0f}s)",
                      flush=True)
            if first is None and tot["either"]:
                first = n
                hits = [(t, f) for t, (c, f) in zip(ts, res) if f]
                fr = canonical(triaugmented_prism())
                out["smallest_n"] = n
                out["smallest"] = [
                    dict(degrees=sorted(t.degrees()), failing=len(f),
                         is_triaugmented_prism=canonical(t) == fr,
                         instance=instance(t, *pick_example(f))) for t, f in hits]
        for n in (9, 10, 12):
            res = pool.map(small_run, ((n, j) for j in range(20000)), chunksize=500)
            out["small_runs"][n] = dict(runs=20000, double=sum(r[0] for r in res),
                                        fail_runs=sum(r[1] for r in res))
            print("Zufallsläufe", n, out["small_runs"][n], flush=True)
        rng = random.Random(SEED)
        for n in (12, 14, 15, 16, 17, 18):
            seen = {}
            samples = 3000
            for _ in range(samples):
                t = random_min5(n, rng)
                seen.setdefault(canonical(t), t)
            ts = [seen[k] for k in sorted(seen)]
            tot, res = summarize(ts, pool)
            tot["samples"] = samples
            out["min5"][n] = tot
            print("Minimalgrad 5", n, tot, f"({time.time() - t0:.0f}s)", flush=True)
            if tot["either"] and "smallest_min5" not in out:
                t, f = next((t, f) for t, (c, f) in zip(ts, res) if f)
                out["smallest_min5"] = instance(t, *pick_example(f))
    with open("../results/v1_minimal.json", "w") as fh:
        json.dump(out, fh, indent=1)
    for s in out["smallest"]:
        print({k: v for k, v in s.items()})


if __name__ == "__main__":
    main()
