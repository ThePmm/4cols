"""Gegenproben zum Zähler und zu den benutzten Identitäten. Schreibt results/v7_check.json."""
import json
import random
import time

from ringlib import n_types
from triangulations import icosahedron, random_min5, random_triangulation
from v7_count import brute_c, brute_count, count_c, remove_vertex
from v7_lib import XT, YT, canonical_code, gammas, geodesic, ring5, ring6
import v7_count


def dual_hamiltonian_cycles(t):
    """Anzahl der Hamiltonkreise im dualen kubischen Graphen (Backtracking)."""
    tris = sorted(t.tris)
    idx = {x: j for j, x in enumerate(tris)}
    nb = [[] for _ in tris]
    for (u, w), o in t.opp.items():
        a, b = (idx[tuple(sorted((u, w, x)))] for x in o)
        nb[a].append(b)
        nb[b].append(a)
    m = len(tris)
    seen = [False] * m
    seen[0] = True

    def rec(v, k):
        if k == m:
            return int(0 in nb[v])
        tot = 0
        for u in nb[v]:
            if not seen[u]:
                seen[u] = True
                tot += rec(u, k + 1)
                seen[u] = False
        return tot

    h = rec(0, 1)
    assert h % 2 == 0
    return h // 2


def merge(adj, a, b):
    """Identifiziert b mit a. None, wenn a und b benachbart sind."""
    if b in adj[a]:
        return None
    new = {v: {a if u == b else u for u in nb} for v, nb in adj.items() if v != b}
    new[a] |= adj[b]
    return new


def main():
    rng = random.Random(701)
    out = {}
    t0 = time.time()
    ico = icosahedron()
    out["ikosaeder"] = {"dp": count_c(ico), "brute": brute_c(ico)}
    assert out["ikosaeder"]["dp"] == out["ikosaeder"]["brute"]
    assert len(set(XT) | set(YT)) == n_types(5) == 10

    # 1. c(T) gegen Backtracking, mit und ohne Gradbedingung.
    done = []
    for n in list(range(14, 31)):
        for _ in range(8):
            for t in (random_min5(n, rng), random_triangulation(n, rng)):
                if n > 24 and min(t.degrees()) < 5:
                    continue
                a, b = count_c(t), brute_c(t)
                assert a == b, (n, a, b)
                done.append(n)
    out["c_gegen_brute"] = {"anzahl": len(done), "n_min": min(done), "n_max": max(done), "abweichungen": 0}

    # 2. Ringvektoren, Birkhoff-Lewis-Relation und Zerlegungen gegen Backtracking.
    k5 = k6 = 0
    for n in range(14, 21):
        for _ in range(6):
            t = random_min5(n, rng)
            c = count_c(t)
            for v in range(n):
                adj, _ = remove_vertex(t, v)
                if t.deg(v) == 5:
                    r = t.link(v)
                    x, y = ring5(t, v, r)
                    assert x == [brute_count(adj, dict(zip(r, q))) for q in XT]
                    assert y == [brute_count(adj, dict(zip(r, q))) for q in YT]
                    g = gammas(x, y)
                    assert len(set(g)) == 1 and sum(y) == c
                    A, B = [], []
                    for i in range(5):
                        m = merge(adj, r[i], r[(i + 2) % 5])
                        A.append(brute_count(m, {}) if m else 0)
                        e = {u: set(s) for u, s in adj.items()}
                        for j in (i + 2, i + 3):
                            e[r[i]].add(r[j % 5])
                            e[r[j % 5]].add(r[i])
                        B.append(brute_count(e, {}))
                    assert all(q % 24 == 0 for q in A + B)
                    A, B = [q // 24 for q in A], [q // 24 for q in B]
                    assert all(A[i] == x[i] + y[i] + y[i - 1] for i in range(5))
                    assert all(B[i] == x[(i + 1) % 5] + x[(i + 2) % 5] + x[(i + 4) % 5]
                               + y[(i + 1) % 5] for i in range(5))
                    assert 5 * c == 3 * sum(A) - sum(B)
                    assert 5 * g[0] == sum(B) - sum(A)
                    k5 += 1
                elif t.deg(v) == 6:
                    good, tot, c6 = ring6(t, v)
                    assert c6 == c and 24 * tot == brute_count(adj, {})
                    k6 += 1
    out["ringvektoren_gegen_brute"] = {"knoten_grad5": k5, "knoten_grad6": k6, "abweichungen": 0}

    # 3. Parität: c(T) und die Anzahl Hamiltonkreise des dualen Graphen.
    par, seen = [], set()
    for n in range(14, 20):
        for _ in range(40):
            t = random_min5(n, rng)
            code = canonical_code(t)
            if code in seen:
                continue
            seen.add(code)
            c, h = count_c(t), dual_hamiltonian_cycles(t)
            assert (c - h) % 2 == 0
            par.append((n, c, h))
    out["paritaet_hamilton"] = {"klassen": len(par), "abweichungen": 0, "werte": par}

    # 4. Modularer Rechenweg gegen den direkten: Überlaufprüfung künstlich auslösen.
    lib = v7_count.lib()
    orig = lib.v7_run

    class Forced:
        def v7_run(self, *a):
            return -1 if a[5].value == 0 else orig(*a)

        v7_free = staticmethod(lib.v7_free)

    mod = 0
    for n in (30, 50, 60):
        t = random_min5(n, rng)
        a = count_c(t)
        v7_count._lib = Forced()
        b = count_c(t)
        v7_count._lib = lib
        assert a == b
        mod += 1
    out["modular_gegen_direkt"] = {"anzahl": mod, "abweichungen": 0}
    out["sekunden"] = round(time.time() - t0, 1)
    json.dump(out, open("../results/v7_check.json", "w"), indent=1)
    print({k: v if k != "paritaet_hamilton" else len(par) for k, v in out.items()})


if __name__ == "__main__":
    main()
