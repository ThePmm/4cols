"""Gegenproben zum Zensus. Aufruf: python3 v2_checks.py -> results/v2_checks.json

1. Kontrollfälle aus configs.named_examples gegen feste Sollwerte.
2. Anzahl triangulierter Scheiben gegen die Formel von Brown.
3. Isomorphietest auf Duplikate im Zensus mit networkx.
4. Phi(K) durch eigenes Backtracking über alle konkreten Ringfärbungen (Stichprobe).
5. Phi(K) durch Schäl-Operatoren für alle Konfigurationen des Zensus.
6. D-Reduzierbarkeit durch eine zweite Implementierung (alle mit k <= 8, Stichprobe
   für k = 9 und k = 10).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from functools import lru_cache
import itertools
import json
from math import factorial as fac
import multiprocessing as mp
import random

import networkx as nx
import numpy as np

from configs import (_labelings, core_from_ops, d_reducible, enumerate_disk_ops,
                     free_completion, named_examples)
from ringlib import NearTri, canonical_mask, ring_types, run_ops
from v2_census import CENSUS, ROOT, WORKERS, make_core

SEED = 20
SOLL = {"Knoten Grad 4": (4, 3, True, 0), "Knoten Grad 5": (5, 5, False, 5),
        "Knoten Grad 6": (6, 11, False, 20), "Kante 5-5": (6, 13, False, 16),
        "Kante 5-6": (7, 26, False, 65), "Dreieck 5-5-5": (6, 14, False, 14),
        "Birkhoff-Diamant (Raute 5-5-5-5)": (6, 16, True, 0)}


def completion(rec):
    return free_completion(make_core(rec["core"]), tuple(rec["gamma"]))


# --- 1 ---------------------------------------------------------------------

def check_controls():
    for name, core, gamma in named_examples():
        comp = free_completion(core, gamma)
        phi = comp.phi()
        ok, rest = d_reducible(comp, phi)
        assert (comp.k, int(phi.sum()), ok, int(rest.sum())) == SOLL[name], name
    return len(SOLL)


# --- 2 ---------------------------------------------------------------------

def brown(n, m):
    """Gewurzelte einfache Triangulierungen, n innere und m + 3 äussere Knoten."""
    return (2 * fac(2 * m + 3) * fac(4 * n + 2 * m + 1)
            // (fac(m + 2) * fac(m) * fac(n) * fac(3 * n + 2 * m + 3)))


def check_brown(n_max=8):
    """Summiert die verschiedenen Bewurzelungen aller Isomorphieklassen."""
    rooted = Counter()
    for ops in enumerate_disk_ops(n_max):
        core = core_from_ops(ops)
        rooted[len(core.interior()), len(core.walk) - 3] += len({c for c, _ in _labelings(core)})
    want = {(n, m): brown(n, m) for n in range(n_max) for m in range(n_max) if n + m + 3 <= n_max}
    assert dict(rooted) == want
    return len(want)


# --- 3 ---------------------------------------------------------------------

def labelled_graph(rec):
    comp = completion(rec)
    g = nx.Graph(comp.edges())
    nx.set_node_attributes(g, {v: "K" if v < comp.n_core else "R" for v in g}, "t")
    return g


def graph_facts(rec):
    g = labelled_graph(rec)
    n = g.number_of_nodes()
    # Eine Fast-Triangulierung mit Ring k hat 3n - 3 - k Kanten.
    good = nx.check_planarity(g)[0] and g.number_of_edges() == 3 * n - 3 - rec["k"]
    return good, nx.weisfeiler_lehman_graph_hash(g, node_attr="t", iterations=5)


def check_duplicates(recs, pool):
    facts = pool.map(graph_facts, recs, chunksize=16)
    assert all(ok for ok, _ in facts)
    groups = defaultdict(list)
    for j, (_, h) in enumerate(facts):
        groups[h].append(j)
    tested = dup = 0
    for g in groups.values():
        for a, b in itertools.combinations(g, 2):
            tested += 1
            dup += nx.is_isomorphic(labelled_graph(recs[a]), labelled_graph(recs[b]),
                                    node_match=lambda x, y: x["t"] == y["t"])
    assert dup == 0
    # Isomorphe Graphen haben gleiche Hashwerte. Verschiedene Hashwerte schliessen
    # Isomorphie also aus, nur gleiche brauchen den vollen Test.
    return {"hashwerte": len(groups), "volle_isomorphietests": tested}


# --- 4 ---------------------------------------------------------------------

def phi_concrete(rec):
    """|Phi(K)| ohne ringlib-Typen: alle eigentlichen Ringfärbungen, dann Backtracking.

    Rückgabe: Menge der fortsetzbaren Ringfärbungen als Partitionen der
    Ringpositionen in Farbklassen."""
    comp = completion(rec)
    g = nx.Graph(comp.edges())
    k = comp.k
    good, seen = set(), Counter()

    def solve(col):
        free = [v for v in g if v not in col]
        if not free:
            return True
        # Knoten mit den wenigsten verbleibenden Farben zuerst.
        opts = {v: set(range(4)) - {col[u] for u in g[v] if u in col} for v in free}
        v = min(free, key=lambda x: len(opts[x]))
        for c in opts[v]:
            col[v] = c
            if solve(col):
                del col[v]
                return True
            del col[v]
        return False

    for t in itertools.product(range(4), repeat=k):
        if any(t[j] == t[j - 1] for j in range(k)):
            continue
        part = frozenset(frozenset(j for j in range(k) if t[j] == c) for c in set(t))
        ok = solve(dict(zip(comp.ring, t)))
        seen[part] += 1
        if ok:
            good.add((part, True))
        else:
            good.add((part, False))
    # Jede Partition muss für alle ihre Farbzuordnungen dasselbe Ergebnis liefern.
    assert len(good) == len(seen)
    return {p for p, ok in good if ok}, len(seen)


def check_phi_concrete(rec):
    comp = completion(rec)
    mine, total = phi_concrete(rec)
    lib = {frozenset(frozenset(j for j in range(comp.k) if t[j] == c) for c in set(t))
           for t, ok in zip(ring_types(comp.k), comp.phi()) if ok}
    return mine == lib and total == rec["types"] and len(mine) == rec["phi_size"]


# --- 5 ---------------------------------------------------------------------

def completion_ops(rec):
    """Operatorfolge, die aus dem Dreieck Kern und Ring aufbaut (nur n >= 3)."""
    ops = [tuple(x) for x in rec["core"]]
    g = NearTri().apply(ops)
    core = make_core(rec["core"])
    need = [rec["gamma"][v] - core.deg(v) for v in g.ring]   # Ringnachbarn je Ecke
    j0 = next(j for j in range(len(need)) if need[j] >= 2)
    walk = g.ring[j0:] + g.ring[:j0]
    need = need[j0:] + need[:j0]

    def do(op, i):
        ops.append((op, i))
        (g.E if op == "E" else g.C)(i)

    do("E", g.ring.index(walk[0]))
    for j in list(range(1, len(walk))) + [0]:
        # Der erste Ringnachbar der Ecke steht schon. Der letzte entsteht für alle
        # Ecken ausser der letzten durch E, für die letzte steht er ebenfalls schon.
        for _ in range(need[j] - (1 if j else 2)):
            do("E", (g.ring.index(walk[j]) - 1) % g.k)
        do("C", g.ring.index(walk[j]))
    return ops, g


def check_phi_ops(rec):
    ops, g = completion_ops(rec)
    comp = completion(rec)
    assert not g.multi and g.n == comp.n
    k, vec = run_ops(ops)
    lib = comp.nvec()
    return (k == rec["k"] and sorted(vec) == sorted(lib) and
            canonical_mask(vec > 0, k)[0] == canonical_mask(lib > 0, k)[0])


# --- 6 ---------------------------------------------------------------------

def noncrossing(points):
    """Nichtkreuzende Partitionen einer Punktliste, Blöcke nur aus Punkten gleicher Parität."""
    if not points:
        yield []
        return
    first, rest = points[0], points[1:]
    same = [j for j, p in enumerate(rest) if (p - first) % 2 == 0]
    for r in range(len(same) + 1):
        for ch in itertools.combinations(same, r):
            cuts = [-1, *ch, len(rest)]
            gaps = [rest[a + 1:b] for a, b in zip(cuts, cuts[1:])]
            for combo in itertools.product(*[list(noncrossing(tuple(g))) for g in gaps]):
                yield [[first] + [rest[j] for j in ch]] + [b for part in combo for b in part]


@lru_cache(None)
def structures(m):
    return [p for p in noncrossing(tuple(range(m)))]


def norm(c):
    first = {}
    return tuple(first.setdefault(x, len(first)) for x in c)


@lru_cache(None)
def own_orbits(k):
    """Bahnen als Bitmasken. Anders als in ringlib sind alle nichtkreuzenden
    Kettenstrukturen zugelassen, nicht nur die maximalen, und alle Ketten werden getauscht."""
    types = sorted({norm(t) for t in itertools.product(range(4), repeat=k)
                    if all(t[j] != t[j - 1] for j in range(k))})
    pos = {t: j for j, t in enumerate(types)}
    out = []
    for t in types:
        per = []
        for a in (1, 2, 3):        # Farbpaare {c, c xor a}
            cls = [min(c, c ^ a) for c in t]
            starts = [j for j in range(k) if cls[j] != cls[j - 1]]
            if not starts:
                per.append((1 << pos[t],))
                continue
            run = [sum(s <= j for s in starts) % len(starts) for j in range(k)]
            orbs = set()
            for p in structures(len(starts)):
                block = {r: b for b, rs in enumerate(p) for r in rs}
                bits = 0
                for flip in range(1 << len(p)):
                    bits |= 1 << pos[norm([c ^ a if flip >> block[r] & 1 else c
                                           for c, r in zip(t, run)])]
                orbs.add(bits)
            # Nur inklusionsminimale Bahnen sind für die Bedingung nötig.
            per.append(tuple(o for o in orbs if not any(q != o and q & ~o == 0 for q in orbs)))
        out.append(per)
    return types, pos, out


def check_dred(rec):
    comp = completion(rec)
    types, pos, orbits = own_orbits(comp.k)
    cur = 0
    for t, ok in zip(ring_types(comp.k), comp.phi()):
        if not ok:
            cur |= 1 << pos[norm(t)]
    changed = True
    while changed:
        changed = False
        for j in range(len(types)):
            if cur >> j & 1 and not all(any(o & ~cur == 0 for o in orbs) for orbs in orbits[j]):
                cur &= ~(1 << j)
                changed = True
    return bin(cur).count("1") == rec["rest_size"] and (cur == 0) == rec["d_reducible"]


# ---------------------------------------------------------------------------

def main():
    rng = random.Random(SEED)
    recs = json.loads(CENSUS.read_text())
    out = {"seed": SEED}

    def report(key, val):
        out[key] = val
        print("ok ", key, val, flush=True)

    report("kontrollfaelle", check_controls())
    report("brown_faelle", check_brown())
    with mp.Pool(WORKERS) as pool:
        report("keine_duplikate", check_duplicates(recs, pool))
        sample = []
        for k in range(5, 11):
            group = [r for r in recs if r["k"] == k]
            sample += rng.sample(group, min(10, len(group)))
        res = pool.map(check_phi_concrete, sample, chunksize=1)
        assert all(res)
        report("phi_backtracking_stichprobe", {k: sum(r["k"] == k for r in sample)
                                               for k in range(5, 11)})
        disks = [r for r in recs if r["n"] >= 3]
        assert all(pool.map(check_phi_ops, disks, chunksize=16))
        report("phi_operatoren_alle_scheiben", len(disks))
        sel = [r for r in recs if r["k"] <= 8]
        for k, size in ((9, 200), (10, 60)):
            sel += rng.sample([r for r in recs if r["k"] == k], size)
        # Nach k gebündelt, damit jeder Prozess die Bahnen nur einmal aufbaut.
        assert all(pool.map(check_dred, sel, chunksize=max(1, len(sel) // WORKERS)))
        report("d_reduzierbarkeit_zweite_implementierung",
               {k: sum(r["k"] == k for r in sel) for k in range(5, 11)})
    (ROOT / "results" / "v2_checks.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
