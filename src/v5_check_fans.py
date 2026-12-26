"""V5-Gegenprobe: Fächer-Kerne und freie Vervollständigung gegen echte Triangulierungen.

Für Knoten echter Triangulierungen wird jeder Fächer (Nabe plus aufeinanderfolgende
Nachbarn) mit der freien Vervollständigung aus configs.py verglichen. Stimmt die
Zahl der Ringknoten mit der berechneten Ringgrösse überein, müssen die Kanten mit
mindestens einem Endpunkt im Kern isomorph sein (Kern- und Ringknoten markiert).

Aufruf: python3 v5_check_fans.py
"""
import json
import random

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

from configs import free_completion
from triangulations import random_min5
from v5_model import fan_core, wheel_core

SEED = 55
K_LIMIT = 9


def completion_graph(comp):
    g = nx.Graph()
    for v in range(comp.n):
        g.add_node(v, core=v < comp.n_core)
    for u, v in comp.edges():
        if u < comp.n_core or v < comp.n_core:
            g.add_edge(u, v)
    return g


def real_graph(t, core_vertices):
    S = set(core_vertices)
    R = set()
    for v in S:
        R |= t.adj[v] - S
    g = nx.Graph()
    for v in S:
        g.add_node(v, core=True)
    for v in R:
        g.add_node(v, core=False)
    for v in S:
        for u in t.adj[v]:
            g.add_edge(v, u)
    return g, len(R)


def main():
    rng = random.Random(SEED)
    checked = skipped = 0
    by_ring = {}
    for n in (20, 30, 40, 60, 80, 120):
        for _ in range(6):
            t = random_min5(n, rng)
            for v in range(t.n):
                d = t.deg(v)
                if d > 7:
                    continue
                link = t.link(v)
                for s in range(1, d + 1):
                    starts = range(d) if s < d else range(1)
                    for i in starts:
                        nb = [link[(i + x) % d] for x in range(s)]
                        if any(t.deg(u) > 7 for u in nb):
                            continue
                        gamma = (d,) + tuple(t.deg(u) for u in nb)
                        core = wheel_core(d) if s == d else fan_core(s)
                        comp = free_completion(core, gamma)
                        if comp is None or comp.k > K_LIMIT:
                            continue
                        g_real, r = real_graph(t, [v] + nb)
                        if r != comp.k:
                            skipped += 1        # Ringknoten fallen in der echten Triangulierung zusammen
                            continue
                        gm = GraphMatcher(completion_graph(comp), g_real,
                                          node_match=lambda a, b: a["core"] == b["core"])
                        assert gm.is_isomorphic(), (n, v, gamma)
                        checked += 1
                        by_ring[comp.k] = by_ring.get(comp.k, 0) + 1
    out = {"seed": SEED, "checked": checked, "skipped_identified_ring": skipped,
           "by_ring": {str(k): by_ring[k] for k in sorted(by_ring)}}
    with open("../results/v5_check_fans.json", "w") as f:
        json.dump(out, f, indent=1)
    print(out)


if __name__ == "__main__":
    main()
