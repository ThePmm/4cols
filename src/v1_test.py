"""Gegenproben zu v1_kempe.py gegen unabhängige Implementierungen."""
import random

from triangulations import random_min5, random_triangulation
from v1_kempe import chain, elimination_order, kempe_color, links


def same_cycle(a, b):
    k = len(a)
    return any(list(b) in ([c[(s + j) % k] for j in range(k)] for s in range(k))
               for c in (a, a[::-1]))


def union_find_chain(t, col, s, a, b):
    par = {v: v for v in col if col[v] in (a, b)}

    def find(v):
        while par[v] != v:
            v = par[v]
        return v

    for u, w in t.edges():
        if u in par and w in par:
            par[find(u)] = find(w)
    return {v for v in par if find(v) == find(s)}


rng = random.Random(1879)
n_links = n_chains = n_err = 0
for j in range(300):
    t = (random_min5 if j % 2 else random_triangulation)(rng.choice((20, 40, 80)), rng)
    for v, L in enumerate(links(t)):
        assert same_cycle(L, t.link(v))
        n_links += 1
    col, stat, err = kempe_color(t, elimination_order(t, rng), rng.choice)
    for _ in range(10):
        s = rng.choice(sorted(col))
        b = rng.choice([c for c in range(4) if c != col[s]])
        assert chain(t.adj, col, s, col[s], b) == union_find_chain(t, col, s, col[s], b)
        n_chains += 1
    assert all(col[u] != col[w] for u, w in t.edges() if u in col and w in col)
    if err:
        assert {col[u] for u in t.adj[err["node"]] if u in col} == {0, 1, 2, 3}
        n_err += 1
print(f"Links: {n_links}, Ketten: {n_chains}, Fehlschläge nachgeprüft: {n_err}, alles in Ordnung")
