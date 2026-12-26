"""Exakte Erklärung aller vier positiven Fälle in V22 A.

Der Zensus und die Benennung stammen von V2/V22. Färbungen werden hier
direkt auf den Knoten gezählt. Der Test benötigt keinen LP-Löser.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import json

from v22_staerker import relabel, completion_from_entry

ROOT = Path(__file__).resolve().parents[1]


def check(value):
    if not value:
        raise ValueError('Fünfecktest fehlgeschlagen')


def cycle(t):
    return list(zip(t, t[1:] + t[:1]))


def types(k):
    for t in product(range(4), repeat=k):
        if all(x != y for x, y in cycle(t)) and list(dict.fromkeys(t)) == list(range(max(t)+1)):
            yield t


def count(t, edges):
    col = list(t) + [None]*(max(max(p) for p in edges)+1-len(t))
    earlier = [[] for _ in col]
    for a, b in edges:
        check(a < b)
        earlier[b].append(a)
        if b < len(t) and t[a] == t[b]:
            return 0

    def search(j):
        if j == len(col):
            return 1
        result = 0
        for c in range(4):
            if all(col[a] != c for a in earlier[j]):
                col[j] = c
                result += search(j+1)
        return result

    return search(len(t))


def fixture(k, m):
    # x und y sind die beiden Fünfecke, z ist die Mitte.
    z = k
    y = [k+j for j in [3,1,2,5,4]]
    if m == 6:
        check(k == 5)
        x = [1,2,3,4,0]
        path = []
    else:
        check(m == 7)
        x = [k-4,k-3,k-2,k-1,k+6]
        path = [k-1]+list(range(k-3))
    outer = cycle(list(range(k)))+[(k+6, v) for v in path]
    inside = cycle(x)+cycle(y)+[(z, v) for v in y]
    inside += [(y[i], u) for i, e in enumerate(cycle(x)) for u in e]
    whole = frozenset(tuple(sorted(e)) for e in outer+inside)
    simpler = []
    for v in x:
        simpler.append(outer+cycle(x)+[(v, u) for u in x if u != v])
    simpler.append(outer+cycle(x)+[(z, u) for u in x])
    # Nach dem Entfernen der inneren Knoten die verbleibenden neu nummerieren.
    def rename(L):
        names = {u:i for i,u in enumerate(sorted({u for edge in L for u in edge}))}
        return frozenset(tuple(sorted((names[u], names[v]))) for u,v in L)
    return whole, [rename(L) for L in simpler], path


def main():
    census = json.loads((ROOT/'results/v2_census.json').read_text())
    good = [x for x in json.loads((ROOT/'results/v22_dualitaet.json').read_text())['rows']
            if x['distance'] < 1e-7]
    seen = []
    out = []
    for i in (117,354,356,362):
        e = census[i]
        k = e['k']
        edges, m = relabel(completion_from_entry(e))
        seen.append((k, '-'.join(map(str,e['gamma']))))
        graph, alternatives, path = fixture(k, m)
        check(graph == edges)
        frequencies = Counter()
        for t in types(k):
            v = count(t, edges)
            A = [count(t, h) for h in alternatives]
            check(3*v == 2*sum(A[:5])+4*A[5])
            check(v == (2*(4-len({t[i] for i in path})) if path else 2))
            frequencies[v] += 1
        check(sum(frequencies.values()) == e['types'])
        check(e['types']-frequencies[0] == e['phi_size'])
        row = dict(index=i, k=k, inner=m, arc=path, histogram=dict(sorted(frequencies.items())))
        print(row)
        out.append(row)
    check(sorted(seen) == sorted((x['k'], x['gamma']) for x in good))
    (ROOT/'results/v22_fuenfeck.json').write_text(json.dumps(out, indent=2)+'\n')


if __name__ == '__main__':
    main()
