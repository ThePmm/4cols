"""Zweite Rechnung für die Ringe bis Länge acht, nur Python.

Wir beginnen bei Knotenfarben. Die Variablen werden erst für den Vergleich
mit der Ausgabe von zaehlen.cpp umnummeriert. Bei Nr. 7 wird zusätzlich
eine Verteilung geprüft, die die Schranke im Modell der Bahnen erreicht.
"""
from functools import lru_cache
from itertools import product

from klein import nc_matchings, normal, orbit
from lokal import HERE, check, patches


def differences(t):
    return tuple(t[i] ^ t[(i+1) % len(t)] for i in range(len(t)))


def subsets(t):
    w = differences(t)
    return [tuple(i for i, x in enumerate(w) if x != p) for p in (1, 2, 3)]


def mask(s):
    return sum(1 << v for v in s)


@lru_cache(maxsize=None)
def system(k):
    types = [t for t in product(range(4), repeat=k)
             if all(t[i-1] != t[i] for i in range(k)) and normal(t) == t]
    types.sort(key=lambda t: normal(differences(t)))
    check(len({normal(differences(t)) for t in types}) == len(types), 'Typen')
    slot = {}
    for i, t in enumerate(types):
        supports = sorted(subsets(t), key=mask)
        if len(set(supports)) == 2:
            check(i == 0 and not supports[0] and len(supports[1]) == k, 'Konstante')
            slot[t, ()] = 2
            slot[t, supports[1]] = 0
        else:
            for j, s in enumerate(supports):
                slot[t, s] = 3*i+j
    rows = set()
    for t in types:
        for p, s in enumerate(subsets(t), 1):
            for pairs in nc_matchings(s):
                row = tuple(sorted({slot[w, s] for w in orbit(t, p, pairs)}))
                check(len(row) == 2**max(0, len(pairs)-1), 'Bahnbreite')
                rows.add(row)
    return types, rows


def count(K, t):
    color = dict(enumerate(t, 1))

    def visit(i):
        if i > len(K.adj):
            return 1
        choices = set(range(4)) - {color.get(x) for x in K.adj[i]}
        n = 0
        for c in choices:
            color[i] = c
            n += visit(i+1)
        color.pop(i, None)
        return n

    return visit(len(t)+1)


def extremal(rows, counts):
    # Jede Zeile der Datei besteht aus einem Koeffizienten und den
    # Variablennummern einer Bahn. Variable 1 ist eine Kopie von 0.
    load = [0]*(3*len(counts))
    for line in (HERE/'massen7.txt').read_text().splitlines():
        mass, *members = map(int, line.split())
        check(mass > 0 and tuple(members) in rows, 'unzulässige Bahn')
        for v in members:
            load[v] += mass
    w = load[2::3]
    check(load[0] == 2*w[0] and load[1] == 0, 'konstanter Typ')
    for i in range(1, len(counts)):
        check(load[3*i:3*i+3] == [w[i]]*3, 'inkonsistente Masse')
    total, good = sum(w), sum(x for c,x in zip(counts, w) if c)
    check((total, good) == (127, 1), 'scharfe Schranke')
    return dict(total=total, good=good)


def verify(K, y):
    k = K.ring
    types, rows = system(k)
    counts = [count(K, t) for t in types]
    check(sum(1 for c in counts if c) == K.extensions, 'Fortsetzungen')
    check(len(y) == 3*len(types), 'Gewichte')
    if k%2 == 0:
        check(y[0] == y[1] and y[2] >= 0, 'Konstante')
    for row in rows:
        check(sum(y[j] for j in row) >= 0, 'negative Bahn')
    costs = [sum(y[3*i:3*i+3]) for i in range(len(types))]
    a = min(-v for v,c in zip(costs,counts) if not c)
    b = max([0]+[v for v,c in zip(costs,counts) if c])
    check(a > 0 and b <= (2**(k-1)-2)*a, 'Quotient')
    result = dict(types=len(types), distinct_rows=len(rows), a=a, b=b)
    if K.number == 7:
        result['model'] = extremal(rows, counts)
    return result


def exported(confs, path, results):
    rows = iter(path.read_text().splitlines())
    checked = {}
    for line in rows:
        i, n = map(int, line.split())
        check(1 <= i <= 7 and i not in checked, 'Auswahl')
        y = [v for _ in range(n) for v in map(int, next(rows).split())]
        rec = verify(confs[i], y)
        check([rec['a'], rec['b']] == results[i][5:7], 'Abweichung zur C++-Prüfung')
        checked[i] = rec
    check(set(checked) == set(range(1, 8)), 'Gegenprobe unvollständig')
    return checked


if __name__ == '__main__':
    print(verify(patches()[7], list(map(int,(HERE/'preise7.txt').read_text().split()))))
