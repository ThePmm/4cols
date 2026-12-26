"""Die kleinen Trennkreise und ein unabhängiger Test der Randbahnen.

Die Farben sind 0,1,2,3. Ein Randtyp ist eine Knotenfärbung, bei der die
Farben in der Reihenfolge ihres ersten Auftretens benannt werden.
"""
from itertools import product
from lokal import check


def normal(t):
    names = {}
    return tuple(names.setdefault(c, len(names)) for c in t)


def nc_matchings(indices):
    if not indices:
        yield ()
    for j in range(1, len(indices), 2):
        for left in nc_matchings(indices[1:j]):
            for right in nc_matchings(indices[j+1:]):
                yield ((indices[0], indices[j]),) + left + right


def orbit(t, p, matching):
    k = len(t)
    for switches in product(range(2), repeat=len(matching)):
        word = [t[i] ^ t[(i+1)%k] for i in range(k)]
        for (u, v), swap in zip(matching, switches):
            if swap:
                word[u] ^= p
                word[v] ^= p
        col = [0]
        for w in word:
            col.append(col[-1] ^ w)
        check(col.pop() == 0, 'offener Rand')
        yield normal(col)


def data(k):
    types = [t for t in product(range(4), repeat=k)
             if all(t[i-1] != t[i] for i in range(k)) and normal(t) == t]
    number = {t:i for i, t in enumerate(types)}
    need = []
    for t in types:
        by_p = []
        for p in (1, 2, 3):
            idx = tuple(i for i in range(k) if t[i] ^ t[(i+1)%k] != p)
            check(len(idx)%2 == 0, 'Parität')
            possibilities = []
            for M in nc_matchings(idx):
                possibilities.append(frozenset(number[s] for s in orbit(t, p, M)))
            by_p.append(possibilities)
        need.append(by_p)
    return types, need


def pentagon(types, need, fits):
    """Prüft auch die kurze Klassifikation aus dem Beweistext."""
    at = {}
    for j, t in enumerate(types):
        if len(set(t)) == 3:
            i = next(i for i, a in enumerate(t) if t.count(a) == 1)
            at['A', i] = j
        else:
            i = next(i for i in range(5) if t[i-1] == t[(i+1)%5])
            at['B', i] = j
    A = lambda i: at['A', i%5]
    B = lambda i: at['B', i%5]
    families = [{A(i) for i in range(5)}]
    for i in range(5):
        families.append({A(i), B(i), B(i-2), B(i+2)})
        families.append({A(i-1), A(i), A(i+1), B(i-2), B(i+2)})
        for x, tests in ((A(i), [{A(i+h), B(i+2*h)} for h in (-1,1)]),
                         (B(i), [{B(i+2*h), A(i-2*h)} for h in (-1,1)])):
            for test in tests:
                check(any(all(test & o for o in opt) for opt in need[x]), 'Wechselregel')
    check(all(any(f <= s for f in families) for s in fits), 'fehlende Familie')
    check(all(f & g for f in families for g in families), 'disjunkte Familien')


def small(k):
    types, need = data(k)
    # Für jede Ecke die Triangulierung mit allen Diagonalen von dieser Ecke.
    tests = [{j for j, t in enumerate(types) if t.count(t[i]) == 1} for i in range(k)]
    if k == 5:
        # Zusätzlich ein neuer innerer Knoten an allen fünf Ecken.
        tests.append({j for j, t in enumerate(types) if len(set(t)) == 3})
    consistent, fits = [], []
    for mask in range(1, 1 << len(types)):
        s = {i for i in range(len(types)) if mask >> i & 1}
        if all(any(o <= s for o in orbits) for i in s for orbits in need[i]):
            consistent.append(s)
            if all(s & test for test in tests):
                fits.append(s)
    check(fits and all(a & b for a in fits for b in fits), 'disjunkte Träger', k)
    if k == 5:
        pentagon(types, need, fits)
    return dict(types=len(types), consistent=len(consistent), fits=len(fits),
                pairs=len(fits)*(len(fits)+1)//2)


if __name__ == '__main__':
    for k in (4, 5):
        print(k, small(k))

