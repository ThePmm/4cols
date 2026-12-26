"""Gegenproben für ringlib: Tabellen gegen Brute-Force, Kettenstruktur gegen echte Färbungen."""
import random
import sys

from ringlib import (CLS, NearTri, is_consistent, n_types, nc_partitions, nc_with_kreweras,
                     ring_types, run_ops, runs_of)


def random_ops(rng, steps, kmax):
    ops = []
    k = 3
    for _ in range(steps):
        if k >= kmax or (k > 3 and rng.random() < 0.45):
            i = rng.randrange(k)
            ops.append(('C', i))
            k -= 1
        else:
            i = rng.randrange(k)
            ops.append(('E', i))
            k += 1
    return ops


def test_counts():
    assert [n_types(k) for k in range(3, 10)] == [1, 4, 10, 31, 91, 274, 820]
    assert [len(nc_partitions(m)) for m in range(1, 6)] == [1, 2, 5, 14, 42]
    print("ok  Anzahl Typen und nichtkreuzender Partitionen")


def test_tables(rng=None, trials=300):
    if rng is None:
        rng = random.Random(1)
    for _ in range(trials):
        ops = random_ops(rng, rng.randrange(1, 12), 7)
        k, v = run_ops(ops)
        g = NearTri().apply(ops)
        assert g.k == k
        assert (g.nvec() == v).all(), (ops, g.nvec(), v)
    print(f"ok  Operatortabellen stimmen mit Brute-Force überein ({trials} Graphen)")


def components(g, col, th, cls):
    """Zusammenhangskomponenten der Knoten einer Farbklasse."""
    comp = {}
    for s in range(g.n):
        if CLS[th][col[s]] != cls or s in comp:
            continue
        stack = [s]
        comp[s] = s
        while stack:
            u = stack.pop()
            for w in g.adj[u]:
                if w not in comp and CLS[th][col[w]] == cls:
                    comp[w] = s
                    stack.append(w)
    return comp


def test_chain_structure(rng=None, trials=120):
    if rng is None:
        rng = random.Random(1)
    """Die Zusammenhangsstruktur der Ketten ist stets (pi, Kreweras(pi))."""
    checked = 0
    for _ in range(trials):
        ops = random_ops(rng, rng.randrange(3, 13), 8)
        g = NearTri().apply(ops)
        if g.multi:
            continue
        for t in ring_types(g.k):
            for col in g.all_colorings(t):
                for th in range(3):
                    runs = runs_of(t, th)
                    if runs is None:
                        continue
                    m = len(runs) // 2
                    c0 = components(g, col, th, CLS[th][t[runs[0][0]]])
                    c1 = components(g, col, th, CLS[th][t[runs[1][0]]])
                    ev = [c0[g.ring[runs[2 * a][0]]] for a in range(m)]
                    od = [c1[g.ring[runs[2 * a + 1][0]]] for a in range(m)]

                    def part(labels):
                        d = {}
                        for a, lab in enumerate(labels):
                            d.setdefault(lab, []).append(a)
                        return frozenset(tuple(b) for b in d.values())

                    pe, po = part(ev), part(od)
                    found = False
                    for p, kr in nc_with_kreweras(m):
                        if frozenset(p) == pe:
                            assert frozenset(kr) == po, (ops, t, th, pe, po, kr)
                            found = True
                    assert found, (ops, t, th, pe)
                    checked += 1
    print(f"ok  Kettenstruktur = (pi, Kreweras(pi)) in {checked} Fällen")


def test_consistency(rng=None, trials=300):
    if rng is None:
        rng = random.Random(1)
    for _ in range(trials):
        ops = random_ops(rng, rng.randrange(1, 25), 8)
        k, v = run_ops(ops)
        assert v.sum() > 0
        assert is_consistent(k, v > 0), ops
    print(f"ok  Phi(G) ist Kempe-konsistent ({trials} Graphen)")


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    test_counts()
    test_tables(rng)
    test_chain_structure(rng)
    test_consistency(rng)
