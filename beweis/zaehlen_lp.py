"""Zweite Rechnung für die Gewichte: kleinster erreichbarer Nenner D = b/a.

Portierung des Ring-Aufbaus aus `zaehlen.cpp` (Typen, Blöcke, Bahnen) nach
Python, dazu ein exakter Prüfer für Gewichte und ein lineares Programm für den
kleinsten Nenner, den die Bahnenbedingungen überhaupt zulassen.

Der Prüfer hier ist unabhängig vom C++-Programm: er baut die Bahnen aus den
Paarungen neu und rechnet jede Bahnsumme in ganzen Zahlen nach. Gegenprobe:
für Nr. 7 mit `preise7.txt` müssen dieselben Zahlen herauskommen wie in der
Ausgabe von `zaehlen.cpp` (debt 2, gain 252, 980 Bahnen).

Aufrufe (aus `beweis/`):

    python3 zaehlen_lp.py ring 8            # Typen, Blöcke, Bahnen
    python3 zaehlen_lp.py pruefen 7 preise7.txt
    python3 zaehlen_lp.py orbitstat 797     # Bahnen mit/ohne fortsetzbaren Typ
    python3 zaehlen_lp.py ansatz 7          # greift der einfache +K/-1-Ansatz?
    python3 zaehlen_lp.py aggregat 7        # Relaxation «Blocksumme >= 0»
    python3 zaehlen_lp.py lp 797            # kleinster Nenner, grosses LP
    python3 zaehlen_lp.py lp 797 --nur-m 3  # nur Blöcke bis m = 3 (Schranke)
    python3 zaehlen_lp.py machbar 797       # nur Zulässigkeit, ohne Zielfunktion
    python3 zaehlen_lp.py lp 797 --schreiben preise797.txt

Befund vom 24. Dezember: `ring`, `pruefen`, `orbitstat` und `ansatz` laufen
sofort; das LP zu Ring 12 hat 146 686 Zeilen, 66 433 Spalten und 1,45 Mio
Nichtnullen und lief mit HiGHS in dieser Sitzung nicht durch. `--nur-m 3` ist
unbeschränkt (t = 1, also wertlos), `aggregat` lässt für Nr. 7 Nenner 1,46 zu
und ist damit zu schwach. Einfache Projektions- und Koordinatenverfahren
(Hildreth) konvergierten zu langsam und sind wieder entfernt.

Für Nr. 797 wird das LP nicht gebraucht: `zaehlen.cpp` erzeugt mit den
Parametern aus `parameter.tsv` (468 24 620) Gewichte mit b/a = 1962,9. Das LP
würde nur den kleinsten möglichen Nenner liefern.
"""
from __future__ import annotations

import sys
from functools import lru_cache

import numpy as np

from lokal import HERE, check, patches

UNIT = 1 << 47


# ---------------------------------------------------------------- Typen ----
@lru_cache(maxsize=None)
def ring_types(k):
    """Differenzenwörter der Länge k mit Summe null, benannt nach Erstvorkommen.

    Wie `Ring::enumerate`: die Buchstaben 1..3 werden nach ihrem ersten
    Auftreten umbenannt, das erste Zeichen ist damit immer 1 (Codeziffer 0).
    Verlangt wird, dass das XOR der Differenzen null ist, also das Wort zu
    einem geschlossenen Umlauf passt.
    """
    p = 3 ** (k - 1)
    ids = [-1] * p
    types = 0

    def walk(pos, high, acc, code):
        nonlocal types
        if pos == k:
            if acc == 0:
                ids[code] = types
                types += 1
            return
        for c in range(1, min(3, high + 1) + 1):
            walk(pos + 1, max(high, c), acc ^ c, code * 3 + c - 1)

    walk(0, 0, 0, 0)
    check(types == (3 * p + (-3 if k % 2 else 15)) // 24, 'Typenzahl', k, types)
    return ids, types


def trits(word):
    """Code eines Differenzenworts, Buchstaben nach Erstvorkommen benannt."""
    name = [-1, -1, -1, -1]
    nxt = 0
    code = 0
    for w in word:
        v = name[w]
        if v < 0:
            v = name[w] = nxt
            nxt += 1
        code = 3 * code + v
    return code


# --------------------------------------------------------------- Bahnen ----
@lru_cache(maxsize=None)
def matchings(first, end):
    """Nichtkreuzende Paarungen, Ordnung wie in `matchings()` von zaehlen.cpp."""
    if first == end:
        return ((),)
    out = []
    for j in range(first + 1, end, 2):
        for a in matchings(first + 1, j):
            for b in matchings(j + 1, end):
                out.append(((first, j),) + a + b)
    return tuple(out)


@lru_cache(maxsize=None)
def orbits(m):
    """Bahnzerlegung des m-Systems: Breite 2^(m-1), je Paarung volle Abdeckung.

    Entspricht `Orbits::init`. `flat` besteht aus Blöcken der Länge `width`,
    jeder Block ist eine Bahn; die Einträge sind Nummern im Blockindex.
    """
    width = 1 << (m - 1)
    size = width * width
    flat = []
    for pairing in matchings(0, 2 * m):
        used = [False] * size
        before = len(flat)
        for x in range(size):
            if used[x]:
                continue
            row = [x]
            for j in range(1, m):
                a, b = pairing[j]          # das Paar der ersten Kante bleibt
                mask = ((1 << (a - 1)) | (1 << (b - 1))) & (size - 1)
                old = len(row)
                for i in range(old):
                    row.append(row[i] ^ mask)
            check(len(row) == width, 'Bahnbreite', m)
            for y in row:
                check(not used[y], 'doppelte Bahn', m)
                used[y] = True
                flat.append(y)
        check(len(flat) == before + size, 'fehlende Bahn', m)
    return width, tuple(flat)


class Ring:
    """Typen, Blöcke und Bahnen zu einer Ringlänge, wie im Zähler aufgebaut."""

    def __init__(self, k):
        check(4 <= k <= 15, 'Ringlänge', k)
        self.k = k
        self.ids, self.types = ring_types(k)
        self.blocks = []            # je Block: (m, Typen, Spalten, Träger)
        self.width = {}
        self.flat = {}
        self.orbits = 0
        seen = [0] * self.types
        for s in range(1, 1 << k):
            b = bin(s).count('1')
            if b % 2:
                continue
            m = b // 2
            pos = [i for i in range(k) if (s >> i) & 1]
            index, slots = [], []
            word = [3] * k
            word[pos[0]] = 1
            for x in range(1 << (b - 2)):
                for j in range(1, b - 1):
                    word[pos[j]] = 1 + ((x >> (j - 1)) & 1)
                word[pos[b - 1]] = 1 + ((k + bin(x).count('1')) & 1)
                i = self.ids[trits(word)]
                check(i >= 0, 'Parität', s, x)
                index.append(i)
                slots.append(seen[i])
                seen[i] += 2 if (b == k and x == 0) else 1
            # Bahnen zum Grad m einmal je Ringlänge berechnen
            if m not in self.width:
                self.width[m], self.flat[m] = orbits(m)
            check(len(index) == self.width[m] ** 2, 'Blockbreite', s)
            for o in range(0, len(self.flat[m]), self.width[m]):
                self.orbits += 1
            self.blocks.append((m, tuple(index), tuple(slots)))
        for i in range(self.types):
            check(seen[i] == (2 if (i == 0 and k % 2 == 0) else 3), 'Trägerzahl', i)

    def columns(self, block):
        """Spaltennummern 3*i+slot je Blockeintrag."""
        _, index, slots = block
        return [3 * index[j] + slots[j] for j in range(len(index))]

    def verify(self, y, count):
        """Portierung von `verify()`: Bahnsummen, debt, gain, Bahnenzahl."""
        check(len(y) == 3 * self.types, 'Geldwerte', len(y), 3 * self.types)
        for q in y:
            check(-UNIT < q < UNIT, 'zu grosser Preis', q)
        debt = None
        gain = 0
        for i in range(self.types):
            s = y[3 * i] + y[3 * i + 1] + y[3 * i + 2]
            if count[i] == 0:
                debt = -s if debt is None else min(debt, -s)
            else:
                gain = max(gain, s)
        check(debt is not None and debt > 0, 'kein positiver Betrag', debt)
        if self.k % 2 == 0:
            check(y[0] == y[1] and y[2] >= 0, 'konstantes Wort')
        orbits = 0
        for block in self.blocks:
            m = block[0]
            w = self.width[m]
            cols = self.columns(block)
            u = [y[c] for c in cols]
            flat = self.flat[m]
            for start in range(0, len(flat), w):
                s = 0
                for q in range(w):
                    s += u[flat[start + q]]
                check(s >= 0, 'negative Bahnsumme', orbits, s)
                orbits += 1
        return debt, gain, orbits

    def matrix(self, nur_m=None):
        """Bahnzeilen als (Zeilen, Spalten), für das LP.

        `nur_m` lässt nur Blöcke bis zu diesem Grad zu. Das ist eine
        Teilmenge der Bedingungen: das Optimum wird dadurch höchstens grösser,
        der Nenner also höchstens kleiner. Brauchbar als obere Schranke.
        """
        rows, cols = [], []
        row = 0
        for block in self.blocks:
            if nur_m is not None and block[0] > nur_m:
                continue
            w = self.width[block[0]]
            blockcols = self.columns(block)
            flat = self.flat[block[0]]
            for start in range(0, len(flat), w):
                rows.extend([row] * w)
                cols.extend(blockcols[flat[start + q]] for q in range(w))
                row += 1
        return (np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32), row)


# ------------------------------------------------------------ Zählvektor ----
def counts(patch, ring):
    """Portierung von `Ring::extend`: welche Ringtypen die Konfiguration fortsetzt.

    Ein festes Dreieck erhält die Farben 0, 1 und 2; jede vollständige Färbung
    ist durch genau eine Farbpermutation auf diese Form bringbar. Gezählt wird
    deshalb nur ein Vertreter je Bahn unter den 24 Permutationen.
    """
    k = patch.ring
    adj = {v: [w - 1 for w in nb] for v, nb in patch.adj.items()}
    adj = [adj[v] for v in range(1, len(adj) + 1)]
    n = len(adj)
    color = [-1] * n
    order = [0, 1, adj[0][1]]
    for j in range(3):
        for t in range(j):
            check(order[t] in adj[order[j]], 'Startdreieck')
    for j in range(3):
        color[order[j]] = j
    earlier = [[] for _ in range(n)]
    for j in range(3, n):
        best, score = -1, -1
        for u in range(n):
            if color[u] >= 0:
                continue
            s = 1 if u >= k else 0
            for y in adj[u]:
                if color[y] >= 0:
                    s += 2
            if s > score:
                score, best = s, u
        check(best >= 0, 'Reihenfolge')
        order.append(best)
        for y in adj[best]:
            if color[y] >= 0:
                earlier[best].append(y)
        color[best] = 0
    count = [0] * ring.types
    seen = 0

    def walk(j):
        nonlocal seen
        if j == n:
            word = [color[i] ^ color[(i + 1) % k] for i in range(k)]
            h = ring.ids[trits(word)]
            check(h >= 0, 'Färbung')
            count[h] += 1
            seen += 1
            return
        u = order[j]
        avail = 15
        for y in earlier[u]:
            avail &= ~(1 << color[y])
        while avail:
            bit = avail & -avail
            avail ^= bit
            color[u] = bit.bit_length() - 1
            walk(j + 1)
        color[u] = -1

    walk(3)
    check(sum(1 for c in count if c) == patch.extensions,
          'Anzahl fortsetzbarer Typen', sum(1 for c in count if c), patch.extensions)
    return count, seen


# ------------------------------------------------------------------- LP ----
def best_denominator(ring, count, orbit_slack=0.0, good_bound=1.0, verbose=False,
                     y0=None, nur_m=None, only=None):
    """Kleinster Nenner D = gain/debt, den die Bahnenbedingungen zulassen.

    Gesucht sind reelle Gewichte y mit
      Bahnsumme >= orbit_slack,  g(t) <= good_bound auf guten Typen,
      g(t) <= -t auf den übrigen Typen.
    Der Kehrwert des Optimums t ist der Nenner; ganzzahlige Gewichte mit
    diesem Nenner entstehen nachher durch Skalieren und Runden.
    """
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    T = ring.types
    rows, cols, nrows = ring.matrix(nur_m)
    data = -np.ones(len(rows))
    orbit = coo_matrix((data, (rows, cols)), shape=(nrows, 3 * T + 1))
    col = 3 * T
    bad = [i for i in range(T) if count[i] == 0]
    good = [i for i in range(T) if count[i] > 0]
    ri, ci, dv, bi = [], [], [], []
    row = 0
    for i in bad:
        for a in range(3):
            ri.append(row)
            ci.append(3 * i + a)
            dv.append(1.0)
        ri.append(row)
        ci.append(col)
        dv.append(1.0)                 # g(t) + t <= 0
        bi.append(row)
        row += 1
    for i in good:
        for a in range(3):
            ri.append(row)
            ci.append(3 * i + a)
            dv.append(1.0)             # g(t) <= good_bound
        bi.append(row)
        row += 1
    part = coo_matrix((dv, (ri, ci)), shape=(row, 3 * T + 1)).tocsr()
    from scipy.sparse import vstack
    A_ub = vstack([orbit.tocsr(), part]).tocsc()
    b_ub = np.concatenate([np.full(nrows, -orbit_slack), np.zeros(row)])
    b_ub[nrows + len(bad):] = good_bound
    A_eq = None
    b_eq = None
    if ring.k % 2 == 0:
        A_eq = coo_matrix(([1.0, -1.0], ([0, 0], [0, 1])), shape=(1, 3 * T + 1)).tocsc()
        b_eq = np.zeros(1)
    c = np.zeros(3 * T + 1)
    c[col] = -1.0
    lo = np.full(3 * T + 1, -1e6)
    hi = np.full(3 * T + 1, 1e6)
    lo[col] = 0.0
    hi[col] = 1.0            # t <= 1 hält das LP beschränkt und gut konditioniert
    if ring.k % 2 == 0:
        lo[2] = 0.0
    if verbose:
        print(f'  LP: {A_ub.shape[0]} Zeilen, {A_ub.shape[1]} Spalten, '
              f'{A_ub.nnz} Nichtnullen', flush=True)
    if y0 is not None:
        # Diagnose: einen bekannten Punkt gegen die Nebenbedingungen halten.
        x = np.concatenate([np.asarray(y0, dtype=float), [0.0]])
        return A_ub @ x - b_ub, (A_eq @ x - b_eq if A_eq is not None else None), x
    for methode in ((only,) if only else ('highs', 'highs-ipm', 'highs-ds')):
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                      bounds=list(zip(lo, hi)), method=methode)
        if res.status == 0:
            if verbose:
                print(f'  gelöst mit {methode}', flush=True)
            return -res.fun, res.x[:3 * T]
        if verbose:
            print(f'  {methode}: Status {res.status}, {res.message}', flush=True)
    raise ValueError('LP: kein Löser erfolgreich')


def integer_weights(y, scale):
    """Skalieren und runden; Rückgabe als ganze Zahlen."""
    return [int(round(scale * v)) for v in y]


def load_prices(path):
    return [int(w) for w in path.read_text().split()]


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    what = argv[1]
    if what == 'ring':
        ring = Ring(int(argv[2]))
        print(f'k={ring.k} Typen={ring.types} Bahnen={ring.orbits} '
              f'Blöcke={len(ring.blocks)}')
        for m in sorted(ring.width):
            print(f'  m={m}: Breite {ring.width[m]}, '
                  f'Bahnen je Block {len(ring.flat[m]) // ring.width[m]}')
        return 0
    if what == 'pruefen':
        ring = Ring(patches()[int(argv[2])].ring)
        y = load_prices(HERE / argv[3])
        patch = patches()[int(argv[2])]
        count, seen = counts(patch, ring)
        debt, gain, n = ring.verify(y, count)
        print(f'Nr. {patch.number}: Ring {ring.k}, Typen {ring.types}, '
              f'Färbungen {seen}, gute Typen {sum(1 for c in count if c)}')
        print(f'  debt {debt}, gain {gain}, Bahnen {n}, '
              f'Nenner {(gain + debt) / debt:.6f}')
        return 0
    if what == 'punkt':
        number = int(argv[2])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, _ = counts(patch, ring)
        y = load_prices(HERE / argv[3])
        good = max(sum(y[3 * i + a] for a in range(3))
                   for i in range(ring.types) if count[i])
        scale = 1.0 / good if good > 0 else 1.0
        y = [v * scale for v in y]
        print(f'Nr. {number}: Punkt skaliert mit {scale:.6g}, '
              f'gute Typen {sum(1 for c in count if c)}')
        slack, eq, x = best_denominator(ring, count, y0=y)
        print(f'  max. Verletzung Bahn/Typ: {slack.max():.6g}')
        print(f'  Zeilen mit Verletzung: {int((slack > 1e-9).sum())} von {len(slack)}')
        print(f'  Gleichung: {None if eq is None else eq}')
        return 0
    if what == 'orbitstat':
        number = int(argv[2])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, seen = counts(patch, ring)
        nur_gut = nur_schlecht = gemischt = 0
        for block in ring.blocks:
            w = ring.width[block[0]]
            index = block[1]
            flat = ring.flat[block[0]]
            for start in range(0, len(flat), w):
                gut = sum(1 for q in range(w) if count[index[flat[start + q]]])
                if gut == w:
                    nur_gut += 1
                elif gut == 0:
                    nur_schlecht += 1
                else:
                    gemischt += 1
        print(f'Nr. {number}: Ring {ring.k}, Bahnen {ring.orbits}')
        print(f'  nur gute Typen {nur_gut}, gemischt {gemischt}, '
              f'nur übrige {nur_schlecht}')
        return 0
    if what == 'ansatz':
        number = int(argv[2])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, seen = counts(patch, ring)
        T = ring.types
        Q = (1 << (ring.k - 1)) - 2
        print(f'Nr. {number}: Ring {ring.k}, Typen {T}, Färbungen {seen}, '
              f'gute Typen {sum(1 for c in count if c)}', flush=True)
        leer = 0
        for block in ring.blocks:
            w = ring.width[block[0]]
            index = block[1]
            flat = ring.flat[block[0]]
            for start in range(0, len(flat), w):
                if not any(count[index[flat[start + q]]] for q in range(w)):
                    leer += 1
        print(f'  Bahnen ohne fortsetzbaren Typ: {leer} von {ring.orbits}',
              flush=True)
        if leer:
            print('  Der einfache Ansatz greift hier nicht.')
            return 0
        hoch = (Q * 3 - 6) // 3 // 1000 * 1000 or 681
        hoch = max(1, min(hoch, (Q - 9) // 3))
        y = []
        for i in range(T):
            if count[i]:
                v = hoch
                y += [v, v, v]
            else:
                y += [-1, -1, -1]
        if ring.k % 2 == 0 and not count[0]:
            y[2] = 0                      # leerer Träger: nichtnegativ
        debt, gain, n = ring.verify(y, count)
        print(f'  Ansatz: gute {hoch}, übrige -1 → debt {debt}, gain {gain}, '
              f'Bahnen {n}, b/a = {gain / debt:.4f} (Schranke {Q})')
        if gain <= Q * debt and '--schreiben' in argv:
            out = HERE.parent / 'beweis' / argv[argv.index('--schreiben') + 1]
            out.write_text('\n'.join(' '.join(str(y[3 * i + a]) for a in range(3))
                                     for i in range(T)) + '\n')
            print(f'  geschrieben: {out}')
        return 0
    if what == 'aggregat':
        # Relaxation: je Block und Paarung ist die Summe der Bahnsummen die
        # Blocksumme; aus "jede Bahnsumme >= 0" folgt also "Blocksumme >= 0".
        # Das sind nur 2^(k-1)-1 Zeilen. Fällt das Optimum hier unter
        # 1/(2^(k-1)-2), ist der Nenner für dieses System unerreichbar.
        number = int(argv[2])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, seen = counts(patch, ring)
        T = ring.types
        Q = (1 << (ring.k - 1)) - 2
        print(f'Nr. {number}: Ring {ring.k}, Typen {T}, Färbungen {seen}, '
              f'gute Typen {sum(1 for c in count if c)}, Schranke {Q}',
              flush=True)
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix, vstack

        ri, ci = [], []
        row = 0
        for block in ring.blocks:
            for col in ring.columns(block):
                ri.append(row)
                ci.append(col)
            row += 1
        nbloecke = row
        orbit = coo_matrix((-np.ones(len(ri)), (ri, ci)),
                           shape=(nbloecke, 3 * T + 1)).tocsr()
        ri, ci = [], []
        row = 0
        for i in range(T):
            for a in range(3):
                ri.append(row)
                ci.append(3 * i + a)
            if count[i] == 0:
                ri.append(row)
                ci.append(3 * T)          # g(t) + t <= 0
            row += 1
        part = coo_matrix((np.ones(len(ri)), (ri, ci)),
                          shape=(row, 3 * T + 1)).tocsr()
        A_ub = vstack([orbit, part]).tocsc()
        b_ub = np.zeros(nbloecke + row)
        b_ub[[nbloecke + i for i in range(T) if count[i] > 0]] = 1.0
        A_eq = b_eq = None
        if ring.k % 2 == 0:
            A_eq = coo_matrix(([1.0, -1.0], ([0, 0], [0, 1])),
                              shape=(1, 3 * T + 1)).tocsc()
            b_eq = np.zeros(1)
        c = np.zeros(3 * T + 1)
        c[3 * T] = -1.0
        lo = np.full(3 * T + 1, -1e6)
        hi = np.full(3 * T + 1, 1e6)
        lo[3 * T], hi[3 * T] = 0.0, 1.0
        if ring.k % 2 == 0:
            lo[2] = 0.0
        print(f'  LP: {A_ub.shape[0]} Zeilen, {A_ub.shape[1]} Spalten, '
              f'{A_ub.nnz} Nichtnullen', flush=True)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                      bounds=list(zip(lo, hi)), method='highs')
        if res.status != 0:
            print(f'  LP-Status {res.status}: {res.message}')
            return 1
        t = -res.fun
        print(f'  bestes t = {t:.10g}, Nenner D = {1/t:.4f}, Schranke {Q}')
        if 1 / t > Q:
            print(f'  Ergebnis: der Nenner {Q} ist schon für die Aggregat-'
                  f'Relaxation unerreichbar → für das volle System erst recht.')
        else:
            print('  Ergebnis: die Relaxation lässt den Nenner zu; über das '
                  'volle System ist damit nichts entschieden.')
        return 0
    if what == 'machbar':
        # Nur Zulässigkeit: gibt es Preise mit Bahnsumme >= 0, g(t) <= Q auf
        # den fortsetzbaren und g(t) <= -1 auf den übrigen Typen? Das ist
        # genau die Frage, ob der Nenner Q erreichbar ist.
        number = int(argv[2])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, seen = counts(patch, ring)
        T = ring.types
        Q = (1 << (ring.k - 1)) - 2
        print(f'Nr. {number}: Ring {ring.k}, Typen {T}, Färbungen {seen}, '
              f'gute Typen {sum(1 for c in count if c)}', flush=True)
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix, vstack

        rows, cols, nrows = ring.matrix()
        orbit = coo_matrix((-np.ones(len(rows)), (rows, cols)),
                           shape=(nrows, 3 * T)).tocsr()
        ri, ci, bi = [], [], []
        row = 0
        for i in range(T):
            for a in range(3):
                ri.append(row)
                ci.append(3 * i + a)
            bi.append(row)
            row += 1
        part = coo_matrix((np.ones(len(ri)), (ri, ci)), shape=(row, 3 * T)).tocsr()
        A_ub = vstack([orbit, part]).tocsc()
        b_ub = np.zeros(nrows + row)
        b_ub[nrows:][~np.array([count[i] > 0 for i in range(T)])] = -1.0
        b_ub[nrows:][np.array([count[i] > 0 for i in range(T)])] = Q
        A_eq = b_eq = None
        if ring.k % 2 == 0:
            A_eq = coo_matrix(([1.0, -1.0], ([0, 0], [0, 1])),
                              shape=(1, 3 * T)).tocsc()
            b_eq = np.zeros(1)
        lo = np.full(3 * T, -1e6)
        hi = np.full(3 * T, 1e6)
        if ring.k % 2 == 0:
            lo[2] = 0.0
        print(f'  System: {nrows} Bahnzeilen, {3 * T} Preise, Schranke {Q}',
              flush=True)
        for methode in (('highs-ipm', 'highs') if '--ipm' in argv
                        else ('highs', 'highs-ipm')):
            res = linprog(np.zeros(3 * T), A_ub=A_ub, b_ub=b_ub,
                          A_eq=A_eq, b_eq=b_eq,
                          bounds=list(zip(lo, hi)), method=methode)
            print(f'  {methode}: Status {res.status} — {res.message}', flush=True)
            if res.status == 2:
                print(f'  unzulässig: kein Preissatz mit Nenner <= {Q}')
                return 0
            if res.status != 0:
                continue
            y = res.x
            gut = max(sum(y[3 * i + a] for a in range(3))
                      for i in range(T) if count[i])
            schlecht = min(sum(y[3 * i + a] for a in range(3))
                           for i in range(T) if not count[i])
            print(f'  zulässig ({methode}): b <= {gut:.6g}, a >= {-schlecht:.6g}, '
                  f'Nenner {(gut - schlecht) / -schlecht:.4f}')
            return 0
        return 1
    if what == 'lp':
        number = int(argv[2])
        nur_m = None
        if '--nur-m' in argv:
            nur_m = int(argv[argv.index('--nur-m') + 1])
        patch = patches()[number]
        ring = Ring(patch.ring)
        count, seen = counts(patch, ring)
        good = sum(1 for c in count if c)
        print(f'Nr. {number}: Ring {ring.k}, Typen {ring.types}, '
              f'Färbungen {seen}, gute Typen {good}', flush=True)
        if nur_m is not None:
            print(f'  nur Blöcke bis m = {nur_m}: das ist eine Teilmenge der '
                  f'Bedingungen, D wird also höchstens kleiner', flush=True)
        t, y = best_denominator(ring, count, verbose=True, nur_m=nur_m,
                                only=('highs-ipm' if '--ipm' in argv else None))
        Q = (1 << (ring.k - 1)) - 2
        print(f'  bestes t = {t:.10g}, Nenner D = {1/t:.4f}, Schranke Q = {Q}',
              flush=True)
        if 1 / t > Q:
            print('  Ergebnis: kein Satz von Gewichten erreicht den Nenner Q.')
            return 0
        print('  Ergebnis: der Nenner Q ist erreichbar; ganzzahlige Gewichte '
              'werden gesucht.')
        if '--schreiben' in argv:
            limit = (UNIT // 4) / max(abs(v) for v in y)
            scale = min(10 ** 8, max(64, int(limit)))
            while scale >= 64:
                y_int = integer_weights(y, scale)
                try:
                    debt, gain, n = ring.verify(y_int, count)
                except ValueError:
                    scale //= 2
                    continue
                print(f'  Skala {scale}: debt {debt}, gain {gain}, Bahnen {n}, '
                      f'Nenner {(gain + debt) / debt:.4f}')
                if gain <= Q * debt:
                    out = HERE.parent / 'beweis' / argv[argv.index('--schreiben') + 1]
                    out.write_text('\n'.join(' '.join(str(y_int[3 * i + a])
                                                        for a in range(3))
                                             for i in range(ring.types)) + '\n')
                    print(f'  geschrieben: {out}')
                    return 0
                scale //= 2
            print('  kein ganzzahliger Satz mit der Schranke')
            return 1
        return 0
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv))
