"""Prüfung der lokalen Ungleichungen mit der Python-Standardbibliothek.

Die Bilder in bilder.txt sind nur Vorschläge. Jedes Bild wird als
induzierte Teilzeichnung eines abstrakten Rads nachgeprüft. Die Fallbäume
verwenden danach ausschliesslich Intervallschnitte, Symmetrie und diese
einzeln geprüften Gradmuster. Die letzte Rechnung gilt auf einem offenen
Streifen und hat keine feste Zahl von Speichen als Voraussetzung.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
DATA = HERE / 'daten'
if DATA.is_dir():
    LIST = DATA / 'U.conf'
    RULES = DATA / 'regeln'
    TREES = DATA
else:
    LIST = PROJECT / 'results/v19_work/s5_kopf.conf'
    RULES = PROJECT / 'src/discharge/v19_regeln_ring15'
    TREES = LIST.parent / 's5/final/r2'


def check(ok, *info):
    if not ok:
        raise ValueError(*info)


def cycle(L):
    return zip(L, L[1:] + L[:1])


def components(vertices, adj):
    unseen = set(vertices)
    k = 0
    while unseen:
        queue = [unseen.pop()]
        k += 1
        for x in queue:
            for y in adj[x]:
                if y in unseen:
                    queue.append(y)
                    unseen.remove(y)
    return k


@dataclass
class Patch:
    number: int
    ring: int
    extensions: int
    adj: dict

    @property
    def core(self):
        return range(self.ring+1, len(self.adj)+1)

    def inspect(self):
        """Rotationssystem mit einer k-Eck-Fläche und sonst Dreiecken."""
        a, k, core = self.adj, self.ring, set(self.core)
        check(6 <= k <= 15 and 4 <= len(core) <= 14, self.number, 'Grösse')
        check(components(core, a) == 1, 'Kern nicht zusammenhängend')
        check(sum(map(len, a.values())) == 2*(3*len(a)-3-k), 'Euler')
        triangles = set()
        cuts = 0
        length = 0
        for v, nb in a.items():
            check(v not in nb and len(set(nb)) == len(nb), 'Schlinge oder Mehrfachkante')
            check(all(v in a[w] for w in nb), 'keine Gegenkante')
            if v <= k:
                check(nb[0] == v%k+1 and nb[-1] == (v-2)%k+1, 'Randumlauf')
                check(len(nb) >= 3 and set(nb[1:-1]) <= core, 'Sehne')
                pairs = zip(nb, nb[1:])
            else:
                check(5 <= len(nb) <= 11, 'Kerngrad')
                gaps = sum(x in core and y <= k for x, y in cycle(nb))
                outer = sum(x <= k for x in nb)
                parts = components(core - {v}, a)
                check((parts == 1 and gaps == int(outer > 0)) or
                      (parts == 2 and gaps == outer == 2), 'Rand oder Schnittknoten')
                if parts == 2:
                    cuts += 1
                elif outer:
                    length += outer-1
                # Jede Kernkante liegt in mindestens einem Kerndreieck.
                for j, w in enumerate(nb):
                    if w in core:
                        check(nb[j-1] in core or nb[(j+1)%len(nb)] in core, 'Brücke im Kern')
                pairs = cycle(nb)
            triangles.update((v, x, y) for x, y in pairs)
        check(all((x, y, v) in triangles for v, x, y in triangles), 'Dreiecke')
        check(length == k, 'falsche Ringlänge')
        return cuts


def patches(path=LIST):
    out = {}
    for block in re.split(r'\n\s*\n', path.read_text().strip()):
        lines = block.splitlines()
        i = int(lines[0])
        n, k, e, rest = map(int, lines[1].split())
        check(i == len(out)+1 and lines[2].strip() == '0' and rest == 0, 'Kopf')
        a = {}
        for v in range(1, n+1):
            j, g, *nb = map(int, lines[2+v].split())
            check(j == v and g == len(nb), 'Nachbarliste')
            a[v] = tuple(nb)
        check(len(list(map(int, ' '.join(lines[3+n:]).split()))) == n, 'Koordinaten')
        out[i] = Patch(i, k, e, a)
    return out


# Vervollständigung eines orientierten Dreiecks über (U[z], V[z]).
# Nummerierung von Steinbergers Regeldatei, ReadOutlets.
U = (0,0,0,1,0,3,2,1,4,3,8,3,0,0,5,6,15,0,7,14,19,2,1,1,1,3,16,20,3)
V = (0,0,1,0,2,0,1,3,2,5,2,9,4,12,0,1,1,13,3,0,0,6,7,22,23,17,1,0,25)


def interval(text):
    lo, hi = int(text[0]), int(text[-1])
    check(len(text) in (1, 2) and 5 <= lo <= hi <= 9, 'Gradintervall')
    return lo, hi  # 9 steht für alle Grade ab 9


def read_rules(path=RULES):
    rows = iter(path.read_text().splitlines())
    rules = []
    for row in rows:
        w = row.strip().split()
        if not w or w[0][0] in '#\\':
            continue
        i = int(w[0])
        check(i == len(rules)+1, 'Regelnummer')
        if w[1:] == ['invert']:
            check(rules and not rules[-1][1], 'Spiegelbild')
            rules.append((i, True, rules[-1][2]))
        else:
            src, dst = map(interval, w[1:])
            more = next(rows).split()
            check(len(more)%2 == 0, 'Regelzeile')
            tests = [(0, src), (1, dst)]
            for z, g in zip(more[::2], more[1::2]):
                j = int(z)
                used = {v for v, _ in tests}
                check(2 <= j < len(U) and j not in used
                      and {U[j], V[j]} <= used, 'Reihenfolge', i, j)
                tests.append((j, interval(g)))
            rules.append((i, False, tests))
    return rules


def rot(p, offset, d):
    if p == 0:
        return 0
    j, i = divmod(p-1, d)
    return j*d+(i+offset)%d+1


def pos(p, d):
    """Speichenplätze, Hüte und Fächer im Abstand von Speiche 1."""
    layer, i = divmod(p-1, d)
    return layer, (i+d//2)%d-d//2


def strip(d, fixed):
    """Dreiecke der durch feste Speichengrade bestimmten Teilzeichnung.

    d=12 bezeichnet hier den offenen Streifen s[-4] bis s[4]. Seine
    Nummerierung ist mit dem Eingabeformat verträglich. Es gibt in diesem
    Streifen keine Schlusskante. In den Bildern und den Regeltests werden
    nur Plätze mit Index zwischen -2 und 2 verwendet.
    """
    tri = {}

    def add(a, b, c):
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            check((x, y) not in tri, 'mehrdeutiges Dreieck')
            tri[x, y] = z

    for i in range(1, d+1):
        j = i%d+1
        if d != 12 or -4 <= pos(i, d)[1] < 4:
            add(0, i, j)
            add(j, i, d+i)
        if i in fixed and (d != 12 or -3 <= pos(i, d)[1] <= 3):
            degree = fixed[i]
            check(5 <= degree <= 8, 'Fächergrad')
            path = [d+(i-2)%d+1] + [r*d+i for r in range(2, degree-3)] + [d+i]
            for x, y in zip(path, path[1:]):
                add(i, x, y)
    return tri


def place(d, rule, plus):
    """Regel an der Kante zur Speiche 1, plus bedeutet Eingang."""
    num, mirror, tests = rule
    hub = int(plus)
    a, b = tests[hub][1]
    if not a <= min(9, d) <= b:
        return None
    at = {hub: 0, 1-hub: 1}
    cond = {1: tests[1-hub][1]}
    fixed = {}

    def assign(p):
        lo, hi = cond[p]
        if 1 <= p <= d and lo == hi and hi <= 8:
            fixed[p] = lo
        if p > 2*d:
            r, j = divmod(p-1, d)
            check(fixed.get(j+1, 0) >= r+4, 'Fächer fehlt', d, num)

    assign(1)
    for z, bounds in tests[2:]:
        a, b = at[U[z]], at[V[z]]
        key = (b, a) if mirror else (a, b)
        p = strip(d, fixed).get(key)
        check(p and p not in cond, 'Platz unbestimmt oder doppelt', num, d, key)
        at[z] = p
        cond[p] = bounds
        assign(p)
    if d == 12:
        check(all(-2 <= pos(p, d)[1] <= 2 for p in cond), 'Streifen verlassen')
    return cond


def outlets(d, rules):
    out = []
    for j, (num, inv, tests) in enumerate(rules):
        for plus in (True, False):
            terms = place(d, rules[j], plus)
            if terms is None:
                continue
            if not inv and (j+1 == len(rules) or not rules[j+1][1]):
                check(terms == place(d, (num, True, tests), plus),
                      'fehlende Spiegelregel', num)
            out.append((num if plus else -num, terms))
    return out


def image(K, d, tokens):
    """Gradmuster eines geprüften Bilds. Fächer tragen den Speichengrad
    als Zusatz. Keine Kante darf von einem noch freien Grad abhängen."""
    check(len(tokens) == len(K.core), 'unvollständiges Bild')
    mapping, req = {}, {}

    def require(p, g):
        check(1 <= p <= 5*d and 5 <= g <= 8, 'Platz oder Grad')
        check(req.setdefault(p, g) == g, 'Widerspruch', p)

    for v, text in zip(K.core, tokens):
        p, *extra = map(int, text.split(':'))
        if p == 0:
            check(d != 12 and len(K.adj[v]) == d, 'Nabe im Bild')
        else:
            require(p, len(K.adj[v]))
        mapping[v] = p
        check(len(extra) == int(p > 2*d), 'Zusatz für Fächer')
        if extra:
            r, j = divmod(p-1, d)
            check(extra[0] >= r+4, 'Fächer existiert nicht')
            require(j+1, extra[0])
    used = set(mapping.values())
    check(len(used) == len(mapping), 'Bild nicht injektiv')
    fixed = {i:g for i, g in req.items() if i <= d}
    if d == 12:
        check(all(abs(pos(p, d)[1]) <= 2 for p in req), 'Bild verlässt Streifen')
    for i in range(1, d+1):
        if {d+(i-2)%d+1, d+i} <= used:
            check(i in fixed, 'Hutkante unbestimmt')
    tri = strip(d, fixed)
    # Vergleich beider induzierten Kantensätze.
    actual = {(x, y) for x in used for y in used if (x, y) in tri or (y, x) in tri}
    want = {(mapping[v], mapping[w]) for v in K.core for w in K.adj[v] if w > K.ring}
    check(actual == want, 'Bild nicht induziert', d, K.number)
    # Alle inneren Dreiecke haben denselben Umlaufsinn. Die Randlücken
    # an Schnittknoten haben je einen Platz (durch Patch.inspect geprüft).
    triples = [(mapping[v], mapping[x], mapping[y]) for v in K.core
               for x, y in cycle(K.adj[v]) if x > K.ring and y > K.ring]
    check(all(tri.get((a, b)) == c for a, b, c in triples) or
          all(tri.get((b, a)) == c for a, b, c in triples), 'Drehlage', d, K.number)
    return req



# Eine Box ist die Menge der verbotenen Werte. Platz p beansprucht fünf
# Bits für 5, 6, 7, 8, 9+. Die Vereinigung der Verbote ist der Schnitt
# der Boxen. Auch freie Fächerplätze erhalten formale Werte. Von ihnen
# hängt erst dann eine Bedingung ab, wenn der Fächer wirklich vorhanden ist.
def shift(p):
    return 5*(p-1)


def exclude(p, a, b):
    check(5 <= a <= b <= 9, 'Intervall')
    allowed = (1 << (b-4)) - (1 << (a-5))
    return (31-allowed) << shift(p)


def box(terms):
    return sum(exclude(p, *bounds) for p, bounds in terms.items())


def top(B, p):
    return 4 + ((~(B >> shift(p))) & 31).bit_length()


def rotate_text(text, k, d):
    p, *rest = text.split(':')
    return ':'.join([str(rot(int(p), k, d))] + rest)


def patterns(confs, d, path=HERE / 'bilder.txt'):
    seen = {}
    images = 0
    for raw in path.read_text().splitlines():
        deg, num, *tokens = raw.split()
        if int(deg) != d:
            continue
        K = confs[int(num)]
        if d < 12:
            req = image(K, d, tokens)
            for k in range(d):
                key = tuple(sorted((rot(p, k, d), g) for p, g in req.items()))
                seen.setdefault(key, (K.number, [rotate_text(t, k, d) for t in tokens]))
        else:
            found = False
            for k in range(d):
                moved = [rotate_text(t, k, d) for t in tokens]
                if any(abs(pos(int(t.split(':')[0]), d)[1]) > 2 for t in moved):
                    continue
                key = tuple(sorted(image(K, d, moved).items()))
                seen.setdefault(key, (K.number, moved))
                found = True
            check(found, 'Bild passt nicht in Streifen')
        images += 1
    return images, seen


class Cover:
    """Beweist, dass eine Box in der Vereinigung der Bildmuster liegt.

    Die höchsten erlaubten Werte liefern eine Testbelegung. Sie muss ein
    Muster enthalten. Falls in einem Punkt der Box ein Wert dieses Musters
    niedriger ist, liegt der Punkt in einer der rekursiv geprüften Teilboxen.
    """
    def __init__(self, d, patterns):
        self.pats = sorted(patterns, key=len)
        self.images = patterns
        self.cache = set()
        self.used = set()
        self.nodes = 0
        self.all = (1 << len(self.pats))-1
        self.scope = sorted({p for t in self.pats for p, _ in t})
        self.permit = {p: [self.all]*5 for p in self.scope}
        for j, terms in enumerate(self.pats):
            for p, g in terms:
                for h in range(5, 10):
                    if g != h:
                        self.permit[p][h-5] &= ~(1 << j)

    def witness(self, B):
        choices = self.all
        for p in self.scope:
            g = top(B, p)
            check(g >= 5, 'leere Box')
            choices &= self.permit[p][g-5]
            if not choices:
                return None
        return self.pats[(choices & -choices).bit_length()-1]

    def prove(self, B, trace=None):
        if B in self.cache and trace is None:
            return True
        self.nodes += 1
        pat = self.witness(B)
        if pat is None:
            return False
        # Zur Sicherheit das ausgewählte Muster ohne den Index prüfen.
        check(all(top(B, p) == g for p, g in pat), 'falscher Zeuge')
        cid, placement = self.images[pat]
        self.used.add(cid)
        children = []
        for p, g in pat:
            if (~(B >> shift(p))) & ((1 << (g-5))-1):
                child = B | (1 << (shift(p)+g-5))
                children.append(p)
                if not self.prove(child, trace):
                    return False
        if trace is not None:
            trace.append([cid, ' '.join(placement), children])
        if len(self.cache) < 150000:
            self.cache.add(B)
        return True


class Transfer:
    """Die Regelvorkommen an allen Speichen als eine einzige Bitmenge.

    status liefert für eine Box die einzeln möglichen und die erzwungenen
    Vorkommen. Für die Endladung werden nur Ein- und Ausgänge der gerade
    betrachteten Speiche(n) berücksichtigt.
    """
    def __init__(self, d, outs, cover):
        self.d, self.cover = d, cover
        self.nodes = 0
        self.sides = [0]*(d+1)
        self.plus = 0
        self.bans = []
        for i in range(1, d+1):
            for num, cond in outs:
                bit = 1 << len(self.bans)
                self.sides[i] |= bit
                if num > 0:
                    self.plus |= bit
                self.bans.append(box({rot(p, i-1, d):v for p, v in cond.items()}))
        self.all = (1 << len(self.bans))-1
        self.table = []
        for p in range(1, 5*d+1):
            # Für jede Wertemenge eines Platzes, welche Vorkommen sind
            # dort möglich (mindestens ein Wert) und sicher (alle Werte)?
            col = [0]*5
            for idx, ban in enumerate(self.bans):
                for h in range(5):
                    if not ban >> (shift(p)+h) & 1:
                        col[h] |= 1 << idx
            table = []
            for banned in range(32):
                may, must = 0, self.all
                for h, ok in enumerate(col):
                    if not banned >> h & 1:
                        may |= ok
                        must &= ok
                table.append((may, must))
            if table[0] != (self.all, self.all):
                self.table.append((shift(p), table))

    def status(self, B):
        may = must = self.all
        for off, table in self.table:
            a, b = table[(B >> off) & 31]
            may &= a
            must &= b
        return may, must

    def bound(self, B, mask, limit, rejected=0):
        self.nodes += 1
        may, must = self.status(B)
        if must & rejected:
            return True  # Ein als falsch angenommener Test ist erzwungen.
        signed = must & mask
        value = (signed & self.plus).bit_count() - (signed & ~self.plus).bit_count()
        optional = mask & may & self.plus & ~must & ~rejected
        if value + optional.bit_count() <= limit:
            return True
        if value > limit:
            return self.cover.prove(B)
        # Der erste noch mögliche Eingang greift oder er greift nicht.
        # Ein Greifen schränkt die Box ein, das Gegenteil wird in
        # rejected vermerkt. Unklare Ausgänge dürfen wir weglassen.
        while value + optional.bit_count() > limit:
            bit = optional & -optional
            strong = B | self.bans[bit.bit_length()-1]
            if not self.bound(strong, mask, limit, rejected):
                return False
            rejected |= bit
            optional ^= bit
        return True

    def check_bounds(self, B, triples):
        cover = Counter()
        for x, y, _ in triples:
            check(1 <= x <= self.d and 1 <= y <= self.d, 'Speiche')
            cover.update((x, y))
        cost = 0
        for x, y, v in triples:
            # Eine Einzelschranke und ein isoliertes Paar zählen doppelt.
            double = x != y and cover[x] == cover[y] == 1
            if double:
                cover.update((x, y))
            cost += (2 if x == y or double else 1)*v
            check(self.bound(B, self.sides[x] | self.sides[y], v),
                  'Schranke ohne Beleg', x, y, v)
        check(all(cover[i] == 2 for i in range(1, self.d+1)), 'Doppelüberdeckung')
        check(20*(6-self.d)+cost <= 1, 'positive Ladung möglich')
        return len(triples)


def sym_done(d, B, pending, k, flip):
    """Das Bild der Box muss zu allen noch offenen Zweigen disjunkt sein.
    Wir benutzen dafür nur Speichen und Hüte, keine Fächer. Das letzte
    Zahlenpaar der S-Zeile, ein Verweis im alten Format, wird nicht benötigt.
    """
    check(0 <= k < d and flip in (0, 1), 'Symmetrie')
    moved = []
    for p in range(1, 2*d+1):
        q = rot(p, k, d)
        if flip:
            q = d+1-q if q <= d else d+(2*d-1-q)%d+1
        moved.append((p, (B >> shift(q)) & 31))
    return all(any(((other >> shift(p)) | bans) & 31 == 31 for p, bans in moved)
               for _, other in pending)


def tree(d, transfer, path):
    lines = path.read_text().splitlines()
    check(lines[0] == f'Degree {d}' and lines[-1] == 'Q.E.D.', 'Baum')
    pending = [(0, 0)]
    hist = Counter()
    for num, raw in enumerate(lines[1:-1], 2):
        try:
            level, what, *args = raw.split()
            depth, B = pending.pop()
            check(level == f'L{depth}', 'Tiefe')
            hist[what] += 1
            if what == 'C':
                p, m = map(int, args)
                check(1 <= p <= 5*d and m in (6, 7, 8, 9, -5, -6, -7, -8), 'Schnitt')
                if p > 2*d:
                    j, t = divmod(p-1, d)
                    g = top(B, t+1)
                    check(j+4 <= g <= 8 and B | exclude(t+1, g, g) == B,
                          'Schnitt an nicht festem Fächer')
                left = B | (exclude(p, m, 9) if m > 0 else exclude(p, 5, -m))
                right = B | (exclude(p, 5, m-1) if m > 0 else exclude(p, 1-m, 9))
                check(min(top(left, p), top(right, p)) >= 5 and left & right == B,
                      'unzulässige Teilung')
                pending.extend(((depth, right), (depth+1, left)))
            elif what == 'R':
                check(not args and transfer.cover.prove(B), 'Bild fehlt')
            elif what == 'S':
                k, flip, _, _ = map(int, args)
                check(sym_done(d, B, pending+[(depth, B)], k, flip), 'offene Symmetrie')
            elif what == 'H':
                check(all(re.fullmatch(r'\(\d+,\d+,-?\d+\)', s) for s in args), 'Glieder')
                triples = [tuple(map(int, t[1:-1].split(','))) for t in args]
                hist['bounds'] += transfer.check_bounds(B, triples)
            else:
                raise ValueError('Anweisung')
        except Exception as err:
            raise ValueError(d, num, raw, *err.args) from err
    check(not pending, 'Baum unvollständig')
    hist['nodes'] = transfer.nodes
    return dict(hist)


def large(outs, cover, trace=None):
    """Direkter Beweis für eine beliebige Speiche bei d >= 12.
    Sechs gleichzeitige Eingänge erzwingen ein Bild. Mehr braucht es nicht.
    """
    check(all(num > 0 for num, _ in outs), 'Ausgang an grosser Nabe')
    counts = [0]*7
    distinct = set()
    masks = [(num, box(cond)) for num, cond in outs]
    bits = sum(1 << shift(p) for p in range(1, 61))

    def visit(start, chosen, B):
        counts[len(chosen)] += 1
        if len(chosen) == 6:
            distinct.add(B)
            proof = [] if trace is not None else None
            check(cover.prove(B, proof), 'sechs Eingänge möglich', chosen)
            if trace is not None:
                trace.append([chosen, proof])
            return
        for i in range(start, len(masks)):
            num, ban = masks[i]
            v = B | ban
            # Eine ganze Fünfergruppe Einsen bedeutet einen leeren Schnitt.
            if not (v & (v >> 1) & (v >> 2) & (v >> 3) & (v >> 4) & bits):
                visit(i+1, chosen+[num], v)

    visit(0, [], 0)
    return dict(compatible=counts, distinct=len(distinct), ids=sorted(cover.used))


def check_degree(d, confs, rules, trace=None):
    n, pats = patterns(confs, d)
    index = Cover(d, pats)
    outs = outlets(d, rules)
    if d < 12:
        report = tree(d, Transfer(d, outs, index), TREES / f'present{d}')
    else:
        report = large(outs, index, trace)
    return dict(outlets=len(outs), images=n, patterns=len(pats), tests=index.nodes,
                different_patches=len(index.used), **report), index.used


if __name__ == '__main__':
    import sys
    rules, confs = read_rules(), patches()
    print('Schnittknoten', Counter(K.inspect() for K in confs.values()), flush=True)
    for d in (list(map(int, sys.argv[1:])) or (12, 5, 6, 11, 10, 9, 8, 7)):
        print(d, check_degree(d, confs, rules)[0], flush=True)

