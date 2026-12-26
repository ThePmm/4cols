"""Suche nach einer Fallunterscheidung (Presentation) für eine Nabe vom Grad d.

Die Suche baut einen Baum von Fällen. Ein Knoten gehört zu einem Axle A und
wird so abgearbeitet:

1. A wird direkt geschlossen, wenn eine der drei Begründungen greift:
   S (A liegt in einem gedrehten oder gespiegelten, schon erledigten Axle),
   R (A ist reduzierbar) oder H (es gibt ein Hubcap).
2. Sonst wird für jeden möglichen Schnitt (Position n, Schwelle t) geprüft, ob
   eine der beiden Seiten direkt geschlossen wird. Solche Seiten werden
   abgespalten.
3. Gibt es keinen solchen Schnitt, wird an dem Schnitt verzweigt, an dem die
   meisten noch offenen Outlets hängen.

Der Baum legt nicht fest, in welcher Reihenfolge das Skript die beiden Seiten
eines Schnitts nennt. Das entscheidet erst `Layout`. Das Referenzprogramm
erlaubt höchstens 17 Stufen und 50 gemerkte Symmetrien. `Layout` wählt die
Reihenfolge so, dass beide Grenzen eingehalten werden.

Darstellung des Baums:
    Blatt     ("R",)  ("H", Glieder)  ("S", Zeuge, k, eps)  ("T", Aufgabe)
    Kette     ["N", Glieder, Blatt]
    Glied     (n, m, Kind, Zeuge)

Ein Glied spaltet vom aktuellen Axle den Teil mit der Bedingung (n, m) ab.
`Kind` ist der Baum dieses Teils. Der Rest der Kette behandelt den Axle mit
der verneinten Bedingung. `Zeuge` ist eine Kennung, wenn der abgespaltene
Axle keine Fächerbedingung hat. Spätere Fälle der Kette dürfen sich dann per
Symmetrie auf ihn berufen.
"""
from __future__ import annotations

import numpy as np

from . import v17_base as B
from . import v17_core as C

MAXSYM = 50      # Grenzen des Referenzprogramms
MAXLEV = 17
NOPE = 10 ** 6


class Sym:
    """Erledigter Axle ohne Fächerbedingungen, auf den sich S-Fälle berufen."""
    __slots__ = ("wid", "pos", "low", "upp")

    def __init__(self, d, low, upp, wid):
        pos = [p for p in range(1, 2 * d + 1) if (low[p], upp[p]) != (5, B.INF)]
        self.pos = np.array(pos, dtype=np.int32)
        self.low = np.array([low[p] for p in pos], dtype=np.int32)
        self.upp = np.array([upp[p] for p in pos], dtype=np.int32)
        self.wid = wid

    def pack(self):
        return (self.wid, self.pos.tolist(), self.low.tolist(), self.upp.tolist())

    @staticmethod
    def unpack(t):
        s = Sym.__new__(Sym)
        s.wid = t[0]
        s.pos = np.array(t[1], dtype=np.int32)
        s.low = np.array(t[2], dtype=np.int32)
        s.upp = np.array(t[3], dtype=np.int32)
        return s


def fan_free(d, low, upp):
    return all(low[p] == 5 and upp[p] == B.INF for p in range(2 * d + 1, 5 * d + 1))


class Open(Exception):
    """Die Suche gibt einen Fall auf."""

    def __init__(self, low, upp, info):
        super().__init__("offener Fall")
        self.low, self.upp, self.info = low, upp, info


class Searcher:
    def __init__(self, d, look_h=True, maxdist=6, maxpairs=1000, defer=None, tasks=None,
                 node_limit=None, peel_h=True, slack=16, look_slack=16, look_k=None,
                 prefix="", oracle=None, wit_depth=None):
        self.d = d
        self.look_h = look_h
        self.peel_h = peel_h
        self.maxdist = maxdist
        self.maxpairs = maxpairs
        self.slack = slack
        self.look_slack = look_slack
        self.look_k = look_k
        self.defer = defer
        self.tasks = tasks if tasks is not None else []
        self.node_limit = node_limit
        self.prefix = prefix
        self.oracle = oracle
        self.wit_depth = wit_depth
        self.nodes = 0
        self.nwit = 0
        self.stat = dict(look=0, look_cuts=0, branch=0, peel=0, close2=0, R=0, H=0, S=0)

    # -- direkte Begründungen -------------------------------------------
    def dispose(self, low, upp, syms, use_h=True, slack=None, ask=False, must=None):
        for s in reversed(syms):
            r = C.sym(low, upp, s.pos, s.low, s.upp)
            if r is not None:
                return ("S", s.wid, r[0], r[1])
        if C.reduce(low, upp):
            return ("R",)
        # M4: reicht die bisherige Liste nicht, sucht das Orakel im Skelett
        # nach neuen reduzierbaren Konfigurationen. Die Antwort gibt danach
        # wieder der Kern mit der erweiterten Liste.
        if ask and self.oracle is not None and self.oracle.reduce(low, upp, must):
            if C.reduce(low, upp):
                return ("R",)
        if use_h:
            mem, _ = C.hubcap(low, upp, self.maxdist, self.maxpairs,
                              self.slack if slack is None else slack)
            if mem is not None:
                return ("H", tuple(mem))
        return None

    def cut_list(self, low, upp):
        d = self.d
        cuts = []
        for n in range(1, 5 * d + 1):
            if low[n] == upp[n] or not B.fan_exists(d, low, upp, n):
                continue
            for t in range(low[n] + 1, min(upp[n], 9) + 1):
                cuts.append((n, t))
        return cuts

    @staticmethod
    def split(low, upp, n, t):
        """(A mit Grad(n) <= t-1, A mit Grad(n) >= t)."""
        l1, u1 = low.copy(), upp.copy()
        u1[n] = t - 1
        l2, u2 = low.copy(), upp.copy()
        l2[n] = t
        return (l1, u1), (l2, u2)

    def lookahead(self, low, upp, syms):
        """Prüft für jeden Schnitt beide Seiten auf eine direkte Begründung.

        S und R werden an jedem Schnitt geprüft. Die teurere Hubcap-Suche läuft
        nur an den `look_k` Schnitten, an denen die meisten offenen Outlets
        hängen."""
        self.stat["look"] += 1
        res = []
        cuts = self.cut_list(low, upp)
        with_h = set()
        if self.look_h:
            sc = C.cuts(low, upp)
            ranked = sorted((c for c in cuts if sc[c[0], c[1] - 6] > 0),
                            key=lambda c: -sc[c[0], c[1] - 6])
            with_h = set(ranked if self.look_k is None else ranked[:self.look_k])
        for n, t in cuts:
            self.stat["look_cuts"] += 1
            lo, hi = self.split(low, upp, n, t)
            use_h = (n, t) in with_h
            # Das eigene Orakel (M4) wird nur gefragt, wenn der Schnitt einen
            # Grad genau festlegt. Nur dann entstehen neue Kandidaten.
            dlo = self.dispose(lo[0], lo[1], syms, use_h, self.look_slack,
                               ask=lo[0][n] == lo[1][n], must=n)
            dhi = self.dispose(hi[0], hi[1], syms, use_h, self.look_slack,
                               ask=hi[0][n] == hi[1][n], must=n)
            if dlo is not None or dhi is not None:
                res.append((n, t, dlo, dhi))
        return res

    def branch_cut(self, low, upp):
        """Schnitt für eine echte Verzweigung: der Schnitt, an dem die meisten
        offenen Outlets hängen. Ohne offene Outlets der erste freie Schnitt."""
        sc = C.cuts(low, upp)
        best, arg = 0.0, None
        cl = self.cut_list(low, upp)
        for n, t in cl:
            s = sc[n, t - 6]
            if s > best + 1e-9:
                best, arg = s, (n, t)
        if arg is None and cl:
            arg = cl[0]
        return arg

    def peel_plan(self, found):
        """Wählt je Position und Seite den Schnitt, der am meisten abspaltet."""
        lo_best, hi_best = {}, {}
        for n, t, dlo, dhi in found:
            if dlo is not None and (self.peel_h or dlo[0] != "H"):
                if n not in lo_best or t > lo_best[n][0]:
                    lo_best[n] = (t, dlo)
            if dhi is not None and (self.peel_h or dhi[0] != "H"):
                if n not in hi_best or t < hi_best[n][0]:
                    hi_best[n] = (t, dhi)
        plan = []
        order = {"S": 0, "R": 1, "H": 2}
        for n, (t, dp) in lo_best.items():
            plan.append((order[dp[0]], n, -(t - 1), dp))
        for n, (t, dp) in hi_best.items():
            plan.append((order[dp[0]], n, t, dp))
        plan.sort(key=lambda p: (p[0], p[1], p[2]))
        return [(n, m, dp) for _, n, m, dp in plan] or None

    # -- Aufbau des Baums -------------------------------------------------
    def explore(self, low, upp, syms, depth=0):
        """Baut den Baum für den Axle (low, upp).

        `syms` sind die Zeugen, auf die sich dieser Axle selbst berufen darf.
        Der Zeuge des zuletzt abgespaltenen Teils (`pend`) steht nur den
        Kindern des Rests offen: das Skript kennt ihn erst ab der nächsten
        Bedingungszeile."""
        d = self.d
        nsym0 = len(syms)
        chain = []
        pend = None
        while True:
            self.nodes += 1
            if self.node_limit and self.nodes > self.node_limit:
                raise Open(low, upp, "Knotengrenze")
            disp = self.dispose(low, upp, syms, ask=True)
            if disp is not None:
                self.stat[disp[0]] += 1
                tail = disp
                break
            look_syms = syms + [pend] if pend is not None else syms
            found = self.lookahead(low, upp, look_syms)
            both = [c for c in found if c[2] is not None and c[3] is not None]
            if both:
                n, t, dlo, dhi = both[0]
                self.stat["close2"] += 1
                plan = [(n, -(t - 1), dlo)]
            elif found:
                plan = self.peel_plan(found)
            else:
                plan = None
            if plan is None:
                cut = self.branch_cut(low, upp)
                if cut is None:
                    raise Open(low, upp, "kein Schnitt")
                n, t = cut
                # Die Seite mit weniger Gradklassen wird zuerst bearbeitet.
                # Sie ist danach Zeuge für die andere Seite.
                wlo = t - low[n]
                whi = min(upp[n], 9) - t + 1
                plan = [(n, -(t - 1), None)] if wlo <= whi else [(n, t, None)]
                self.stat["branch"] += 1
            first = True
            for n, m, cdisp in plan:
                # Nach den ersten abgespaltenen Teilen ist der Axle kleiner.
                # Die Bedingung muss noch verträglich sein.
                if not (low[n] < m <= upp[n] if m > 0 else low[n] <= -m < upp[n]):
                    continue
                (l1, u1), (l2, u2) = B.apply_cond(low, upp, n, m)
                l1 = np.array(l1, dtype=np.int32)
                u1 = np.array(u1, dtype=np.int32)
                if cdisp is not None and cdisp[0] == "H" and not first:
                    # Das Hubcap wurde für den grösseren Axle berechnet. Der
                    # kleinere kann inzwischen reduzierbar sein. Dann gilt
                    # jede Schranke, und die Begründung R ist die richtige.
                    if C.reduce(l1, u1):
                        cdisp = ("R",)
                    else:
                        mem, _ = C.hubcap(l1, u1, self.maxdist, self.maxpairs, self.slack)
                        if mem is None:
                            continue
                        cdisp = ("H", tuple(mem))
                if pend is not None:
                    syms.append(pend)
                    pend = None
                if cdisp is not None:
                    self.stat["peel"] += 1
                    self.stat[cdisp[0]] += 1
                    child = cdisp
                elif self.defer is not None and depth + 1 >= self.defer:
                    tid = f"{self.prefix}{len(self.tasks)}"
                    self.tasks.append(dict(id=tid, depth=depth + 1, low=[int(x) for x in l1],
                                           upp=[int(x) for x in u1],
                                           syms=[s.pack() for s in syms]))
                    child = ("T", tid)
                else:
                    child = self.explore(l1, u1, syms, depth + 1)
                wid = None
                # Ein benutzter Zeuge zwingt sein Kind im Skript eine Stufe
                # tiefer. Verschachtelte Zeugen kosten deshalb je eine Stufe.
                # `wit_depth` begrenzt die Verschachtelung.
                if fan_free(d, l1, u1) and (self.wit_depth is None or depth < self.wit_depth):
                    self.nwit += 1
                    wid = f"{self.prefix}w{self.nwit}"
                    pend = Sym(d, l1, u1, wid)
                chain.append((n, m, child, wid))
                low = np.array(l2, dtype=np.int32)
                upp = np.array(u2, dtype=np.int32)
                first = False
        del syms[nsym0:]
        return ["N", chain, tail] if chain else tail


# ---------------------------------------------------------------------
# Zusammensetzen, Anordnen und Schreiben

def resolve(tree, fragments):
    """Ersetzt die Platzhalter ("T", Aufgabe) durch die Teilbäume."""
    if tree[0] == "T":
        tree = fragments[tree[1]]
    todo = [tree]
    while todo:
        node = todo.pop()
        if node[0] != "N":
            continue
        chain = node[1]
        for i, (n, m, child, wid) in enumerate(chain):
            if child[0] == "T":
                child = fragments[child[1]]
                chain[i] = (n, m, child, wid)
            todo.append(child)
    return tree


def used_witnesses(tree):
    used = set()
    todo = [tree]
    while todo:
        node = todo.pop()
        if node[0] == "S":
            used.add(node[1])
        elif node[0] == "N":
            todo.extend(c[2] for c in node[1])
            todo.append(node[2])
    return used


def count_leaves(tree):
    cnt = dict(C=0, R=0, S=0, H=0)
    todo = [tree]
    while todo:
        node = todo.pop()
        if node[0] == "N":
            cnt["C"] += len(node[1])
            todo.extend(c[2] for c in node[1])
            todo.append(node[2])
        else:
            cnt[node[0]] += 1
    return cnt


class Layout:
    """Ordnet den Baum zu einem Skript an.

    An jedem Glied einer Kette gibt es zwei Möglichkeiten. Entweder das Kind
    geht eine Stufe tiefer und der Rest der Kette bleibt auf der Stufe (A),
    oder der Rest geht tiefer und das Kind bleibt (B). Bei B steht im Skript
    die verneinte Bedingung. Ist das Kind Zeuge eines S-Falls, bleibt nur A.

    Das Referenzprogramm merkt sich bei jeder Bedingungszeile, die nicht die
    erste ihrer Stufe ist, eine Symmetrie, sofern alle Bedingungen des Wegs
    und die vorige Bedingung der Stufe an Speichen oder Hüten liegen. `F`
    berechnet zu jedem Teilbaum, wie viele gemerkte Symmetrien er bei h
    erlaubten Stufen mindestens braucht. Zustand: g = der Weg hat nur
    Bedingungen an Speichen und Hüten, q = die vorige Bedingung der Stufe
    liegt an einer Speiche oder einem Hut."""

    def __init__(self, d, tree, used):
        self.d = d
        self.tree = tree
        self.used = used
        self.tabs = {}
        self.leaf = np.zeros((2, 2, MAXLEV), dtype=np.int32)
        self.root = self.F(tree)

    def F(self, node):
        """Feld [g][q][h] = kleinste Zahl zusätzlich gemerkter Symmetrien."""
        if node[0] != "N":
            return self.leaf
        key = id(node)
        if key in self.tabs:
            return self.tabs[key][0]
        chain = node[1]
        k = len(chain)
        tab = np.empty((k + 1, 2, 2, MAXLEV), dtype=np.int32)
        tab[k] = 0
        d2 = 2 * self.d
        for i in range(k - 1, -1, -1):
            n, m, child, wid = chain[i]
            ok = 1 if n <= d2 else 0
            fc = self.F(child)
            fr = tab[i + 1]
            for g in (0, 1):
                g2 = g & ok
                # A: Kind tiefer (Zustand g2, q = 0), Rest bleibt (g, q = ok)
                best = np.full(MAXLEV, NOPE, dtype=np.int32)
                best[1:] = np.maximum(fc[g2][0][:-1], fr[g][ok][1:])
                if wid is None or wid not in self.used:
                    # B: Rest tiefer, Kind bleibt
                    b = np.full(MAXLEV, NOPE, dtype=np.int32)
                    b[1:] = np.maximum(fr[g2][0][:-1], fc[g][ok][1:])
                    best = np.minimum(best, b)
                tab[i][g][0] = best
                tab[i][g][1] = np.minimum(best + (1 if g else 0), NOPE)
        self.tabs[key] = (tab[0], tab)
        return tab[0]

    def need(self):
        """Kleinste Stufenzahl h, bei der höchstens MAXSYM Symmetrien nötig
        sind, und die Zahl der Symmetrien. None, wenn es keine gibt."""
        row = self.root[1][0]
        for h in range(MAXLEV):
            if row[h] <= MAXSYM:
                return h, int(row[h])
        return None

    def write(self, f, h=None):
        """Schreibt das Skript. Liefert die Zahl der Zeilen je Art, die höchste
        Stufe und die grösste Zahl gemerkter Symmetrien."""
        if h is None:
            h = self.need()[0]
        d2 = 2 * self.d
        st = dict(line=1, maxlev=0, maxsym=0, nsym=0, C=0, R=0, S=0, H=0)
        symline = {}
        f.write(f"Degree {self.d}\n")

        def cond_line(lev, n, m, g, q):
            st["line"] += 1
            st["C"] += 1
            f.write(f"{'  ' * lev}L{lev} C {n} {m}\n")
            if g and q:
                st["nsym"] += 1
                st["maxsym"] = max(st["maxsym"], st["nsym"])
                return 1
            return 0

        def run(node, i, lev, g, q, h):
            """Schreibt die Kette ab Glied i auf der Stufe lev."""
            pushed = 0
            prev_wid = None
            while True:
                if node[0] != "N" or i == len(node[1]):
                    leaf = node if node[0] != "N" else node[2]
                    st["line"] += 1
                    st[leaf[0]] += 1
                    st["maxlev"] = max(st["maxlev"], lev)
                    ind = "  " * lev
                    if leaf[0] == "R":
                        f.write(f"{ind}L{lev} R\n")
                    elif leaf[0] == "H":
                        f.write(f"{ind}L{lev} H  "
                                + " ".join(f"({x},{y},{v})" for x, y, v in leaf[1]) + "\n")
                    else:
                        slev, sline = symline[leaf[1]]
                        f.write(f"{ind}L{lev} S {leaf[2]} {leaf[3]} {slev} {sline}\n")
                    break
                tab = self.tabs[id(node)][1]
                n, m, child, wid = node[1][i]
                ok = 1 if n <= d2 else 0
                g2 = g & ok
                fc = self.F(child)
                fr = tab[i + 1]
                push = 1 if (g and q) else 0
                a = max(fc[g2][0][h - 1], fr[g][ok][h]) if h >= 1 else NOPE
                forced = wid is not None and wid in self.used
                if forced or a + push == tab[i][g][q][h]:
                    pushed += cond_line(lev, n, m, g, q)
                    if prev_wid is not None:
                        symline[prev_wid] = (lev, st["line"])
                    run(child, 0, lev + 1, g2, 0, h - 1)
                    prev_wid = wid
                    i += 1
                else:
                    pushed += cond_line(lev, n, 1 - m, g, q)
                    if prev_wid is not None:
                        symline[prev_wid] = (lev, st["line"])
                    run(node, i + 1, lev + 1, g2, 0, h - 1)
                    prev_wid = None
                    node, i = child, 0
                q = ok
            st["nsym"] -= pushed

        run(self.tree, 0, 0, 1, 0, h)
        f.write("Q.E.D.\n")
        st["line"] += 1
        return dict(lines=st["line"], C=st["C"], R=st["R"], S=st["S"], H=st["H"],
                    maxlev=st["maxlev"], maxsym=st["maxsym"])
