"""Suche für V19: sammelt offene Fälle, statt beim ersten abzubrechen.

`Collector` erweitert den `Searcher` aus V17. Die Suche läuft wie dort, bis
ein Axle erreicht ist, in dem alle Outlets entschieden sind und keine
Begründung greift. Die Endladung der Nabe ist dann in jedem verträglichen
Cartwheel gleich und positiv. An dieser Stelle prüft `Oracle19.exhaustive`
ohne die Kandidatengrenzen des Orakels, ob auf den Positionen mit bestimmtem
Grad eine reduzierbare Konfiguration liegt.

- Gibt es eine, kommt sie in die Liste und der Axle ist reduzierbar.
- Gibt es keine, ist der Axle ein offener Fall. Seine Ergänzung, in der jede
  freie Position den Grad «9 oder mehr» erhält, ist ein vollständig bestimmter
  Axle mit positiver Endladung ohne reduzierbare Konfiguration. Der Teilbaum
  endet dort mit dem Blatt ("O",).

Bäume mit Blättern ("O",) sind keine Fallunterscheidung. Sie dienen nur dazu,
die offenen Fälle einer Regelmenge zu zählen und zu beschreiben.
"""
from __future__ import annotations

import ctypes

import numpy as np

import fastred

from . import v17_base as B
from . import v17_core as C
from . import v17_oracle as O
from . import v17_search as S


class Oracle19(O.Oracle):
    """Orakel aus V17 mit einer zusätzlichen vollständigen Prüfung."""

    FULL_CAP = 2_000_000

    def __init__(self, *args, **kw):
        super().__init__(*args, **kw)
        self.index = {}         # Schlüssel -> Index im Rechenkern
        self.off = set()        # Indizes gesperrter Konfigurationen
        self.banned = set()     # Schlüssel gesperrter Konfigurationen

    def _load(self, key, conf):
        n, r, adj = conf
        self.index[key] = C.add_conf(n, r, adj)
        self.loaded.add(key)
        self.stat["added"] += 1

    def ban_first(self, low, upp):
        """Sperrt die erste Konfiguration der Liste, die im Skelett des Axle
        eine Antwort gibt. Aufgerufen wird die Funktion, wenn diese Antwort
        die Prüfung CheckIso nicht besteht (Rückgabe -3). Das Referenzprogramm
        bricht an einer solchen Stelle ab. Eine gesperrte Konfiguration wird
        deshalb nirgends mehr benutzt und kommt in keine Liste."""
        n = len(C.state["confs"])
        lib = C._lib

        def enable(m):
            for i in range(n):
                lib.v17_conf_off(i, int(i >= m or i in self.off))
            lib.v17_cache(1)

        lo, hi = 0, n
        while hi - lo > 1:
            mid = (lo + hi) // 2
            enable(mid)
            if C.semi(low, upp)[0] != -1:
                hi = mid
            else:
                lo = mid
        idx = hi - 1
        self.off.add(idx)
        enable(n)
        for key, i in self.index.items():
            if i == idx:
                self.banned.add(key)
                if self.share is not None:
                    with open(self.share + ".gesperrt", "a") as f:
                        f.write(O.json.dumps(key) + "\n")
        self.stat["banned"] = self.stat.get("banned", 0) + 1

    def reduce_banning(self, low, upp):
        """Reduce mit Sperren: Scheitert Reduce an einer Konfiguration, deren
        Bild CheckIso nicht besteht, wird sie gesperrt und Reduce wiederholt."""
        for _ in range(100):
            if C.reduce(low, upp):
                return True
            stack = [(low, upp)]
            banned = False
            while stack:
                lo, up = stack.pop()
                h, img = C.semi(lo, up)
                if h == -3:
                    self.ban_first(lo, up)
                    banned = True
                    break
                if h < 0:
                    return False
                _, n, r, _ = C.state["confs"][h]
                for i in range(r + 1, n + 1):
                    v = int(img[i])
                    if lo[v] < up[v]:
                        u2 = up.copy()
                        u2[v] = up[v] - 1
                        stack.append((lo, u2))
            if not banned:
                return False
        return False

    def exhaustive(self, low, upp):
        """Prüft alle zusammenhängenden Mengen aus Positionen mit bestimmtem
        Grad bis 8 (und der Nabe). Liefert (Treffer, vollständig). Bei einem
        Treffer ist die Konfiguration im Rechenkern geladen."""
        d = self.d
        low = [int(x) for x in low]
        upp = [int(x) for x in upp]
        deg = list(upp)
        deg[0] = d
        P = [0] if d <= 11 else []
        for p in range(1, 5 * d + 1):
            if deg[p] > 8 or low[p] != upp[p]:
                continue
            if p > 2 * d:
                i = (p - 1) % d + 1
                if low[i] != upp[i] or low[i] < (p - 1) // d + 4:
                    continue
            P.append(p)
        if len(P) < 4:
            return False, True
        if len(P) > 64:
            return False, False
        self.sync()
        self.stat["exhaustive"] = self.stat.get("exhaustive", 0) + 1
        sk = O.Skeleton(d, low, upp)
        idx = {p: i for i, p in enumerate(P)}
        adj = (ctypes.c_uint64 * len(P))()
        for (u, v) in sk.adjacent:
            if u in idx and v in idx:
                adj[idx[u]] |= 1 << idx[v]
        gamma = (ctypes.c_int * len(P))(*[deg[p] for p in P])
        if not hasattr(self, "_full"):
            self._full = (ctypes.c_uint64 * self.FULL_CAP)()
        complete = ctypes.c_int(0)
        cnt = O._lib.v17_enum(len(P), adj, gamma, -1, 4, 20, self.kmax, self._full,
                              self.FULL_CAP, 100_000_000, ctypes.byref(complete))
        spokes = tuple(upp[1:d + 1])
        ring_of = None
        hit = False
        for c in range(cnt):
            mask = self._full[c]
            Sset = [P[i] for i in range(len(P)) if mask >> i & 1]
            k1 = (tuple((p, deg[p]) for p in Sset), spokes)
            key = self.seen.get(k1, 0)
            if key == 0:
                if ring_of is None:
                    ring_of = O.all_slots(sk, P)
                conf = O.build_conf(sk, Sset, ring_of, 6, self.kmax)
                if conf is None:
                    self.seen[k1] = None
                    continue
                key = O.canonical(*conf)
                if key not in self.tested:
                    ring, tris = O.disk(*conf)
                    res = fastred.check_disk(ring, tris)
                    self.stat["tests"] += 1
                    self._record(key, bool(res["d_reducible"]), [conf[0], conf[1], conf[2]])
                self.seen[k1] = key
            if key is None:
                continue
            red, stored = self.tested[key]
            if red and key not in self.banned:
                if key not in self.loaded:
                    self._load(key, stored)
                hit = True
        return hit, bool(complete.value)


class Collector(S.Searcher):
    """Searcher aus V17, der offene Fälle als Blätter ("O",) sammelt."""

    def explore(self, low, upp, syms, depth=0):
        d = self.d
        if not hasattr(self, "opened"):
            self.opened = []
            self.stat.update(O=0, fallback=0)
        nsym0 = len(syms)
        chain = []
        pend = None
        while True:
            self.nodes += 1
            # Grenzen für kurze Probeläufe (v19_chain). Ohne Grenzen läuft die
            # Suche bis zum Ende.
            if self.node_limit and self.nodes > self.node_limit:
                raise S.Open(low, upp, "Knotengrenze")
            if getattr(self, "open_cap", None) is not None and len(self.opened) > self.open_cap:
                raise S.Open(low, upp, "zu viele offene Fälle")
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
                cut = self.decided_cut(low, upp)
                if cut == "open":
                    tail = ("O",)
                    self.stat["O"] += 1
                    break
                if cut == "reduced":
                    tail = ("R",)
                    self.stat["R"] += 1
                    break
                n, t = cut
                wlo = t - low[n]
                whi = min(upp[n], 9) - t + 1
                plan = [(n, -(t - 1), None)] if wlo <= whi else [(n, t, None)]
                self.stat["branch"] += 1
            first = True
            for n, m, cdisp in plan:
                if not (low[n] < m <= upp[n] if m > 0 else low[n] <= -m < upp[n]):
                    continue
                (l1, u1), (l2, u2) = B.apply_cond(low, upp, n, m)
                l1 = np.array(l1, dtype=np.int32)
                u1 = np.array(u1, dtype=np.int32)
                if cdisp is not None and cdisp[0] == "H" and not first:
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
                if S.fan_free(d, l1, u1) and (self.wit_depth is None or depth < self.wit_depth):
                    self.nwit += 1
                    wid = f"{self.prefix}w{self.nwit}"
                    pend = S.Sym(d, l1, u1, wid)
                chain.append((n, m, child, wid))
                low = np.array(l2, dtype=np.int32)
                upp = np.array(u2, dtype=np.int32)
                first = False
        del syms[nsym0:]
        return ["N", chain, tail] if chain else tail

    def decided_cut(self, low, upp):
        """Wählt den Schnitt für eine Verzweigung oder erkennt einen offenen
        Fall. Liefert (n, t), "open" oder "reduced"."""
        d = self.d
        sc = C.cuts(low, upp)
        cl = self.cut_list(low, upp)
        best, arg = 0.0, None
        for n, t in cl:
            s = sc[n, t - 6]
            if s > best + 1e-9:
                best, arg = s, (n, t)
        if arg is not None:
            return arg
        # Alle Outlets sind entschieden. Freie Positionen mit oberem Grad bis
        # 8 können nicht «9 oder mehr» sein und werden zuerst geteilt.
        for n, t in cl:
            if upp[n] <= 8:
                return (n, t)
        lowp = low.copy()
        for p in range(1, 5 * d + 1):
            if low[p] < upp[p] and B.fan_exists(d, low, upp, p):
                lowp[p] = 9
        f, a = C.forced(lowp, upp)
        charge = int(10 * (6 - d) + f.sum())
        if charge <= 0 or a.sum() != 0 or self.oracle is None:
            self.stat["fallback"] += 1
            if not cl:
                raise S.Open(low, upp, "kein Schnitt")
            return cl[0]
        hit, complete = self.oracle.exhaustive(low, upp)
        if hit:
            if self.oracle.reduce_banning(low, upp):
                return "reduced"
            # Eine Sperre kann den Treffer selbst getroffen haben.
            hit, complete = self.oracle.exhaustive(low, upp)
            if hit:
                self.stat["fallback"] += 1
                if cl:
                    return cl[0]
        self.opened.append(dict(
            low=[int(x) for x in low], upp=[int(x) for x in upp],
            low_plus=[int(x) for x in lowp], charge=charge,
            forced=[int(x) for x in f], complete=bool(complete), hit_not_reduced=bool(hit)))
        return "open"


def count_leaves(tree):
    cnt = dict(C=0, R=0, S=0, H=0, O=0)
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
