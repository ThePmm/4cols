"""V15, Stufe c: Fragmente von Sternen, das Orakel auf Sternen und Stern-Schablonen.

Ein Stern ist der Typ eines kleinen Knotens u mit dem Zustand jedes kleinen
Nachbarn. Sein Fragment enthält u, die Nachbarn v_i, alle Nachbarn der kleinen
v_i mit ihren Klassen und frische Knoten, bis der Grad jedes kleinen Knotens
stimmt (freie Vervollständigung wie in v12_frag).

Lage eines Kernknotens im Stern:
    ('u',)        die Nabe
    ('v', i)      der Nachbar an Position i
    ('w', i)      der zweite gemeinsame Nachbar von v_i und v_{i+1}
    ('p', i, k)   der k-te eigene Nachbar von v_i, gezählt von w_{i-1} nach w_i

Das Orakel sucht zusammenhängende Mengen S kleiner Kernknoten, die in keinem
Paar-Fragment liegen, und prüft ihre Scheibe. Ein Fund wird als Schablone
gespeichert: Grad der Nabe, Klassen der berührten Nachbarn v_i und Grade der
Knoten von S an ihren Lagen. Ein Stern gilt als verboten, wenn eine Schablone
in einer Drehung oder Spiegelung passt und die Scheibe an dieser Stelle
denselben kanonischen Schlüssel hat. Der Schlüssel wird für jeden Stern neu
berechnet. Die Schablone dient nur als Vorfilter.
"""
from __future__ import annotations

import numpy as np

import v12_frag
import v14_run
from v6_disks import disk_of
from v12_frag import complete, key_of_disk
from v12_model import BIG
from v12_run import key_hash

S_MAX = 12          # grösste Kerngrösse
CAP = 100000        # grösste Zahl zusammenhängender Mengen je Kerngrösse
K_STAR = 13         # grösster Ring für eigene Tests an Sternen
EXCLUDE_PAIRS = True  # Mengen auslassen, die ganz in einem Paar-Fragment liegen


def star_core(model, ti, star):
    """Kern eines Sterns. Rückgabe: (Knotenzahl, Dreiecke, Randkreis, Klassen, Lage je Knoten).
    Knoten 0 ist die Nabe, 1..d sind die Nachbarn gegen den Uhrzeigersinn."""
    m = model.m
    d, seq = m.types[ti]
    cls = {0: d}
    pos = {0: ("u",)}
    for i in range(d):
        cls[1 + i] = int(seq[i])
        pos[1 + i] = ("v", i)
    nid = d + 1
    w = [None] * d
    for i in range(d):
        j = (i + 1) % d
        cands = []
        if seq[i] != BIG:
            cands.append(int(m.s_rot[star[i], seq[i] - 2]))
        if seq[j] != BIG:
            cands.append(int(m.s_rot[star[j], 2]))
        if cands:
            assert len(set(cands)) == 1, "Klassen von w_i widersprechen sich"
            w[i] = nid
            cls[nid] = cands[0]
            pos[nid] = ("w", i)
            nid += 1
    tris = [(0, 1 + i, 1 + (i + 1) % d) for i in range(d)]
    seen = {frozenset(t) for t in tris}
    priv = [[] for _ in range(d)]
    for i in range(d):
        di = seq[i]
        if di == BIG:
            continue
        rot = m.s_rot[star[i]]
        assert rot[0] == d and rot[1] == seq[i - 1] and rot[di - 1] == seq[(i + 1) % d], "Stern passt nicht zum Typ"
        # Nachbarn von v_i gegen den Uhrzeigersinn: u, v_{i-1}, w_{i-1}, eigene Nachbarn, w_i, v_{i+1}.
        link = [0, 1 + (i - 1) % d, w[i - 1]]
        for k in range(3, di - 2):
            cls[nid] = int(rot[k])
            pos[nid] = ("p", i, k - 3)
            priv[i].append(nid)
            link.append(nid)
            nid += 1
        link += [w[i], 1 + (i + 1) % d]
        for a in range(di):
            t = (1 + i, link[a], link[(a + 1) % di])
            if frozenset(t) not in seen:
                seen.add(frozenset(t))
                tris.append(t)
    boundary = []
    for i in range(d):
        boundary += priv[i] if seq[i] != BIG else [1 + i]
        if w[i] is not None:
            boundary.append(w[i])
    return nid, tris, boundary, [cls[v] for v in range(nid)], pos


def star_fragment(model, ti, star):
    n_core, tris, boundary, cls, pos = star_core(model, ti, star)
    return complete(n_core, tris, boundary, cls), pos


def pair_sets(model, ti, star, pos):
    """Kernknoten der Paar-Fragmente im Stern: N[u] und N[v_i] für jedes kleine v_i, und
    N[v_i] und N[v_{i+1}] für aufeinanderfolgende kleine Nachbarn."""
    d, seq = model.m.types[ti]
    by = {}
    for v, q in pos.items():
        if q[0] == "p":
            by.setdefault(q[1], set()).add(v)
        elif q[0] == "w":
            by.setdefault(q[1], set()).add(v)
            by.setdefault((q[1] + 1) % d, set()).add(v)
    nu = set(range(d + 1))
    closed = {i: by.get(i, set()) | {0, 1 + i, 1 + (i - 1) % d, 1 + (i + 1) % d} for i in range(d) if seq[i] != BIG}
    out = [nu | closed[i] for i in closed]
    out += [closed[i] | closed[(i + 1) % d] for i in closed if (i + 1) % d in closed]
    return out


def connected_sets(frag, s_max, cap):
    """Alle zusammenhängenden Mengen kleiner Kernknoten bis zur Grösse s_max, je Grösse
    als Bitmasken über frag.small. Abbruch, wenn eine Grösse mehr als cap Mengen hat.
    Rückgabe: (Liste je Grösse von (Masken, Ringlängen), grösste vollständige Grösse)."""
    ids = frag.small
    m = len(ids)
    assert m <= 63 and frag.n <= 128
    index = {v: j for j, v in enumerate(ids)}
    one = np.uint64(1)
    nbs = np.zeros(m, dtype=np.uint64)
    full = np.zeros((m, 2), dtype=np.uint64)
    own = np.zeros((m, 2), dtype=np.uint64)
    for j, v in enumerate(ids):
        own[j, v // 64] |= one << np.uint64(v % 64)
        for u in frag.adj[v]:
            if u in index:
                nbs[j] |= one << np.uint64(index[u])
            full[j, u // 64] |= one << np.uint64(u % 64)
    S = one << np.arange(m, dtype=np.uint64)
    A = nbs.copy()
    F = full.copy()
    O = own.copy()
    levels = []
    done = 0
    for size in range(1, s_max + 1):
        ring = np.bitwise_count(F[:, 0] & ~O[:, 0]).astype(np.int64) + np.bitwise_count(F[:, 1] & ~O[:, 1])
        levels.append((S, ring))
        done = size
        if size == s_max:
            break
        parts = []
        for j in range(m):
            bit = one << np.uint64(j)
            sel = ((A & bit) != 0) & ((S & bit) == 0)
            if sel.any():
                parts.append((S[sel] | bit, A[sel] | nbs[j], F[sel] | full[j], O[sel] | own[j]))
        if not parts:
            break
        S2 = np.concatenate([p[0] for p in parts])
        _, first = np.unique(S2, return_index=True)
        if len(first) > cap:
            break
        S = S2[first]
        A = np.concatenate([p[1] for p in parts])[first]
        F = np.concatenate([p[2] for p in parts])[first]
        O = np.concatenate([p[3] for p in parts])[first]
    return levels, done


# Einstellungen der Arbeitsprozesse. Sie werden vor dem Fork gesetzt.
MODEL = None
K_RING = 9
K_LOOKUP = 0
PUB_SIG = None        # Signaturen (Ring, Anzahl Grad 5, 6, 7) der veröffentlichten Konfigurationen


def diff_ok(ring, size):
    """Filter Ring - |S| wie in v14_run, für Felder."""
    return ring - size <= np.where(ring <= 11, v14_run.DIFF_SMALL_RING, v14_run.DIFF_BIG_RING)


def published_signatures():
    """Signaturen der veröffentlichten Konfigurationen, deren Kern nur Grade 5 bis 7 hat."""
    from fastred_test import DATA, read_conf
    sig = set()
    for name in ("rsst_633", "steinberger_2822"):
        for _, ring, tris, _, _ in read_conf(DATA / f"{name}.conf"):
            deg = {}
            for t in tris:
                for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2])):
                    deg.setdefault(a, set()).add(b)
                    deg.setdefault(b, set()).add(a)
            inner = [len(deg[v]) for v in deg if v not in set(ring)]
            if max(inner) < BIG:
                sig.add(sig_code(len(ring), inner.count(5), inner.count(6), inner.count(7)))
    return np.array(sorted(sig), dtype=np.int64)


def sig_code(ring, n5, n6, n7):
    return ((ring * 32 + n5) * 32 + n6) * 32 + n7


def scan_star(args):
    """Kandidaten eines Sterns mit kanonischem Schlüssel.

    Rückgabe: (Liste (Lagen von S, Hash, Ring, Schälfolge, getestet), Statistik).
    getestet: Die Scheibe liegt im Bereich des eigenen Orakels (Ring <= min(K_RING, K_STAR)
    und Filter Ring - |S|). Sonst dient der Schlüssel nur dem Abgleich mit den Listen."""
    ti, star = args
    frag, pos = star_fragment(MODEL, ti, star)
    ids = frag.small
    index = {v: j for j, v in enumerate(ids)}
    levels, done = connected_sets(frag, S_MAX, CAP)
    excl = []
    if EXCLUDE_PAIRS:
        excl = [np.uint64(sum(1 << index[v] for v in e if v in index)) for e in pair_sets(MODEL, ti, star, pos)]
    masks = [np.uint64(sum(1 << j for j, v in enumerate(ids) if frag.cls[v] == c)) for c in (5, 6, 7)]
    k_own = min(K_RING, K_STAR)
    out = []
    stats = {"small_vertices": len(ids), "complete_size": done, "sets": int(sum(len(S) for S, _ in levels)),
             "candidates": 0, "no_disk": 0}
    for size, (S, ring) in enumerate(levels, start=1):
        keep = ring >= 4
        for e in excl:
            keep &= (S & ~e) != 0
        own = keep & (ring <= k_own) & diff_ok(ring, size)
        look = np.zeros(len(S), dtype=bool)
        if K_LOOKUP:
            n5, n6, n7 = (np.bitwise_count(S & mk).astype(np.int64) for mk in masks)
            look = keep & ~own & (ring <= K_LOOKUP) & np.isin(sig_code(ring, n5, n6, n7), PUB_SIG)
        for idx in np.flatnonzero(own | look):
            mask = int(S[idx])
            verts = [ids[j] for j in range(len(ids)) if mask >> j & 1]
            stats["candidates"] += 1
            dsk = disk_of(frag, verts)
            if dsk is None:
                stats["no_disk"] += 1
                continue
            tested = bool(own[idx])
            old = v12_frag.SHELLING
            v12_frag.SHELLING = "fastred" if tested else "none"
            try:
                dk = key_of_disk(*dsk)
            finally:
                v12_frag.SHELLING = old
            if dk is None:
                stats["no_disk"] += 1
                continue
            key, k, ops = dk
            out.append((tuple(pos[v] for v in verts), key_hash(key), k, ops, tested))
    return out, stats


# ---------------------------------------------------------------------------
# Schablonen
# ---------------------------------------------------------------------------

def star_classes(model, ti, star):
    """Klasse an jeder Lage eines Sterns."""
    m = model.m
    d, seq = m.types[ti]
    out = {("u",): d}
    for i in range(d):
        out[("v", i)] = int(seq[i])
        di = seq[i]
        if di == BIG:
            continue
        rot = m.s_rot[star[i]]
        out[("w", (i - 1) % d)] = int(rot[2])
        out[("w", i)] = int(rot[di - 2])
        for k in range(3, di - 2):
            out[("p", i, k - 3)] = int(rot[k])
    return out


def make_template(model, ti, star, lagen, h, ring, source):
    """Schablone zu einem Fund: Bedingungen an die Klassen der berührten Nachbarn und an
    die Grade der Knoten von S."""
    d, seq = model.m.types[ti]
    classes = star_classes(model, ti, star)
    cond = {q: classes[q] for q in lagen}
    for q in lagen:
        if q[0] == "p":
            cond[("v", q[1])] = int(seq[q[1]])
        elif q[0] == "w":
            cond[("v", q[1])] = int(seq[q[1]])
            cond[("v", (q[1] + 1) % d)] = int(seq[(q[1] + 1) % d])
    return {"d": d, "cond": cond, "S": tuple(lagen), "key": h, "ring": ring, "source": source,
            "origin": (int(ti), tuple(int(q) for q in star))}


def move(q, d, r, mirror, cond):
    """Lage nach Spiegelung (optional) und Drehung um r."""
    if q[0] == "u":
        return q
    i = q[1]
    if not mirror:
        return (q[0], (i + r) % d) + q[2:]
    if q[0] == "v":
        return ("v", (-i + r) % d)
    if q[0] == "w":
        return ("w", (-i - 1 + r) % d)
    n_own = cond[("v", i)] - 5
    return ("p", (-i + r) % d, n_own - 1 - q[2])


def placements(tpl):
    """Alle Lagen einer Schablone: (Bedingungen, Lagen von S) je Drehung und Spiegelung."""
    if "placements" not in tpl:
        d, cond = tpl["d"], tpl["cond"]
        seen = {}
        for mirror in (False, True):
            for r in range(d):
                c = {move(q, d, r, mirror, cond): v for q, v in cond.items()}
                s = tuple(move(q, d, r, mirror, cond) for q in tpl["S"])
                seen.setdefault(frozenset(c.items()), (c, s))
        tpl["placements"] = list(seen.values())
    return tpl["placements"]


class StarOracle:
    """Verbotene Sterne: Schablonen als Vorfilter, Bestätigung über den Schlüssel der Scheibe."""

    def __init__(self, model):
        self.model = model
        self.templates = {}          # Grad der Nabe -> Liste von Schablonen
        self.known = set()           # (Grad, Bedingungen, Schlüssel) der gespeicherten Schablonen
        self.cache = {}              # (Typ, Stern) -> (Zahl geprüfter Schablonen, verboten)
        self.confirmed = 0
        self.rejected = 0

    def add(self, tpl):
        sig = (tpl["d"], frozenset(tpl["cond"].items()), tpl["key"])
        if any((tpl["d"], frozenset(c.items()), tpl["key"]) in self.known for c, _ in placements(tpl)):
            return False
        self.known.add(sig)
        self.templates.setdefault(tpl["d"], []).append(tpl)
        return True

    def count(self):
        return sum(len(v) for v in self.templates.values())

    def forbidden(self, ti, star):
        d = self.model.m.types[ti][0]
        tpls = self.templates.get(d, ())
        n_seen, res = self.cache.get((ti, star), (0, False))
        if res or n_seen == len(tpls):
            return res
        classes = None
        frag = None
        for tpl in tpls[n_seen:]:
            if classes is None:
                classes = star_classes(self.model, ti, star)
            for cond, lagen in placements(tpl):
                if any(classes.get(q) != v for q, v in cond.items()):
                    continue
                if frag is None:
                    frag, pos = star_fragment(self.model, ti, star)
                    inv = {q: v for v, q in pos.items()}
                dsk = disk_of(frag, [inv[q] for q in lagen])
                old = v12_frag.SHELLING
                v12_frag.SHELLING = "none"
                try:
                    dk = key_of_disk(*dsk) if dsk is not None else None
                finally:
                    v12_frag.SHELLING = old
                if dk is not None and key_hash(dk[0]) == tpl["key"]:
                    self.confirmed += 1
                    res = True
                    break
                self.rejected += 1
            if res:
                break
        self.cache[(ti, star)] = (len(tpls), res)
        return res


# ---------------------------------------------------------------------------
# Stern-LP auf einer Typmenge
# ---------------------------------------------------------------------------

class StarLP:
    """Stern-Modell mit ausdrücklichen Stern-Spalten, eingeschränkt auf eine Typmenge T.

    Variablen: X_s je Stern mit Nabe und kleinen Nachbarn aus T, dazu y und die
    getypten grossen Naben wie in V14. Zeilen: je erlaubtem Paarmuster {h, h'} mit
    h < h' die Gleichung (Zahl der Pfeile h -> h') = (Zahl der Pfeile h' -> h), und
    die 71 festen Zeilen. Die Spalten entstehen durch Spaltenerzeugung. Das Pricing
    ist je Typ eine Best-First-Suche über die Positionen, die verbotene Sterne
    auslässt. Der Wert ist eine untere Schranke für das Modell mit allen Typen."""

    def __init__(self, model, at, ap, big, T, oracle=None, log=None):
        from v15_model import N_TAIL, ROW_NORM
        self.model = model
        self.oracle = oracle
        self.log = log
        m = model.m
        self.T = sorted(int(t) for t in T if at[t])
        tmask = np.zeros(m.nT, dtype=bool)
        tmask[self.T] = True
        pc = np.flatnonzero(ap & tmask[m.s_type[m.p_a]] & tmask[m.s_type[m.p_b]])
        self.pair_row = {}
        self.allowed = set()
        partners = {}
        for a, b in zip(m.p_a[pc].tolist(), m.p_b[pc].tolist()):
            self.allowed.add((a, b))
            if a != b:
                self.pair_row[(a, b)] = len(self.pair_row)
            partners.setdefault(a, []).append(b)
            if a != b:
                partners.setdefault(b, []).append(a)
        self.partners = {h: np.array(sorted(v)) for h, v in partners.items()}
        self.codes = np.sort(m.p_a[pc].astype(np.int64) * m.nS + m.p_b[pc])     # erlaubte Paarmuster als Zahl
        self.n_pair = len(self.pair_row)
        self.n_rows = self.n_pair + N_TAIL
        self.norm_row = self.n_pair + ROW_NORM
        self.big = big
        self.master_big = {D: np.zeros(len(model.reps[D]), dtype=bool) for D in model.big_degrees}
        self.cols = {}              # (Typ, Stern) -> None, die Spalte entsteht beim Aufbau des LP
        self.log_every = 25
        # Schlupfspalten +1 und -1 je Paarzeile mit Kosten -box beschränken die Dualwerte auf
        # [-box, box]. Ohne diese Schranke haben Zeilen, deren Pfeile erst in einer Richtung
        # vorkommen, beliebig grosse Dualwerte, und das Pricing liefert unbrauchbare Sterne.
        # Am Ende muss der Schlupf 0 sein, sonst wird box verdoppelt.
        self.box = 2.0
        self.layers = {}
        self.open_searches = 0

    def type_layers(self, ti):
        """Partnerzustände je Position und erlaubte Übergänge."""
        if ti not in self.layers:
            model = self.model
            m = model.m
            d, seq = m.types[ti]
            p = m.t_period[ti]
            parts = []
            for i in range(d):
                if seq[i] == BIG:
                    parts.append(np.array([-1]))
                else:
                    parts.append(self.partners.get(int(model.t_base[ti] + i % p), np.zeros(0, dtype=np.int64)))
            trans = []
            for i in range(d):
                j = (i + 1) % d
                if seq[i] == BIG or seq[j] == BIG:
                    trans.append(np.ones((len(parts[i]), len(parts[j])), dtype=bool))
                else:
                    a = model.s_next[parts[i]].astype(np.int64)[:, None]
                    b = model.s_prev[parts[j]].astype(np.int64)[None, :]
                    code = np.minimum(a, b) * m.nS + np.maximum(a, b)
                    trans.append(np.isin(code, self.codes))
            self.layers[ti] = (parts, trans)
        return self.layers[ti]

    def column(self, ti, star):
        model = self.model
        m = model.m
        d, seq = m.types[ti]
        p = m.t_period[ti]
        acc = {}
        for i in range(d):
            if seq[i] == BIG:
                continue
            h, q = int(model.t_base[ti] + i % p), star[i]
            if h < q:
                r = self.pair_row[(h, q)]
                acc[r] = acc.get(r, 0) + 1
            elif h > q:
                r = self.pair_row[(q, h)]
                acc[r] = acc.get(r, 0) - 1
        for r in model.type_tail[ti]:
            acc[self.n_pair + r] = acc.get(self.n_pair + r, 0) + 1
        return acc

    def price(self, ti, dual, top, floor, values=None):
        """Beste erlaubte Sterne eines Typs. Rückgabe: Liste (reduzierte Kosten, Stern)."""
        from v15_model import best_closed
        model = self.model
        m = model.m
        d, seq = m.types[ti]
        p = m.t_period[ti]
        parts, trans = self.type_layers(ti)
        if any(len(P) == 0 for P in parts):
            return []
        const = (6.0 - d) - sum(dual[self.n_pair + r] for r in model.type_tail[ti])
        vals = []
        for i in range(d):
            if seq[i] == BIG:
                vals.append(np.zeros(1))
                continue
            h = int(model.t_base[ti] + i % p)
            v = np.zeros(len(parts[i]))
            for k, q in enumerate(parts[i].tolist()):
                if h < q:
                    v[k] = -dual[self.pair_row[(h, q)]]
                elif h > q:
                    v[k] = dual[self.pair_row[(q, h)]]
            vals.append(v)
        if values is not None:
            vals = values(vals)
        forb = None
        if self.oracle is not None:
            def forb(idx):
                return self.oracle.forbidden(ti, model.canon_star(ti, tuple(int(parts[i][idx[i]]) for i in range(d))))
        found, exhausted = best_closed(vals, trans, top, floor - const, forb)
        self.open_searches += not exhausted
        out = {}
        for v, idx in found:
            out.setdefault(model.canon_star(ti, tuple(int(parts[i][idx[i]]) for i in range(d))), const + v)
        return [(rc, star) for star, rc in out.items()]

    def dead_arrows(self, ti):
        """Pfeile eines Typs, die in keinem erlaubten Stern vorkommen.

        Zuerst markiert eine Suche ohne Vorgabe die Pfeile vieler erlaubter Sterne. Für
        jeden übrigen Pfeil folgt eine Suche, deren Schicht nur diesen Pfeil enthält.
        Ein Pfeil gilt nur dann als tot, wenn seine Suche erschöpft ist.
        Rückgabe: (Liste (Nabenzustand, Partnerzustand), Zahl nicht erschöpfter Suchen)."""
        from v15_model import best_closed
        model = self.model
        d, seq = model.m.types[ti]
        p = model.m.t_period[ti]
        parts, trans = self.type_layers(ti)
        hub = [int(model.t_base[ti] + i % p) for i in range(d)]
        if any(len(P) == 0 for P in parts):
            return [(hub[i], int(q)) for i in range(p) if seq[i] != BIG for q in parts[i]], 0
        index = [{int(q): k for k, q in enumerate(P)} for P in parts]
        alive = [np.zeros(len(P), dtype=bool) for P in parts]

        def mark(star):
            for r in range(0, d, p):
                rot = star[r:] + star[:r]
                for i in range(d):
                    if seq[i] != BIG:
                        alive[i][index[i][rot[i]]] = True

        zero = np.zeros(self.n_rows)
        for _, star in self.price(ti, zero, 300, -np.inf):
            mark(star)
        dead = []
        open_searches = 0
        for i in range(p):
            if seq[i] == BIG:
                continue
            for k in range(len(parts[i])):
                if alive[i][k]:
                    continue
                vals = [np.zeros(len(P)) for P in parts]
                vals[i] = np.zeros(1)
                tr = list(trans)
                tr[i - 1] = trans[i - 1][:, [k]]
                tr[i] = trans[i][[k], :]

                def star_of(idx):
                    return model.canon_star(ti, tuple(int(parts[j][k if j == i else idx[j]]) for j in range(d)))

                forb = None
                if self.oracle is not None:
                    def forb(idx):
                        return self.oracle.forbidden(ti, star_of(idx))
                found, exhausted = best_closed(vals, tr, 1, -np.inf, forb, limit=20000)
                if found:
                    mark(star_of(found[0][1]))
                elif exhausted:
                    dead.append((hub[i], int(parts[i][k])))
                else:
                    open_searches += 1
        return dead, open_searches

    def seed(self, per_arrow=True):
        """Startspalten. per_arrow: zu jedem Pfeil jedes Typs ein erlaubter Stern, der ihn
        enthält. Sonst je Typ die ersten erlaubten Sterne der Suche. Die zweite Form ist
        für grosse Typmengen gedacht, weil sie nur eine Suche je Typ braucht."""
        zero = np.zeros(self.n_rows)
        for ti in self.T:
            if not per_arrow:
                for _, star in self.price(ti, zero, 20, -np.inf):
                    self.cols.setdefault((ti, star), None)
                continue
            parts, _ = self.type_layers(ti)
            d, seq = self.model.m.types[ti]
            for i in range(d):
                if seq[i] == BIG and i > 0:
                    continue
                for k in range(len(parts[i])):
                    def bump(vals, i=i, k=k):
                        vals = [v.copy() for v in vals]
                        vals[i][k] += 100.0
                        return vals
                    for rc, star in self.price(ti, zero, 1, -np.inf, bump):
                        if rc > 50:
                            self.cols.setdefault((ti, star), None)

    def solve(self, max_rounds=3000, top=6, time_limit=None):
        """Spaltenerzeugung bis kein erlaubter Stern positive reduzierte Kosten hat.

        Bricht die Schleife an max_rounds oder time_limit (Sekunden) ab, dann ist die
        Lösung zulässig, aber nicht als optimal belegt. `upper` ist in jedem Fall eine
        obere Schranke für das Stern-LP auf der Typmenge: Wert plus die grössten
        reduzierten Kosten je Einheit der Normierung."""
        import scipy.sparse as sp
        import time as _time
        from scipy.optimize import linprog
        model = self.model
        m = model.m
        t_begin = _time.time()
        method = "highs-ds" if self.n_pair < 20000 else "highs-ipm"
        if self.oracle is not None:
            for key in [k for k in self.cols if self.oracle.forbidden(*k)]:
                del self.cols[key]
        rounds = 0
        while True:
            rounds += 1
            keys = sorted(self.cols)
            R, C, V, obj = [], [], [], []
            for j, (ti, star) in enumerate(keys):
                for r, v in self.column(ti, star).items():
                    if v:
                        R.append(r); C.append(j); V.append(float(v))
                obj.append(6.0 - m.types[ti][0])
            A = sp.coo_matrix((V, (R, C)), shape=(self.n_rows, len(keys))).tocsc()
            pad = sp.csc_matrix((self.n_pair, m.nY))
            blocks = [A, sp.vstack([pad, model.tail_y]).tocsc()]
            obj += [-0.5] * m.nY
            bidx = {}
            for D in model.big_degrees:
                idx = np.flatnonzero(self.master_big[D])
                bidx[D] = idx
                blocks.append(sp.vstack([sp.csc_matrix((self.n_pair, len(idx))), model.tail_big[D][idx].T]).tocsc())
                obj += [6.0 - D] * len(idx)
            eye = sp.vstack([sp.identity(self.n_pair, format="csc"), sp.csc_matrix((self.n_rows - self.n_pair, self.n_pair))])
            n_main = len(obj)
            A = sp.hstack(blocks + [eye, -eye]).tocsr()
            obj += [-self.box] * (2 * self.n_pair)
            b = np.zeros(self.n_rows)
            b[self.norm_row] = 1.0
            res = linprog(-np.array(obj), A_eq=A, b_eq=b, bounds=(0, None), method=method)
            if res.status != 0:
                raise RuntimeError(res.message)
            dual = -np.asarray(res.eqlin.marginals)
            added = 0
            worst = 0.0
            self.open_searches = 0
            for ti in self.T:
                for rc, star in self.price(ti, dual, top, 1e-9):
                    if (ti, star) not in self.cols:
                        self.cols[(ti, star)] = None
                        added += 1
                        worst = max(worst, rc)
            mut = dual[self.n_pair:]
            for D in model.big_degrees:
                idx = np.flatnonzero(self.big[D] & ~self.master_big[D])
                if len(idx):
                    rc = (6.0 - D) - model.tail_big[D][idx] @ mut
                    good = np.flatnonzero(rc > 1e-9)
                    if len(good):
                        pick = good[np.argsort(-rc[good])[:500]]
                        self.master_big[D][idx[pick]] = True
                        added += len(pick)
                        worst = max(worst, float(rc[good].max()) / D)
            slack = float(res.x[n_main:].sum())
            if self.log and (rounds % self.log_every == 1 or not added or self.log_every == 1):
                self.log(f"      Stern-LP Runde {rounds}: Wert {-res.fun:.6f}, {len(keys)} Sterne, {added} Spalten neu, "
                         f"grösste reduzierte Kosten {worst:.4f}, Schlupf {slack:.2e}, {_time.time() - t_begin:.0f} s")
            if not added and slack > 1e-9:
                self.box *= 2
                continue
            if not added or rounds >= max_rounds or (time_limit and _time.time() - t_begin > time_limit):
                break
        if slack > 1e-9:
            # Abbruch mit Schlupf: Das LP ohne Schlupfspalten liefert einen zulässigen Punkt
            # aus den vorhandenen Spalten.
            res = linprog(-np.array(obj[:n_main]), A_eq=A[:, :n_main], b_eq=b, bounds=(0, None), method=method)
            if res.status != 0:
                raise RuntimeError(res.message)
        z = res.x
        value = float(-res.fun)
        stars = {keys[j]: float(z[j]) for j in range(len(keys)) if z[j] > 1e-9}
        x = np.zeros(m.nT)
        for (ti, _), v in stars.items():
            x[ti] += v
        off = len(keys)
        y = z[off:off + m.nY]
        off += m.nY
        xb = {}
        for D in model.big_degrees:
            v = np.zeros(len(model.reps[D]))
            v[bidx[D]] = z[off:off + len(bidx[D])]
            xb[D] = v
            off += len(bidx[D])
        return {"opt": value, "stars": stars, "x": x, "y": y, "xb": xb, "rounds": rounds,
                "converged": not added and slack <= 1e-9, "open_searches": self.open_searches, "columns": len(keys),
                "rows": self.n_rows, "dual": dual, "upper": float(value + worst) if slack <= 1e-9 else None,
                "slack": slack, "box": self.box}
