"""V19: Regeln in Ketten suchen, die offene Fälle schliessen.

Ein offener Fall W ist ein Axle, in dem alle Outlets entschieden sind und die
Endladung der Nabe positiv ist, ohne dass eine reduzierbare Konfiguration mit
Ring bis KMAX erscheint. Eine neue Regel von der Nabe zu einer Speiche s
senkt die Endladung von W um 1. Sie erhöht dafür die Ladung von s in genau
den Cartwheels von s, in denen das Muster der Regel liegt.

Probe einer Regel: Die Suche läuft für den Grad von s auf dem Axle, den das
Muster der Regel festlegt (Senke als Nabe, Quelle an der Speiche 1). Nur dort
kann die Ladung einer Nabe gestiegen sein. Bleibt dort ein offener Fall V,
dann braucht V selbst eine Regel von s zu einem seiner Nachbarn. So entsteht
eine Kette. Sie endet, wenn die letzte Senke die Ladung aufnimmt, weil ihre
Endladung nicht positiv wird oder in ihrem Cartwheel eine reduzierbare
Konfiguration erscheint. Für Senken vom Grad 9 oder mehr werden die Grade 9,
10 und 11 geprüft, dazu die Schranke 5 je Speiche für Grad 12.

Die Probe ist nur eine Auswahlhilfe. Massgeblich ist der vollständige Lauf
aller Grade mit der fertigen Regeldatei (v19_stage.py pruefen).

Speicher: ein Prozess, rund 0,4 GB.

Aufruf:
    python3 v19_chain.py OFFEN.json NAME [--minuten 30] [--tiefe 3]
                         [--budget 40] [--basis REGELDATEI] [--teil I N]

Mit --teil laufen mehrere Prozesse nebeneinander, jeder auf einem Teil der
Regionen. `v19_stage.py mischen` vereinigt ihre Regeln.

Protokoll: results/v19_work/<NAME>/chain.jsonl, Regeldatei
results/v19_work/<NAME>/rules.
"""
from __future__ import annotations

import argparse
import collections
import json
import time
from pathlib import Path

import numpy as np

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v17_search as S
from discharge import v19_rules as R
from discharge import v19_search as S19
import v17_prove as P
import v19_greedy as G
import v19_loop as L
import v19_stage as ST

NEAR = [6, 7, 8, 9, 10, 11, 18, 21]


class Evaluator:
    """Hält Rechenkern und Orakel in einem Prozess über viele Proben."""

    def __init__(self, kmax=15):
        self.kmax = kmax
        self.share = str(L.share_file(kmax))
        self.oracles = {}
        self.offset = 0
        self.confs = []
        self.runs = 0

    def setup(self, d, rules):
        first = not self.oracles
        if not first:
            self.confs = C.state["confs"]
        C.setup(d, rule_file=str(rules), confs=self.confs)
        if d not in self.oracles:
            o = S19.Oracle19(d, kmax=self.kmax, size_max=14, max_tests=40, share=self.share)
            if not first:
                ref = next(iter(self.oracles.values()))
                # Geprüfte und geladene Konfigurationen hängen nicht vom Grad
                # der Nabe ab und werden geteilt.
                o.tested, o.loaded, o.index = ref.tested, ref.loaded, ref.index
                o.off, o.banned = ref.off, ref.banned
            self.oracles[d] = o
        o = self.oracles[d]
        for i in o.off:
            C._lib.v17_conf_off(i, 1)
        C._lib.v17_cache(1)
        o.offset = self.offset
        o.sync()
        self.offset = o.offset
        return o

    def charge(self, o, rules):
        """Obere Schranke für die Endladung der Nabe in der Region o."""
        d = o["degree"]
        self.setup(d, rules)
        f, a = C.forced(np.array(o["low"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
        return int(10 * (6 - d) + f.sum() + a.sum())

    def restricted(self, d, low, upp, rules, node_limit=800, cap=8):
        """Offene Fälle im Axle (low, upp) für den Grad d. Liefert None, wenn
        die Suche eine Grenze erreicht."""
        orc = self.setup(d, rules)
        self.runs += 1
        s = S19.Collector(d, oracle=orc, node_limit=node_limit, **P.OPTS)
        s.open_cap = cap
        try:
            s.explore(np.array(low, dtype=np.int32), np.array(upp, dtype=np.int32), [])
        except S.Open:
            return None
        for o in s.opened:
            o["degree"] = d
        return s.opened

    def bound12(self, low, upp, rules):
        self.setup(12, rules)
        low = np.array(low, dtype=np.int32)
        upp = np.array(upp, dtype=np.int32)
        f, a = C.forced(low, upp)
        return int(C.min_bound(low, upp, 1, 1, int(f[0]), int(f[0] + a[0])))


def valid(ent):
    """Die Regel muss für jede Nabe, die Quelle oder Senke sein kann, ganz im
    Cartwheel liegen."""
    try:
        for d in range(5, 13):
            for m in (False, True):
                B.make_outlet(d, 1, m, ent)
                B.make_outlet(d, -1, m, ent)
    except (ValueError, KeyError, IndexError):
        return False
    return True


def candidate(o, x, level):
    """Regel von der Nabe der Region o zur Speiche x. Stufen: A Nachbarn der
    Quelle, C zusätzlich Hüte und Fächer neben der Kante, D alle Indizes mit
    bestimmter Lage."""
    d = o["degree"]
    low, upp = o["low"], o["upp"]
    phi = R.rule_map(d, low, upp, x, True)
    ring = R.source_ring(d)
    if ring is None:
        return None
    if level == "A":
        idx = set(ring)
    elif level == "B":
        idx = set(ring) | {6, 7, 8, 9}
    elif level == "C":
        idx = set(ring) | set(NEAR)
    else:
        idx = set(range(2, 29))
    ent = [(0, d, d), (1, low[x], upp[x])]
    seen_pos = {0, x}
    for z in sorted(idx):
        if z not in phi:
            continue
        p = phi[z]
        if p in seen_pos or (p > 2 * d and not B.fan_exists(d, low, upp, p)):
            continue
        if B.U[z] not in phi or B.V[z] not in phi:
            continue
        seen_pos.add(p)
        ent.append((z, low[p], upp[p]))
    while True:
        listed = {e[0] for e in ent}
        used = {B.U[e[0]] for e in ent[2:]} | {B.V[e[0]] for e in ent[2:]}
        if not used <= listed:
            # Ein Bezugsknoten fehlt (doppelte Lage). Der abhängige Eintrag entfällt.
            ent = ent[:2] + [e for e in ent[2:] if B.U[e[0]] in listed and B.V[e[0]] in listed]
            continue
        slim = ent[:2] + [e for e in ent[2:] if (e[1], e[2]) != (5, B.INF) or e[0] in used]
        if len(slim) == len(ent):
            break
        ent = slim
    while len(ent) > 2 and not valid(ent):
        ent = ent[:-1]
    return ent if valid(ent) else None


def sink_axle(ent, e):
    """Axle für die Senke als Nabe vom Grad e: das Muster der Regel mit der
    Quelle an der Speiche 1."""
    o = B.make_outlet(e, 1, False, ent)
    if o is None:
        return None
    low, upp = B.trivial_axle(e)
    for p, lo, up in zip(o.pos, o.low, o.upp):
        low[p] = max(low[p], lo)
        upp[p] = min(upp[p], up)
        if low[p] > upp[p]:
            return None
    return low, upp


class Chain:
    def __init__(self, ev, work, base, depth, budget, log):
        self.ev, self.work, self.base = ev, work, base
        self.maxdepth, self.budget0 = depth, budget
        self.log = log
        self.accepted = []
        self.keys = set()
        self.n_file = 0
        self.shared = None
        self.node_limit, self.cap = 200, 4
        self.levels = ("B", "C", "D")
        self.t_region = time.time()
        self.region_seconds = 150
        self.stat = collections.Counter()

    def rules(self, adds):
        path = self.work / "rules_trial"
        R.write_rules(self.base, [(e, f"V19 Kette {i + 1}") for i, e in enumerate(adds)], path)
        return path

    def try_rule(self, ent, adds, depth):
        """Prüft die Seite der Senke. Liefert die zusätzlich nötigen Regeln
        oder None."""
        lo, up = ent[1][1], ent[1][2]
        big = lo >= 9
        if not big and lo != up:
            return None
        extra = []
        for e in ((9, 10, 11) if big else (lo,)):
            ax = sink_axle(ent, e)
            if ax is None:
                continue
            for _ in range(6):
                # Zeitgrenze je Region, damit ein Prozess nicht an einem
                # einzelnen schwierigen Fall hängen bleibt.
                if self.budget <= 0 or time.time() - self.t_region > self.region_seconds:
                    return None
                self.budget -= 1
                self.stat["proben"] += 1
                opened = self.ev.restricted(e, ax[0], ax[1], self.rules(adds + [ent] + extra),
                                            self.node_limit, self.cap)
                if opened is None:
                    self.stat["grenze"] += 1
                    return None
                if not opened:
                    break
                if big or depth >= self.maxdepth:
                    return None
                for v in opened:
                    sub = self.fix(v, adds + [ent] + extra, depth + 1, exclude=1)
                    if sub is None:
                        return None
                    extra += sub
            else:
                return None
        if big:
            ax = sink_axle(ent, 12)
            if ax is not None and self.ev.bound12(ax[0], ax[1], self.rules(adds + [ent] + extra)) > 5:
                self.stat["grad12"] += 1
                return None
        return extra

    def fix(self, o, adds, depth, exclude=None):
        """Sucht Regeln, mit denen die Region o keine positive Endladung mehr
        hat. Liefert die Liste der neuen Regeln oder None."""
        d = o["degree"]
        if d > 8:
            return None
        new = []
        for _ in range(3):
            if self.ev.charge(o, self.rules(adds + new)) <= 0:
                return new
            found = None
            order = sorted(range(1, d + 1), key=lambda x: -o["low"][x])
            for level in self.levels:
                for x in order:
                    if x == exclude:
                        continue
                    lo, up = o["low"][x], o["upp"][x]
                    if not (lo >= 9 or lo == up):
                        continue
                    ent = candidate(o, x, level)
                    if ent is None:
                        continue
                    key = ST.mirror_key(ent)
                    if key in self.keys or any(ST.mirror_key(e) == key for e in adds + new):
                        continue
                    self.keys.add(key)
                    res = self.try_rule(ent, adds + new, depth)
                    if res is not None:
                        if not res:
                            ent = self.relax(ent, adds + new, depth)
                        found = [ent] + res
                        break
                    if self.budget <= 0:
                        return None
                if found:
                    break
            if not found:
                return None
            new += found
        return new if self.ev.charge(o, self.rules(adds + new)) <= 0 else None

    def relax(self, ent, adds, depth):
        """Lässt Bedingungen einer angenommenen Regel weg, solange die Probe
        auf der Seite der Senke weiter besteht. Allgemeinere Regeln schliessen
        mehr Regionen, und die Regeldatei bleibt klein. Ein Eintrag, den ein
        anderer als Bezug braucht, bleibt mit dem Intervall 5 bis unendlich
        stehen."""
        saved = self.budget
        # Kurze Proben: Eine Lockerung zählt nur, wenn die Suche das Muster
        # rasch und ohne offenen Fall erledigt.
        self.node_limit, self.cap = 60, 0
        for z in [e[0] for e in ent[2:]][::-1]:
            used = {B.U[e[0]] for e in ent[2:]} | {B.V[e[0]] for e in ent[2:]}
            if z in used:
                cand = [e if e[0] != z else (z, 5, B.INF) for e in ent]
                if cand == ent:
                    continue
            else:
                cand = [e for e in ent if e[0] != z]
            if not valid(cand):
                continue
            key = ST.mirror_key(cand)
            if key in self.keys:
                continue
            self.keys.add(key)
            self.budget = 2
            self.stat["lockerungen"] += 1
            if self.try_rule(cand, adds, self.maxdepth) == []:
                ent = cand
                self.stat["gelockert"] += 1
        self.budget = saved
        self.node_limit, self.cap = getattr(self, "node_limit0", 200), 4
        return ent

    def sync(self):
        """Liest Regeln nach, die andere Prozesse angenommen haben."""
        if self.shared is None or not self.shared.exists():
            return
        lines = self.shared.read_text().split("\n")
        for line in lines[self.n_file:]:
            if not line.strip():
                continue
            ent = [tuple(e) for e in json.loads(line)]
            key = ST.mirror_key(ent)
            if all(ST.mirror_key(e) != key for e in self.accepted):
                self.accepted.append(ent)
                self.keys.add(key)
        self.n_file = len(lines) - 1

    def top(self, n, o):
        self.sync()
        self.budget = self.budget0
        t0 = self.t_region = time.time()
        res = self.fix(o, list(self.accepted), 0)
        rec = dict(region=n, pattern=G.pattern(o), charge=o["charge"], fixed=res is not None,
                   new_rules=[dict(entries=e, text=R.describe(e)) for e in (res or [])],
                   proben=self.budget0 - self.budget, seconds=round(time.time() - t0, 1))
        if res is not None:
            self.accepted += res
            self.keys |= {ST.mirror_key(e) for e in res}
            if self.shared is not None:
                with open(self.shared, "a") as f:
                    for e in res:
                        f.write(json.dumps(e) + "\n")
            R.write_rules(self.base, [(e, f"V19 Kette {i + 1}") for i, e in enumerate(self.accepted)],
                          self.work / "rules")
        with open(self.work / "chain.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
        self.log(f"Region {n} {rec['pattern']}: {'geschlossen' if rec['fixed'] else 'offen'} "
                 f"mit {len(rec['new_rules'])} neuen Regeln, {rec['proben']} Proben, "
                 f"{rec['seconds']} s")
        return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("offen")
    ap.add_argument("name")
    ap.add_argument("--minuten", type=float, default=30)
    ap.add_argument("--tiefe", type=int, default=3)
    ap.add_argument("--budget", type=int, default=40)
    ap.add_argument("--basis", default=str(G.BASE))
    ap.add_argument("--kmax", type=int, default=15)
    ap.add_argument("--anzahl", type=int, default=0)
    ap.add_argument("--sekunden", type=float, default=150, help="Zeitgrenze je Region")
    ap.add_argument("--stufen", nargs="*", default=["B", "C", "D"])
    ap.add_argument("--knoten", type=int, default=200, help="Knotengrenze je Probe")
    ap.add_argument("--gemeinsam", default=None,
                    help="Datei unter results/v19_work, über die parallele Läufe Regeln teilen")
    ap.add_argument("--teil", type=int, nargs=2, default=None,
                    help="I N: nur Speichenmuster mit Rang I modulo N (für parallele Läufe)")
    a = ap.parse_args()
    work = L.WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    opened = json.load(open(a.offen))
    freq = collections.Counter(G.pattern(o) for o in opened)
    order = sorted(range(len(opened)), key=lambda i: (-freq[G.pattern(opened[i])], i))
    if a.teil:
        rank = {p: i for i, (p, _) in enumerate(freq.most_common())}
        order = [i for i in order if rank[G.pattern(opened[i])] % a.teil[1] == a.teil[0]]
    if a.anzahl:
        order = order[:a.anzahl]
    ev = Evaluator(a.kmax)
    ch = Chain(ev, work, a.basis, a.tiefe, a.budget, lambda s: print(s, flush=True))
    ch.region_seconds = a.sekunden
    ch.levels = tuple(a.stufen)
    ch.node_limit0 = a.knoten
    ch.node_limit = a.knoten
    if a.gemeinsam:
        ch.shared = L.WORK / a.gemeinsam
        ch.sync()
    R.write_rules(a.basis, [(e, f"V19 Kette {i + 1}") for i, e in enumerate(ch.accepted)],
                  work / "rules")
    t0 = time.time()
    summary = collections.Counter()
    for n in order:
        o = opened[n]
        ch.sync()
        if ev.charge(o, ch.rules(ch.accepted)) <= 0:
            summary["schon_geschlossen"] += 1
            continue
        if time.time() - t0 > 60 * a.minuten:
            summary["nicht_versucht"] += 1
            continue
        rec = ch.top(n, o)
        summary["geschlossen" if rec["fixed"] else "offen"] += 1
    summary.update(regeln=len(ch.accepted), proben=ev.runs, sekunden=round(time.time() - t0, 1))
    summary.update(ch.stat)
    (work / "chain_summary.json").write_text(json.dumps(dict(summary), indent=1))
    (work / "rules.json").write_text(json.dumps(
        [dict(entries=e, text=R.describe(e)) for e in ch.accepted], indent=1))
    print(dict(summary), flush=True)


if __name__ == "__main__":
    main()
