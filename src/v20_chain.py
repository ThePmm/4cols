"""V20: Regelsuche für die Ringschranke 14.

Das Skript erweitert die Kettensuche aus V19 (v19_chain.Chain).

- Quellen sind Naben vom Grad 7 und 8.
- Kandidaten entstehen zuerst aus den Intervallen der Region und danach aus
  ihrer Ergänzung, in der jede freie Position «9 oder mehr» ist.
- Ein Kandidat, dessen Muster mit dem eigenen Spiegelbild verträglich und
  nicht symmetrisch ist, wird verworfen (discharge/v20_rules.py). Mit
  --manuskript gilt stattdessen die Bedingung (ii) des Manuskripts im Wortlaut.
- Die Regionen werden nach Speichenmuster zusammengefasst. Je Muster prüft das
  Skript in einem Zug, welche Regionen die schon angenommenen Regeln
  schliessen.

Eine Region gilt als geschlossen, wenn die Endladung in der ganzen Region
nicht mehr positiv sein kann. Gelingt das nicht, schliesst das Skript nur ihre
Ergänzung. Massgeblich bleibt der vollständige Lauf (v20_stage.py).

Speicher: ein Prozess, rund 0,4 GB.

Aufruf:
    python3 v20_chain.py NAME OFFEN.json [OFFEN.json ...] --basis REGELDATEI
        [--minuten 20] [--tiefe 2] [--budget 30] [--stufen A B D]
        [--knoten 300] [--sekunden 150] [--gemeinsam DATEI] [--teil I N]

Protokoll: results/v20_work/<NAME>/chain.jsonl, Regeldatei
results/v20_work/<NAME>/rules.
"""
from __future__ import annotations

import argparse
import collections
import json
import time

import numpy as np

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v19_rules as R
from discharge import v20_rules as V
import v19_chain as CH
import v19_greedy as G
import v19_stage as ST
import v20_loop as L20

WORK = L20.WORK


def completion(o):
    """Region mit den Graden der Ergänzung (freie Positionen «9 oder mehr»)."""
    return dict(o, low=o.get("low_plus", o["low"]))


def pattern(o):
    return f"{o['degree']}:{G.pattern(completion(o))}"


class Chain20(CH.Chain):
    strict = True
    min_sink = 7      # Senken vom Grad 5 und 6 haben in V19 nie bestanden.
    only_completion = False
    widen = False
    rounds = 4
    sub_nodes = 1500
    sub_cap = 60
    order_mode = "index"
    relax_nodes = 60

    def relax_order(self, ent):
        """Reihenfolge, in der die Lockerung Bedingungen zu streichen versucht.
        "index": absteigend nach Index wie in V19. "quelle": zuerst die
        Nachbarn der Quelle, die nicht Nachbarn der Senke sind. "senke":
        diese Nachbarn zuletzt."""
        idx = [e[0] for e in ent[2:]][::-1]
        ring = (17, 13, 12, 5, 4)
        if self.order_mode == "quelle":
            return [z for z in ring if z in idx] + [z for z in idx if z not in ring]
        if self.order_mode == "senke":
            return [z for z in idx if z not in ring] + [z for z in ring if z in idx]
        return idx

    light = False

    def rules(self, adds, full=False):
        """Regeldatei für eine Probe. Mit `light` enthält sie nur die Basis
        und die Regeln der laufenden Kette, nicht die früher angenommenen.
        Proben sind dann schneller, weil der Grad 7 weniger Outlets hat. Das
        Zusammenspiel mit den früheren Regeln prüft die Nachprüfung in
        v20_stage.py auswahl."""
        if self.light and not full:
            old = {id(e) for e in self.accepted}
            adds = [e for e in adds if id(e) not in old]
        path = self.work / "rules_trial"
        R.write_rules(self.base, [(e, f"V20 Kette {i + 1}") for i, e in enumerate(adds)], path)
        return path

    def allowed(self, ent):
        bad = V.relation(ent) == V.BOTH if self.strict else V.violates_ii(ent)
        if bad:
            self.stat["spiegelvertraeglich"] += 1
        return not bad

    def fix(self, o, adds, depth, exclude=None):
        """Sucht Regeln für die Region o. Zuerst für die ganze Region mit
        Kandidaten aus ihren Intervallen. Gelingt das nicht, für ihre
        Ergänzung («9 oder mehr» an den freien Positionen). Die übrigen
        Teilfälle der Region erscheinen dann im nächsten vollständigen Lauf
        als eigene Regionen."""
        d = o["degree"]
        if d > 8:
            return None
        comp = completion(o)
        self.last_whole = False
        if not self.only_completion and comp["low"] != o["low"]:
            res = self._fix(o, o, adds, depth, exclude)
            if res is not None:
                self.last_whole = True
                return res
        res = self._fix(comp, comp, adds, depth, exclude)
        self.last_whole = res is not None and comp["low"] == o["low"]
        return res

    def _fix(self, src, target, adds, depth, exclude):
        d = src["degree"]
        comp = completion(src)
        new = []
        for _ in range(3):
            if self.ev.charge(target, self.rules(adds + new, full=True)) <= 0:
                return new
            found = None
            order = sorted(range(1, d + 1), key=lambda x: -comp["low"][x])
            for level in self.levels:
                for x in order:
                    if x == exclude:
                        continue
                    lo, up = comp["low"][x], comp["upp"][x]
                    if not (lo >= 9 or lo == up) or lo < self.min_sink:
                        continue
                    if (src["low"][x], src["upp"][x]) != (lo, up):
                        continue      # freie Speiche: Senke nur in der Ergänzung
                    ent = CH.candidate(src, x, level)
                    if ent is None:
                        continue
                    key = ST.mirror_key(ent)
                    if key in self.keys or any(ST.mirror_key(e) == key for e in adds + new):
                        continue
                    self.keys.add(key)
                    if not self.allowed(ent):
                        continue
                    self.stat["kandidaten"] += 1
                    res = self.try_rule(ent, adds + new, depth)
                    if res is not None:
                        if not res:
                            ent = self.relax(ent, adds + new, depth)
                        found = [ent] + res
                        break
                    self.stat["verworfen"] += 1
                    if self.budget <= 0:
                        return None
                if found:
                    break
            if not found:
                return None
            new += found
        return new if self.ev.charge(target, self.rules(adds + new, full=True)) <= 0 else None

    def relax(self, ent, adds, depth):
        """Wie in V19, zusätzlich muss jede gelockerte Regel zulässig bleiben."""
        saved = self.budget
        self.node_limit, self.cap = self.relax_nodes, 0
        for z in self.relax_order(ent):
            used = {B.U[e[0]] for e in ent[2:]} | {B.V[e[0]] for e in ent[2:]}
            if z in used:
                cand = [e if e[0] != z else (z, 5, B.INF) for e in ent]
                if cand == ent:
                    continue
            else:
                cand = [e for e in ent if e[0] != z]
            if not CH.valid(cand) or not self.allowed(cand):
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
        if self.widen:
            # Zweiter Schritt: verbleibende Bedingungen nach oben öffnen
            # («k oder mehr»). Nachbarn von höherem Grad geben der Senke
            # weniger Ladung, deshalb besteht die Probe oft weiter.
            for z in [e[0] for e in ent[2:]]:
                while True:
                    cur = next(e for e in ent if e[0] == z)
                    if cur[2] != B.INF:
                        new = (z, cur[1], B.INF)        # «k oder mehr»
                    elif cur[1] > 6:
                        new = (z, cur[1] - 1, B.INF)    # untere Grenze senken
                    else:
                        break
                    cand = [e if e[0] != z else new for e in ent]
                    if not CH.valid(cand) or not self.allowed(cand):
                        break
                    key = ST.mirror_key(cand)
                    if key in self.keys:
                        break
                    self.keys.add(key)
                    self.budget = 2
                    self.stat["oeffnungen"] += 1
                    if self.try_rule(cand, adds, self.maxdepth) != []:
                        break
                    ent = cand
                    self.stat["geoeffnet"] += 1
        self.budget = saved
        self.node_limit, self.cap = self.node_limit0, self.cap0
        return ent

    def top(self, n, o):
        self.sync()
        self.budget = self.budget0
        t0 = self.t_region = time.time()
        res = self.fix(o, list(self.accepted), 0)
        rec = dict(region=n, pattern=pattern(o), charge=o["charge"], fixed=res is not None,
                   whole=bool(res is not None and self.last_whole),
                   new_rules=[dict(entries=e, text=R.describe(e)) for e in (res or [])],
                   proben=self.budget0 - self.budget, seconds=round(time.time() - t0, 1))
        if res is not None:
            self.accepted += res
            self.keys |= {ST.mirror_key(e) for e in res}
            self.stat["angenommen"] += len(res)
            if self.shared is not None:
                with open(self.shared, "a") as f:
                    for e in res:
                        f.write(json.dumps(e) + "\n")
            R.write_rules(self.base, [(e, f"V20 Kette {i + 1}") for i, e in enumerate(self.accepted)],
                          self.work / "rules")
        with open(self.work / "chain.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
        art = "offen" if not rec["fixed"] else ("geschlossen" if rec["whole"] else "Ergänzung geschlossen")
        self.log(f"Region {n} {rec['pattern']}: {art} "
                 f"mit {len(rec['new_rules'])} neuen Regeln, {rec['proben']} Proben, "
                 f"{rec['seconds']} s")
        return rec


    def accept(self, res):
        self.accepted += res
        self.keys |= {ST.mirror_key(e) for e in res}
        self.stat["angenommen"] += len(res)
        if self.shared is not None:
            with open(self.shared, "a") as f:
                for e in res:
                    f.write(json.dumps(e) + "\n")

    def close(self, n, o):
        """Schliesst die Region o mit einer kleinen Fallunterscheidung. Die
        Sammelsuche läuft nur auf dem Axle der Region und liefert die
        Teilfälle, die mit den angenommenen Regeln offen sind. Teilfälle mit
        einer reduzierbaren Konfiguration scheiden dabei aus. Für jeden
        offenen Teilfall sucht `fix` eine Regel. Danach läuft die Suche neu,
        bis kein Teilfall offen bleibt oder kein Fortschritt mehr entsteht."""
        self.sync()
        t0 = self.t_region = time.time()
        d = o["degree"]
        new, status, left = [], "offen", None
        for _ in range(self.rounds):
            sub = self.ev.restricted(d, o["low"], o["upp"], self.rules(self.accepted, full=True),
                                     self.sub_nodes, self.sub_cap)
            if sub is None:
                status = "Grenze"
                break
            left = len(sub)
            if not sub:
                status = "geschlossen"
                break
            progress = False
            for v in sub:
                if time.time() - t0 > self.region_seconds:
                    break
                self.budget = self.budget0
                res = self.fix(v, list(self.accepted), 0)
                if res:
                    self.accept(res)
                    new += res
                    progress = True
                elif res is None:
                    self.stat["teilfall_offen"] += 1
            if not progress or time.time() - t0 > self.region_seconds:
                break
        rec = dict(region=n, pattern=pattern(o), charge=o["charge"], status=status, rest=left,
                   fixed=status == "geschlossen", whole=status == "geschlossen",
                   new_rules=[dict(entries=e, text=R.describe(e)) for e in new],
                   seconds=round(time.time() - t0, 1))
        with open(self.work / "chain.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
        self.log(f"Region {n} {rec['pattern']}: {status}, {len(new)} neue Regeln, "
                 f"{left} Teilfälle offen, {rec['seconds']} s")
        return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("offen", nargs="+")
    ap.add_argument("--basis", required=True)
    ap.add_argument("--minuten", type=float, default=20)
    ap.add_argument("--tiefe", type=int, default=2)
    ap.add_argument("--budget", type=int, default=30)
    ap.add_argument("--kmax", type=int, default=14)
    ap.add_argument("--sekunden", type=float, default=150, help="Zeitgrenze je Region")
    ap.add_argument("--stufen", nargs="*", default=["A", "B", "D"])
    ap.add_argument("--knoten", type=int, default=300, help="Knotengrenze je Probe")
    ap.add_argument("--faelle", type=int, default=4, help="offene Fälle je Probe, die eine Kette fortsetzen darf")
    ap.add_argument("--versuche", type=int, default=2, help="Fehlversuche je Muster")
    ap.add_argument("--gemeinsam", default=None, help="Datei unter results/v20_work für Regeln paralleler Läufe")
    ap.add_argument("--teil", type=int, nargs=2, default=None, help="I N: Muster mit Rang I modulo N")
    ap.add_argument("--manuskript", action="store_true", help="Bedingung (ii) im Wortlaut statt der strengen Fassung")
    ap.add_argument("--ordnung", default="index", choices=["index", "quelle", "senke"],
                    help="Reihenfolge der Lockerung")
    ap.add_argument("--nur-ergaenzung", dest="nur", action="store_true",
                    help="Kandidaten nur aus der Ergänzung der Region bilden")
    ap.add_argument("--locker-knoten", dest="locker", type=int, default=60, help="Knotengrenze der Lockerung")
    ap.add_argument("--oeffnen", action="store_true", help="Bedingungen nach der Lockerung nach oben öffnen")
    ap.add_argument("--leicht", action="store_true",
                    help="Proben nur mit der Basis und der laufenden Kette (schneller)")
    ap.add_argument("--teilfaelle", action="store_true",
                    help="jede Region mit einer kleinen Fallunterscheidung schliessen (Chain20.close)")
    a = ap.parse_args()
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    opened = []
    for f in a.offen:
        opened += json.load(open(f))
    groups = collections.defaultdict(list)
    for i, o in enumerate(opened):
        groups[pattern(o)].append(i)
    order = sorted(groups, key=lambda p: (-len(groups[p]), p))
    if a.teil:
        # Aufteilung nach Regionen und nicht nach Mustern, damit die Prozesse
        # gleich ausgelastet sind. Die Regeln der anderen kommen über die
        # gemeinsame Datei.
        for p in order:
            groups[p] = [i for i in groups[p] if i % a.teil[1] == a.teil[0]]
        order = [p for p in order if groups[p]]
    ev = CH.Evaluator(a.kmax)
    ch = Chain20(ev, work, a.basis, a.tiefe, a.budget, lambda s: print(s, flush=True))
    ch.strict = not a.manuskript
    ch.order_mode = a.ordnung
    ch.only_completion = a.nur
    ch.relax_nodes = a.locker
    ch.widen = a.oeffnen
    ch.light = a.leicht
    ch.region_seconds = a.sekunden
    ch.levels = tuple(a.stufen)
    ch.node_limit = ch.node_limit0 = a.knoten
    ch.cap = ch.cap0 = a.faelle
    if a.gemeinsam:
        ch.shared = WORK / a.gemeinsam
        ch.sync()
    R.write_rules(a.basis, [(e, f"V20 Kette {i + 1}") for i, e in enumerate(ch.accepted)], work / "rules")

    def still_open(idxs):
        """Regionen aus idxs, in denen die Endladung mit den angenommenen
        Regeln noch positiv sein kann. Ein Aufbau des Rechenkerns je Grad."""
        out = []
        rules = ch.rules(ch.accepted, full=True)
        for d in sorted({opened[i]["degree"] for i in idxs}):
            ev.setup(d, rules)
            for i in idxs:
                o = opened[i]
                if o["degree"] != d:
                    continue
                f, al = C.forced(np.array(o["low"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
                if 10 * (6 - d) + f.sum() + al.sum() > 0:
                    out.append(i)
        return out

    t0 = time.time()
    summary = collections.Counter()
    for pat in order:
        idxs = groups[pat]
        tried = set()
        fails = 0
        while True:
            ch.sync()
            rest = still_open(idxs)
            if not rest:
                summary["muster_geschlossen"] += 1
                break
            if time.time() - t0 > 60 * a.minuten:
                summary["muster_nicht_versucht" if not tried else "muster_offen"] += 1
                break
            cand = [i for i in rest if i not in tried]
            if not cand or fails >= a.versuche:
                summary["muster_offen"] += 1
                break
            i = cand[0]
            tried.add(i)
            if a.teilfaelle:
                rec = ch.close(i, opened[i])
                summary["region_" + rec["status"]] += 1
            else:
                rec = ch.top(i, opened[i])
                summary["ganz" if rec["whole"] else ("nur_ergaenzung" if rec["fixed"] else "region_offen")] += 1
            fails += not rec["fixed"]
    summary.update(regeln=len(ch.accepted), proben=ev.runs, sekunden=round(time.time() - t0, 1))
    summary.update(ch.stat)
    (work / "chain_summary.json").write_text(json.dumps(dict(summary), indent=1))
    (work / "rules.json").write_text(json.dumps(
        [dict(entries=e, text=R.describe(e)) for e in ch.accepted], indent=1))
    print(dict(summary), flush=True)


if __name__ == "__main__":
    main()
