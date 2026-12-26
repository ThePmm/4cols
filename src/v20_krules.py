"""V20: Regeln, deren Muster aus Sicht der Senke eine reduzierbare Konfiguration enthält.

Ausgangspunkt ist ein offener Fall W mit Nabe h. Für eine Speiche s von h
wird die Regel von h nach s gebildet, die alle Knoten mit bestimmter Lage
nennt (Stufe D aus V19). Ihr Muster legt im Cartwheel von s einen Axle fest.
Ist dieser Axle reduzierbar (Reduce des Rechenkerns, Konfigurationen mit Ring
bis KMAX), dann erscheint in jedem Cartwheel von s, in dem die Regel greift,
eine reduzierbare Konfiguration. Die Senke kann die Ladung deshalb immer
aufnehmen. Eine Suche auf der Seite der Senke ist dafür nicht nötig.

Danach lässt das Skript Bedingungen der Regel einzeln weg, solange der Axle
der Senke reduzierbar bleibt und die Regel gültig und zulässig ist. Übrig
bleibt eine Regel, die im Wesentlichen nur die Konfiguration beschreibt. Sie
gilt für jede Nabe, an der diese Konfiguration in derselben Lage zur Kante
liegt, und schliesst deshalb viele offene Fälle.

Zulässig heisst wie in v20_chain.py: Das Muster ist symmetrisch oder mit dem
eigenen Spiegelbild unverträglich. Mit --manuskript gilt die Bedingung (ii)
des Manuskripts im Wortlaut.

Senken haben einen bestimmten Grad von 5 bis 8. Speichen vom Grad 9 oder mehr
behandelt v20_chain.py.

Speicher: ein Prozess, rund 0,4 GB.

Aufruf:
    python3 v20_krules.py NAME OFFEN.json [...] --basis REGELDATEI
        [--gemeinsam DATEI] [--teil I N] [--minuten 20] [--manuskript]

Protokoll: results/v20_work/<NAME>/krules.jsonl und summary.json. Die Regeln
stehen in der gemeinsamen Datei (eine Regel je Zeile).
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
import v19_stage as ST
import v20_chain as C20
import v20_loop as L20

WORK = L20.WORK


class KRules:
    def __init__(self, ev, base, strict, log):
        self.ev, self.base, self.strict, self.log = ev, base, strict, log
        self.deg = None
        self.stat = collections.Counter()
        self.cache = {}

    def allowed(self, ent):
        return V.relation(ent) != V.BOTH if self.strict else not V.violates_ii(ent)

    def switch(self, e):
        """Rechenkern für den Grad e der Senke. Reduce hängt nicht von den
        Regeln ab, deshalb genügt die Basis."""
        if self.deg != e:
            self.orc = self.ev.setup(e, self.base)
            self.deg = e
        return self.orc

    def reducible(self, ent, e, discover=False):
        ax = CH.sink_axle(ent, e)
        if ax is None:
            return False
        low = np.array(ax[0], dtype=np.int32)
        upp = np.array(ax[1], dtype=np.int32)
        if discover:
            hit, _ = self.orc.exhaustive(low, upp)
            if not hit:
                return False
            return bool(self.orc.reduce_banning(low, upp))
        return bool(C.reduce(low, upp))

    def rule(self, comp, x):
        """Kleinste gefundene Regel von der Nabe zur Speiche x oder None."""
        lo, up = comp["low"][x], comp["upp"][x]
        if lo != up or up > 8:
            return None
        ent = CH.candidate(comp, x, "D")
        if ent is None:
            self.stat["kein_kandidat"] += 1
            return None
        key0 = (lo, tuple(ent))
        if key0 in self.cache:
            return self.cache[key0]
        self.switch(lo)
        res = None
        if not self.reducible(ent, lo, discover=True):
            self.stat["senke_nicht_reduzierbar"] += 1
        elif not self.allowed(ent):
            self.stat["spiegelvertraeglich"] += 1
        else:
            cur = list(ent)
            for z in [en[0] for en in ent[2:]][::-1]:
                used = {B.U[en[0]] for en in cur[2:]} | {B.V[en[0]] for en in cur[2:]}
                if z in used:
                    cand = [en if en[0] != z else (z, 5, B.INF) for en in cur]
                else:
                    cand = [en for en in cur if en[0] != z]
                if cand == cur or not CH.valid(cand) or not self.allowed(cand):
                    continue
                if self.reducible(cand, lo):
                    cur = cand
            # Vakuöse Bedingungen ohne abhängigen Eintrag entfallen.
            while True:
                used = {B.U[en[0]] for en in cur[2:]} | {B.V[en[0]] for en in cur[2:]}
                slim = cur[:2] + [en for en in cur[2:] if (en[1], en[2]) != (5, B.INF) or en[0] in used]
                if len(slim) == len(cur) or not CH.valid(slim) or not self.allowed(slim) \
                        or not self.reducible(slim, lo):
                    break
                cur = slim
            res = cur
            self.stat["senke_reduzierbar"] += 1
        self.cache[key0] = res
        return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("offen", nargs="+")
    ap.add_argument("--basis", required=True)
    ap.add_argument("--kmax", type=int, default=14)
    ap.add_argument("--minuten", type=float, default=20)
    ap.add_argument("--gemeinsam", default=None)
    ap.add_argument("--teil", type=int, nargs=2, default=None, help="I N: Regionen mit Index I modulo N")
    ap.add_argument("--block", type=int, default=40)
    ap.add_argument("--manuskript", action="store_true")
    a = ap.parse_args()
    work = WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    opened = []
    for f in a.offen:
        opened += json.load(open(f))
    idxs = list(range(len(opened)))
    if a.teil:
        idxs = [i for i in idxs if i % a.teil[1] == a.teil[0]]
    ev = CH.Evaluator(a.kmax)
    kr = KRules(ev, a.basis, not a.manuskript, print)
    shared = WORK / a.gemeinsam if a.gemeinsam else work / "shared.jsonl"
    shared.touch()
    accepted, keys, n_file = [], {}, 0
    trial = work / "rules_trial"
    summary = collections.Counter()
    t0 = time.time()
    block_id = 0

    def sync():
        nonlocal n_file
        lines = shared.read_text().split("\n")
        for line in lines[n_file:]:
            if line.strip():
                ent = [tuple(e) for e in json.loads(line)]
                key = ST.mirror_key(ent)
                if key not in keys:
                    keys[key] = -1
                    accepted.append(ent)
        n_file = len(lines) - 1

    def charges(block):
        R.write_rules(a.basis, [(e, "K") for e in accepted], trial)
        out = {}
        for d in sorted({opened[i]["degree"] for i in block}):
            ev.setup(d, trial)
            kr.deg = None
            for i in block:
                o = opened[i]
                if o["degree"] == d:
                    f, al = C.forced(np.array(o["low_plus"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
                    out[i] = int(10 * (6 - d) + f.sum() + al.sum())
        return out

    log = open(work / "krules.jsonl", "a")
    for b in range(0, len(idxs), a.block):
        if time.time() - t0 > 60 * a.minuten:
            summary["nicht_versucht"] += len(idxs) - b
            break
        block = idxs[b:b + a.block]
        block_id += 1
        sync()
        ch = charges(block)
        for i in block:
            if ch[i] <= 0:
                summary["schon_geschlossen"] += 1
                continue
            o = opened[i]
            comp = C20.completion(o)
            d = o["degree"]
            need = ch[i]
            new = []
            order = sorted(range(1, d + 1), key=lambda x: (-comp["low"][x], x))
            for x in order:
                if need <= 0:
                    break
                ent = kr.rule(comp, x)
                if ent is None:
                    continue
                key = ST.mirror_key(ent)
                if key in keys:
                    # Eine Regel aus diesem Block ist in der Ladung noch nicht
                    # berücksichtigt, eine ältere schon.
                    if keys[key] == block_id:
                        need -= 1
                    continue
                keys[key] = block_id
                accepted.append(ent)
                new.append(ent)
                need -= 1
                with open(shared, "a") as f:
                    f.write(json.dumps(ent) + "\n")
            summary["geschlossen" if need <= 0 else "offen"] += 1
            log.write(json.dumps(dict(region=i, pattern=C20.pattern(o), charge=o["charge"], rest=need,
                                      new=[R.describe(e) for e in new])) + "\n")
            log.flush()
    summary.update(regeln_eigene=sum(1 for k in keys.values() if k > 0), regeln_gesamt=len(accepted),
                   sekunden=round(time.time() - t0, 1))
    summary.update(kr.stat)
    (work / "summary.json").write_text(json.dumps(dict(summary), indent=1))
    print(dict(summary), flush=True)


if __name__ == "__main__":
    main()
