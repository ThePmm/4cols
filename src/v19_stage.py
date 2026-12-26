"""V19: Regelmengen aus offenen Fällen bauen und als Ganzes prüfen.

    python3 v19_stage.py bauen OFFEN.json NAME --senke 9 --stufe A
                         [--basis REGELDATEI] [--plus] [--muster M ...]
        Schreibt results/v19_work/NAME/rules: die Basis und je offenem Fall
        eine Regel von der Nabe zu jeder Speiche der Klasse --senke
        (5, 6, 7, 8 oder 9 für «9 oder mehr»). Spiegelbildliche und
        gleiche Regeln entstehen nur einmal. Mit --plus gelten für freie
        Positionen die Grade der Ergänzung («9 oder mehr») statt der
        Intervalle der Region.

    python3 v19_stage.py mischen NAME TEIL ... [--basis-regeln DATEI.json]
        Vereinigt die Regeln aus results/v19_work/TEIL/rules.json zu
        results/v19_work/NAME/rules (Basis L_42).

    python3 v19_stage.py kuerzen NAME GEMEINSAM OFFEN.json [--basis REGELDATEI]
        Liest die Regeln aus results/v19_work/GEMEINSAM (eine Regel je
        Zeile, von v19_chain.py), streicht entbehrliche und schreibt
        results/v19_work/NAME/rules.

    python3 v19_stage.py pruefen NAME [Grade] [--cap N] [--zwoelf]
        Lässt die Suche mit dieser Regeldatei laufen, sammelt offene Fälle
        und berechnet für Grad 12 die kleinste Schranke je Speiche.
"""
from __future__ import annotations

import argparse
import json

from discharge import v19_core  # noqa: F401  (grösserer Rechenkern, vor allen Rechnungen)
from discharge import v17_base as B
from discharge import v17_core as C
from discharge import v19_rules as R
from discharge import v19_search as S19
import v19_greedy as G
import v19_loop as L


def sink_ok(o, x, sink, plus):
    low = o["low_plus"] if plus else o["low"]
    lo, up = low[x], o["upp"][x]
    return lo >= 9 if sink == 9 else (lo, up) == (sink, sink)


def mirror_key(ent):
    """Schlüssel einer Regel bis auf Spiegelung: die Outlets für die Quelle
    als Nabe in beiden Lagen."""
    d = ent[0][1]
    keys = []
    for m in (False, True):
        o = B.make_outlet(d, -1, m, ent)
        keys.append(R.outlet_key(o))
    return min(keys)


def build(a):
    opened = json.load(open(a.offen))
    work = L.WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    for o in opened:
        if a.muster and G.pattern(o) not in a.muster:
            continue
        src = dict(o, low=o["low_plus"]) if a.plus else o
        for x in range(1, o["degree"] + 1):
            if not sink_ok(o, x, a.senke, a.plus):
                continue
            ent = G.region_candidate(src, x, a.stufe)
            key = mirror_key(ent)
            if key not in seen:
                seen[key] = (ent, f"V19 {G.pattern(o)} Senke {a.senke} Stufe {a.stufe}")
    adds = list(seen.values())
    base = a.basis or str(G.BASE)
    nums = R.write_rules(base, adds, work / "rules")
    (work / "rules.json").write_text(json.dumps(
        dict(basis=base, senke=a.senke, stufe=a.stufe, plus=a.plus,
             rules=[dict(number=n, entries=e, comment=c, text=R.describe(e))
                    for n, (e, c) in zip(nums, adds)]), indent=1))
    print(f"{len(adds)} neue Regeln in {work / 'rules'}")
    for e, c in adds[:60]:
        print("  ", c, "|", R.describe(e))


def bound12(rules, kmax=15):
    """Kleinste Schranke, die CheckBound für eine einzelne Speiche einer Nabe
    vom Grad 12 bestätigt, je Grad der Speiche."""
    C.setup(12, rule_file=str(rules), confs=[])
    orc = S19.Oracle19(12, kmax=kmax, size_max=14, max_tests=40, share=str(L.share_file(kmax)))
    orc.sync()
    low, upp = C.axle(12)
    f, a = C.forced(low, upp)
    return int(C.min_bound(low, upp, 1, 1, int(f[0]), int(f[0] + a[0])))


def check(a):
    work = L.WORK / a.name
    rules = work / "rules"
    degs = a.grade or [5, 6, 7, 8, 9, 10, 11]
    summary, opened = L.run(rules, a.tag or a.name, degs, a.kmax, a.cap,
                            log=lambda s: print(s, flush=True), workers=a.workers)
    if a.zwoelf:
        summary["bound12"] = bound12(rules, a.kmax)
        print(f"[{a.name}] Grad 12: kleinste Schranke je Speiche {summary['bound12']}", flush=True)
    (L.ROOT / "results" / f"v19_{a.tag or a.name}.json").write_text(json.dumps(summary, indent=1))


def merge(a):
    """Vereinigt die Regeln mehrerer Läufe von v19_chain.py. Gleiche und
    spiegelbildliche Regeln bleiben nur einmal stehen."""
    work = L.WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    if a.basis_regeln:
        prior = json.load(open(a.basis_regeln))
        for r in (prior["rules"] if isinstance(prior, dict) else prior):
            ent = [tuple(e) for e in r["entries"]]
            seen.setdefault(mirror_key(ent), ent)
    for part in a.teile:
        for r in json.load(open(L.WORK / part / "rules.json")):
            ent = [tuple(e) for e in r["entries"]]
            seen.setdefault(mirror_key(ent), ent)
    adds = list(seen.values())
    nums = R.write_rules(str(G.BASE), [(e, f"V19 Regel {i + 1}") for i, e in enumerate(adds)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e)) for n, e in zip(nums, adds)], indent=1))
    print(f"{len(adds)} Regeln in {work / 'rules'}")


def prune(a):
    """Entfernt Regeln, die für die offenen Fälle entbehrlich sind.

    Für jede Regel und jede Region wird berechnet, um wie viel die Regel die
    Schranke der Endladung senkt. Danach werden Regeln einzeln gestrichen,
    solange jede Region, die mit allen Regeln geschlossen ist, geschlossen
    bleibt. Ob die gekürzte Regelmenge alle Grade schliesst, entscheidet erst
    der vollständige Lauf."""
    import numpy as np
    work = L.WORK / a.name
    work.mkdir(parents=True, exist_ok=True)
    seen = {}
    for line in open(L.WORK / a.gemeinsam):
        if line.strip():
            ent = [tuple(e) for e in json.loads(line)]
            seen.setdefault(mirror_key(ent), ent)
    rules = list(seen.values())
    opened = json.load(open(a.offen))
    tmp = work / "rules_tmp"

    def charges(adds):
        R.write_rules(a.basis, [(e, "x") for e in adds], tmp)
        C.setup(opened[0]["degree"], rule_file=str(tmp), confs=[])
        out = []
        for o in opened:
            f, al = C.forced(np.array(o["low"], dtype=np.int32), np.array(o["upp"], dtype=np.int32))
            out.append(int(10 * (6 - o["degree"]) + f.sum() + al.sum()))
        return np.array(out)

    base = charges([])
    net = np.array([base - charges([r]) for r in rules])
    total = base - net.sum(axis=0)
    closed = total <= 0
    keep = [True] * len(rules)
    order = sorted(range(len(rules)), key=lambda i: int(np.maximum(net[i], 0).sum()))
    for i in order:
        if np.all((total + net[i])[closed] <= 0):
            total = total + net[i]
            keep[i] = False
    kept = [r for r, k in zip(rules, keep) if k]
    assert np.array_equal(charges(kept) <= 0, closed) or np.all((charges(kept) <= 0)[closed])
    nums = R.write_rules(a.basis, [(e, f"V19 Regel {i + 1}") for i, e in enumerate(kept)],
                         work / "rules")
    (work / "rules.json").write_text(json.dumps(
        [dict(number=n, entries=e, text=R.describe(e)) for n, e in zip(nums, kept)], indent=1))
    outs = len(B.make_outlets(opened[0]["degree"], B.read_rules(work / "rules")))
    print(f"{len(rules)} Regeln, {len(kept)} behalten, {int(closed.sum())} von {len(opened)} "
          f"Regionen geschlossen, {outs} Outlets bei Grad {opened[0]['degree']}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kuerzen")
    k.add_argument("name")
    k.add_argument("gemeinsam")
    k.add_argument("offen")
    k.add_argument("--basis", default=str(G.BASE))
    m = sub.add_parser("mischen")
    m.add_argument("name")
    m.add_argument("teile", nargs="+")
    m.add_argument("--basis-regeln", dest="basis_regeln")
    b = sub.add_parser("bauen")
    b.add_argument("offen")
    b.add_argument("name")
    b.add_argument("--senke", type=int, required=True)
    b.add_argument("--stufe", default="A")
    b.add_argument("--basis")
    b.add_argument("--plus", action="store_true")
    b.add_argument("--muster", nargs="*")
    c = sub.add_parser("pruefen")
    c.add_argument("name")
    c.add_argument("grade", nargs="*", type=int)
    c.add_argument("--cap", type=int, default=400)
    c.add_argument("--kmax", type=int, default=15)
    c.add_argument("--zwoelf", action="store_true")
    c.add_argument("--workers", type=int, default=8)
    c.add_argument("--tag", help="Name für die Ergebnisdateien, wenn er vom Namen der Regeln abweicht")
    a = ap.parse_args()
    if a.cmd == "bauen":
        build(a)
    elif a.cmd == "mischen":
        merge(a)
    elif a.cmd == "kuerzen":
        prune(a)
    else:
        check(a)


if __name__ == "__main__":
    main()
