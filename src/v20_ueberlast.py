"""V20: Warum scheitern Regeln, die einzeln bestehen, im Verbund?

Für Regeln, die die Folgeprüfung (v20_stage.py folge) verworfen hat, läuft
die Probe auf der Seite der Senke mit dem Stand s7 und der Regel selbst. In
jedem offenen Fall der Senke wird gezählt, wie viele neue Regeln der Nabe
Ladung zuführen und wie viele ihr Ladung nehmen.

Aufruf:  python3 v20_ueberlast.py [Anzahl]
Ergebnis: results/v20_ueberlast.json
"""
import collections
import json
import sys

from discharge import v19_core  # noqa: F401
import v20_loop as L20
from discharge import v17_base as B
from discharge import v19_rules as R
import v19_chain as CH
import v19_stage as ST

WORK = L20.WORK


def forced_new(d, o, outs, first_new):
    """Zahl der neuen Outlets, die in der Ergänzung des offenen Falls o
    erzwungen sind, getrennt nach Richtung."""
    low, upp = o["low_plus"], o["upp"]
    cnt = collections.Counter()
    for t in outs:
        if abs(t.number) < first_new:
            continue
        for x in range(d):
            ok = True
            for p, lo, up in zip(t.pos, t.low, t.upp):
                layer, j = divmod(int(p) - 1, d)
                q = layer * d + (j + x) % d + 1
                if not (low[q] >= lo and upp[q] <= up):
                    ok = False
                    break
            if ok:
                cnt["zu" if t.value > 0 else "ab"] += 1
    return cnt


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    kept = [[tuple(e) for e in x["entries"]] for x in json.load(open(WORK / "s7" / "rules.json"))]
    keys = {ST.mirror_key(e) for e in kept}
    rejected, seen = [], set(keys)
    for line in open(WORK / "k6_shared.jsonl"):
        if line.strip():
            ent = [tuple(e) for e in json.loads(line)]
            k = ST.mirror_key(ent)
            if k not in seen:
                seen.add(k)
                rejected.append(ent)
    step = max(1, len(rejected) // n)
    sample = [e for e in rejected[::step] if e[1][1] == 7][:n]
    ev = CH.Evaluator(14)
    tmp = WORK / "ueberlast.rules"
    first_new = R.last_number(WORK / "s0" / "rules") + 1
    rows = []
    hist = collections.Counter()
    for ent in sample:
        R.write_rules(WORK / "s0" / "rules", [(e, "x") for e in kept + [ent]], tmp)
        ax = CH.sink_axle(ent, 7)
        opened = ev.restricted(7, ax[0], ax[1], tmp, 400, 12)
        outs = B.make_outlets(7, B.read_rules(tmp))
        row = dict(regel=R.describe(ent), ergebnis="Grenze" if opened is None else f"{len(opened)} offen", faelle=[])
        for v in opened or []:
            c = forced_new(7, v, outs, first_new)
            row["faelle"].append(dict(ladung=v["charge"], neue_regeln_zu=c["zu"], neue_regeln_ab=c["ab"]))
            hist[c["zu"]] += 1
        rows.append(row)
        print(row["regel"][:60], row["ergebnis"], [(f["ladung"], f["neue_regeln_zu"], f["neue_regeln_ab"]) for f in row["faelle"]][:8],
              flush=True)
    out = dict(verworfen=len(rejected), stichprobe=len(sample),
               offene_faelle_nach_zahl_zufuehrender_neuer_regeln={str(k): v for k, v in sorted(hist.items())}, rows=rows)
    (L20.ROOT / "results" / "v20_ueberlast.json").write_text(json.dumps(out, indent=1))
    print({k: v for k, v in out.items() if k != "rows"})


if __name__ == "__main__":
    main()
