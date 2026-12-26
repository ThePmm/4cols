"""V19: Prüfungen an der Form der neuen Regeln.

Das Referenzprogramm nimmt an, dass eine Regel ohne Eintrag «invert»
spiegelsymmetrisch ist. Es prüft das nicht. Dieses Skript prüft es für jede
neue Regel an den Outlets der Quell- und der Senkenseite. Es zählt ausserdem
die Regeln, deren Muster mit dem eigenen Spiegelbild verträglich ist. Dort
können die Regel und ihr Spiegelbild an derselben Kante zugleich greifen und
zusammen zwei Einheiten verschieben.

Aufruf:  python3 v19_regelcheck.py [REGELDATEI]
Ergebnis: results/v19_s5_regelcheck.json
"""
import json
import os
import sys
from pathlib import Path

from discharge import v17_base as B

ROOT = Path(__file__).resolve().parent.parent


def conds(t):
    return {int(p): (int(lo), int(up)) for p, lo, up in zip(t.pos, t.low, t.upp)}


def same(a, b):
    return a is not None and b is not None and conds(a) == conds(b) and a.value == b.value


def compatible(a, b):
    ca, cb = conds(a), conds(b)
    return all(max(ca[p][0], cb[p][0]) <= min(ca[p][1], cb[p][1]) for p in ca if p in cb)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "src" / "discharge" / "v19_regeln_ring15")
    rules = B.read_rules(path)
    new = [r for r in rules if r[0] > 87]
    res = dict(rules=os.path.relpath(path, ROOT), new_entries=len(new), without_invert=[], not_symmetric_without_invert=[],
               symmetric_with_invert=[], overlap_with_mirror=[], sides_missing=[])
    for i, r in enumerate(new):
        if r[1]:
            continue
        num, ent = r[0], r[2]
        has_inv = i + 1 < len(new) and bool(new[i + 1][1])
        lo, up = ent[1][1], ent[1][2]
        sink_degs = [d for d in range(7, 13) if lo <= d <= up]
        sym, overlap = True, False
        for d, as_source in [(7, True)] + [(d, False) for d in sink_degs]:
            # Vorzeichen wie in make_outlet: negative Nummer heisst, die Nabe ist die Quelle.
            n = -num if as_source else num
            a = B.make_outlet(d, n, False, ent)
            b = B.make_outlet(d, n, True, ent)
            if a is None or b is None:
                res["sides_missing"].append([num, d, as_source])
                continue
            sym = sym and same(a, b)
            overlap = overlap or compatible(a, b)
        if not has_inv:
            res["without_invert"].append(num)
            if not sym:
                res["not_symmetric_without_invert"].append(num)
        else:
            if sym:
                res["symmetric_with_invert"].append(num)
            if overlap:
                res["overlap_with_mirror"].append(num)
    res["passed"] = not res["not_symmetric_without_invert"] and not res["sides_missing"]
    (ROOT / "results" / "v19_s5_regelcheck.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


if __name__ == "__main__":
    main()
