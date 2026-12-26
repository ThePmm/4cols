"""V17, Negativproben: der Prüfer mit unvollständiger Liste oder fehlender Regel.

Je Probe wird eine Regel oder ein Teil der Konfigurationen entfernt. Danach
läuft die Suche aus `v17_prove.py` für die Grade 5 bis 11, bis ein Grad nicht
schliesst. Zwei Ausgänge sind zulässig:

- Die Suche meldet einen offenen Fall. Hat der Fall keinen freien Schnitt
  mehr, sind alle Grade im Axle bestimmt. Das Skript prüft dann mit den
  Funktionen des getrennten Prüfskripts, dass die Endladung der Nabe positiv
  ist und dass im Skelett keine Konfiguration der gekürzten Liste erscheint.
- Die Suche schliesst alle Grade. Dann müssen das Referenzprogramm und das
  Prüfskript die Skripte gegen die gekürzten Dateien bestätigen. Die
  entfernten Teile waren in diesem Fall für die Fallunterscheidung entbehrlich.

Unzulässig wäre ein geschlossener Grad, dessen Skript eine der beiden
Prüfungen nicht besteht.

Aufruf:  python3 v17_negativ.py [Name der Probe ...]
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

from discharge import v17_base as B
from discharge import v17_ref
import v17_check as K
import v17_prove as P

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v17_work" / "neg"
DEGREES = (5, 6, 7, 8, 9, 10, 11)


def rules_without(numbers, path):
    """Schreibt die Regeldatei ohne die Blöcke mit den genannten Nummern. Ein
    Block ist eine Regel samt ihrer gespiegelten Fassung."""
    rows = Path(v17_ref.RULES).read_text().split("\n")
    out = []
    i = 0
    skip = False
    while i < len(rows):
        s = rows[i].strip()
        if not s or s[0] in "#\\":
            out.append(rows[i])
            i += 1
            continue
        tok = s.split()
        if tok[1].startswith("i"):
            if not skip:
                out.append(rows[i])
            i += 1
            continue
        skip = int(tok[0]) in numbers
        if not skip:
            out.extend(rows[i:i + 2])
        i += 2
    Path(path).write_text("\n".join(out))


def confs_without(drop, path):
    confs = B.read_confs(v17_ref.CONFS)
    keep = [c for i, c in enumerate(confs) if i not in drop]
    B.write_confs(path, keep)
    return len(keep)


def cases():
    rng = random.Random(20261224)
    n = len(B.read_confs(v17_ref.CONFS))
    rule_blocks = [r[0] for r in B.read_rules(v17_ref.RULES) if not r[1]]
    yield "regel_1", dict(rules={rule_blocks[0]})
    for k in rng.sample(rule_blocks[1:], 3):
        yield f"regel_nr{k}", dict(rules={k})
    yield "konf_erste", dict(confs={0})
    for share, label in ((0.5, "50"), (0.1, "10"), (0.01, "1")):
        yield f"konf_{label}prozent", dict(confs=set(rng.sample(range(n), round(share * n))))
    for k in rng.sample(range(n), 3):
        yield f"konf_einzeln_{k + 1}", dict(confs={k})


def verify_open(d, rep, rules_path, confs_path):
    """Unabhängige Prüfung eines offenen Falls ohne freien Schnitt."""
    low, upp = rep["low"], rep["upp"]
    out = dict(determined=False)
    for p in range(1, 5 * d + 1):
        if p > 2 * d:
            j, i = (p - 1) // d, (p - 1) % d + 1
            if low[i] != upp[i] or low[i] < j + 4:
                continue
        if low[p] != upp[p] and low[p] < 9:
            return out
    out["determined"] = True
    rules = K.load_rules(rules_path)
    confs = K.load_confs(confs_path)
    outl = K.Outlets(d, rules)
    tab = outl.table(list(range(1, d + 1)))
    bounds = K.Bounds(d, rules, None)
    enforced, permitted = bounds.status(np.array(low), np.array(upp), tab)
    out["outlets_decided"] = bool(np.all(enforced == permitted))
    out["charge"] = int(10 * (6 - d) + tab[3][enforced].sum())
    out["config_found"] = K.Reducer(d, confs).reducible(low, upp)
    out["genuine"] = bool(out["outlets_decided"] and out["charge"] > 0 and not out["config_found"])
    return out


def run_case(name, spec):
    work = WORK / name
    work.mkdir(parents=True, exist_ok=True)
    rules, confs = str(v17_ref.RULES), str(v17_ref.CONFS)
    res = dict(name=name)
    if "rules" in spec:
        rules = str(work / "rules")
        rules_without(spec["rules"], rules)
        res["removed_rule_numbers"] = sorted(spec["rules"])
    if "confs" in spec:
        confs = str(work / "confs")
        res["configurations_left"] = confs_without(spec["confs"], confs)
        res["removed_configurations"] = len(spec["confs"])
    t0 = time.time()
    res["degrees"] = {}
    res["outcome"] = "alle Grade geschlossen"
    for d in DEGREES:
        r = P.prove_degree(d, work, rules, confs, workers=8, check=True,
                           log=lambda s: print(f"[{name}] {s}", flush=True))
        entry = dict(closed=r["closed"])
        if r["closed"]:
            entry["lines"] = r.get("lines")
            entry["reference"] = r.get("reference", {}).get("verified")
            entry["check"] = r.get("check", {}).get("confirmed")
            if not (entry["reference"] and entry["check"]):
                res["outcome"] = "FEHLER: geschlossen, aber nicht bestätigt"
                res["degrees"][d] = entry
                break
        else:
            rep = r["open"][0]
            entry["open"] = {k: rep[k] for k in ("reason", "axle", "forced_charge", "upper_bound")}
            entry["verify"] = verify_open(d, rep, rules, confs)
            res["outcome"] = f"offen bei Grad {d}"
            res["degrees"][d] = entry
            break
        res["degrees"][d] = entry
    res["seconds"] = round(time.time() - t0, 1)
    return res


def main():
    want = set(sys.argv[1:])
    out = ROOT / "results" / "v17_negativ.json"
    allres = json.loads(out.read_text()) if out.exists() else {}
    for name, spec in cases():
        if want and name not in want:
            continue
        r = run_case(name, spec)
        allres[name] = r
        out.write_text(json.dumps(allres, indent=1))
        print(json.dumps({k: v for k, v in r.items() if k != "degrees"}), flush=True)
        last = r["degrees"][max(r["degrees"])]
        if "verify" in last:
            print("   ", last["open"]["reason"], last["verify"], flush=True)


if __name__ == "__main__":
    main()
