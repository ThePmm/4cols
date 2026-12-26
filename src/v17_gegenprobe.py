"""V17, Gegenproben für das getrennte Prüfskript `v17_check.py`.

1. Veröffentlichte Skripte: Das Prüfskript muss jede Zeile der Beweisskripte
   von Steinberger für die Grade 5 bis 11 bestätigen. Das Referenzprogramm
   bestätigt sie ebenfalls.
2. Veränderte Skripte: Ein eigenes Skript aus M3 wird an einer zufälligen
   Stelle verändert. Das Prüfskript und das Referenzprogramm müssen jedes
   veränderte Skript gleich beurteilen. Arten der Veränderung:
     h  ein Glied eines Hubcap erhält eine um 1 kleinere Schranke
     c  eine Bedingung erhält eine andere Schwelle
     s  eine S-Zeile erhält eine andere Drehung
     r  eine H-Zeile wird durch R ersetzt
   Die Hubcap-Schranken der eigenen Skripte sind die kleinsten, die CheckBound
   bestätigt, solange der Axle nicht reduzierbar ist. Eine Veränderung der
   Art h muss deshalb abgelehnt werden.

3. Eigene Skripte: Das Prüfskript prüft die Skripte aus M3 und M4 erneut.

Aufruf:  python3 v17_gegenprobe.py [veroeffentlicht] [mutanten] [eigene]
"""
from __future__ import annotations

import json
import random
import re
import sys
import tempfile
import time
from pathlib import Path

from discharge import v17_base as B
from discharge import v17_ref
import v17_check as K

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "v17_gegenprobe.json"


def published():
    res = {}
    for d in range(5, 12):
        path = B.DATA / f"steinberger_p{d}_2822"
        t0 = time.time()
        ok, _, _ = v17_ref.run(path)
        t_ref = time.time() - t0
        t0 = time.time()
        chk = K.check_script(path, jobs=8)
        res[d] = dict(reference=ok, check=chk["confirmed"], dispositions=chk["dispositions"],
                      R=chk["R"], H=chk["H"], S=chk["S"], members=chk["members"],
                      failed=len(chk["failed"]), checkbound_nodes=chk["checkbound_nodes"],
                      seconds_reference=round(t_ref, 1), seconds_check=round(time.time() - t0, 1))
        print(d, res[d], flush=True)
    return res


def mutate(lines, kind, rng, d):
    """Liefert die veränderten Zeilen oder None, wenn die Art nicht passt."""
    idx = [i for i, ln in enumerate(lines) if len(ln.split()) > 1
           and ln.split()[1] == {"h": "H", "c": "C", "s": "S", "r": "H"}[kind]]
    if not idx:
        return None
    i = rng.choice(idx)
    tok = lines[i].split()
    indent = lines[i][:len(lines[i]) - len(lines[i].lstrip())]
    out = list(lines)
    if kind == "h":
        mem = re.findall(r"\((\d+),(\d+),(-?\d+)\)", lines[i])
        j = rng.randrange(len(mem))
        mem[j] = (mem[j][0], mem[j][1], str(int(mem[j][2]) - 1))
        out[i] = f"{indent}{tok[0]} H  " + " ".join(f"({x},{y},{v})" for x, y, v in mem)
    elif kind == "c":
        m = int(tok[3])
        m2 = rng.choice([x for x in (-8, -7, -6, -5, 6, 7, 8, 9) if x != m])
        out[i] = f"{indent}{tok[0]} C {tok[2]} {m2}"
    elif kind == "s":
        k = (int(tok[2]) + rng.randrange(1, d)) % d
        out[i] = f"{indent}{tok[0]} S {k} {tok[3]} {tok[4]} {tok[5]}"
    else:
        out[i] = f"{indent}{tok[0]} R"
    return out


def mutants(d=6, count=120, seed=17):
    base = ROOT / "results" / "v17_work" / "m3" / f"present{d}"
    lines = base.read_text().split("\n")
    rng = random.Random(seed)
    stat = dict(degree=d, total=0, agree=0, both_reject=0, both_accept=0, disagree=[],
                by_kind={})
    with tempfile.TemporaryDirectory(dir=ROOT / "results" / "v17_work") as tmp:
        for n in range(count):
            kind = "hcsr"[n % 4]
            mut = mutate(lines, kind, rng, d)
            if mut is None:
                continue
            path = Path(tmp) / f"mut{n}"
            path.write_text("\n".join(mut))
            ref_ok, _, _ = v17_ref.run(path)
            chk = K.check_script(path)["confirmed"]
            stat["total"] += 1
            k = stat["by_kind"].setdefault(kind, dict(total=0, rejected_by_both=0,
                                                      accepted_by_both=0))
            k["total"] += 1
            if ref_ok == chk:
                stat["agree"] += 1
                stat["both_accept" if chk else "both_reject"] += 1
                k["accepted_by_both" if chk else "rejected_by_both"] += 1
            else:
                stat["disagree"].append(dict(kind=kind, reference=ref_ok, check=chk, n=n))
    print(stat, flush=True)
    return stat


def own_scripts():
    """Prüft die Skripte aus M3 (gegen U_2822) und aus M4 (gegen U') noch
    einmal mit dem Prüfskript in seiner jetzigen Fassung."""
    work = ROOT / "results" / "v17_work"
    res = {}
    for tag, folder, confs in (("m3", work / "m3", K.DEF_CONFS),
                               ("m4", work / "m4" / "r2", work / "m4" / "U_prime.conf")):
        for d in range(5, 12):
            t0 = time.time()
            chk = K.check_script(folder / f"present{d}", K.DEF_RULES, confs, jobs=8)
            res[f"{tag}_{d}"] = dict(confirmed=chk["confirmed"], dispositions=chk["dispositions"],
                                     R=chk["R"], H=chk["H"], S=chk["S"], failed=len(chk["failed"]),
                                     seconds=round(time.time() - t0, 1))
            print(tag, d, res[f"{tag}_{d}"], flush=True)
    return res


def main():
    want = set(sys.argv[1:]) or {"veroeffentlicht", "mutanten"}
    res = json.loads(OUT.read_text()) if OUT.exists() else {}
    if "veroeffentlicht" in want:
        res["veroeffentlicht"] = published()
        OUT.write_text(json.dumps(res, indent=1))
    if "eigene" in want:
        res["eigene"] = own_scripts()
        OUT.write_text(json.dumps(res, indent=1))
    if "mutanten" in want:
        res["mutanten"] = [mutants(6, 120, 17), mutants(5, 80, 18)]
        OUT.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
