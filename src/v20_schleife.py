"""V20: Durchgänge aus Regelsuche, Kürzen und vollständigem Lauf.

Ein Durchgang k liest die Regeldatei und die offenen Fälle des Stands
s<k-1> aus results/v20_work, startet parallele Läufe von v20_chain.py,
wählt aus den gefundenen Regeln aus (v20_stage.py auswahl) und lässt die Sammelsuche
für die Grade 7 und 8 neu laufen (v20_stage.py pruefen). Der neue Stand
s<k> enthält die Regeldatei und die offenen Fälle. Jeder Durchgang hängt
eine Zeile an results/v20_work/schleife.jsonl an.

Speicher: höchstens 8 Prozesse mit je rund 0,4 GB.

Aufruf:
    python3 v20_schleife.py VON BIS [--minuten 15] [--prozesse 8] [--grade 7 8]
        [--stufen D] [--tiefe 0] [--knoten 100] [--manuskript]
"""
from __future__ import annotations

import argparse
import collections
import json
import subprocess
import sys
import time

import v20_loop as L20

WORK = L20.WORK


def run(cmd, log):
    with open(log, "a") as f:
        return subprocess.run([sys.executable] + cmd, stdout=f, stderr=subprocess.STDOUT).returncode


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("von", type=int)
    ap.add_argument("bis", type=int)
    ap.add_argument("--minuten", type=float, default=15)
    ap.add_argument("--prozesse", type=int, default=8)
    ap.add_argument("--grade", type=int, nargs="*", default=[7, 8])
    ap.add_argument("--stufen", nargs="*", default=["D"])
    ap.add_argument("--tiefe", type=int, default=0)
    ap.add_argument("--knoten", type=int, default=100)
    ap.add_argument("--faelle", type=int, default=0)
    ap.add_argument("--versuche", type=int, default=6)
    ap.add_argument("--budget", type=int, default=30)
    ap.add_argument("--sekunden", type=float, default=150)
    ap.add_argument("--manuskript", action="store_true")
    a = ap.parse_args()
    for k in range(a.von, a.bis + 1):
        prev, cur = WORK / f"s{k - 1}", WORK / f"s{k}"
        base = prev / "rules"
        offen = [str(prev / f"offen{d}.json") for d in a.grade if (prev / f"offen{d}.json").exists()]
        before = {d: len(json.load(open(prev / f"offen{d}.json"))) for d in a.grade
                  if (prev / f"offen{d}.json").exists()}
        if not sum(before.values()):
            print(f"Durchgang {k}: keine offenen Fälle im Stand s{k - 1}", flush=True)
            break
        shared = f"k{k}_shared.jsonl"
        (WORK / shared).touch()
        t0 = time.time()
        procs = []
        for i in range(a.prozesse):
            cmd = [sys.executable, "v20_chain.py", f"k{k}_{i}", *offen, "--basis", str(base),
                   "--gemeinsam", shared, "--teil", str(i), str(a.prozesse),
                   "--minuten", str(a.minuten), "--tiefe", str(a.tiefe), "--knoten", str(a.knoten),
                   "--budget", str(a.budget), "--sekunden", str(a.sekunden),
                   "--faelle", str(a.faelle), "--versuche", str(a.versuche), "--nur-ergaenzung", "--oeffnen",
                   "--stufen", *a.stufen]
            if a.manuskript:
                cmd.append("--manuskript")
            procs.append(subprocess.Popen(cmd, stdout=open(WORK / f"k{k}_{i}.log", "w"),
                                          stderr=subprocess.STDOUT))
        # Ein Prozess prüft die Zeit nur zwischen zwei Regionen. Nach einer
        # Nachfrist wird er beendet. Seine angenommenen Regeln stehen schon in
        # der gemeinsamen Datei.
        limit = t0 + 60 * a.minuten + a.sekunden + 120
        for p in procs:
            try:
                p.wait(timeout=max(1, limit - time.time()))
            except subprocess.TimeoutExpired:
                p.terminate()
        t_search = time.time() - t0
        stat = collections.Counter()
        for i in range(a.prozesse):
            f = WORK / f"k{k}_{i}" / "chain_summary.json"
            if f.exists():
                stat.update({key: v for key, v in json.load(open(f)).items() if isinstance(v, int)})
        log = WORK / f"s{k}.log"
        run(["v20_stage.py", "auswahl", f"s{k}", shared, *offen, "--basis", str(base)], log)
        kz = json.load(open(cur / "auswahl.json")) if (cur / "auswahl.json").exists() else {}
        t1 = time.time()
        run(["v20_stage.py", "pruefen", f"s{k}", *map(str, a.grade)], log)
        res = json.load(open(L20.ROOT / "results" / f"v20_s{k}.json"))["degrees"]
        after = {d: res[str(d)]["open_count"] for d in a.grade}
        rec = dict(durchgang=k, offen_vorher=before, offen_nachher=after, auswahl=kz, suche=dict(stat),
                   baum={d: res[str(d)].get("tree") for d in a.grade},
                   sekunden_suche=round(t_search, 1), sekunden_lauf=round(time.time() - t1, 1))
        with open(WORK / "schleife.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)
        if not sum(after.values()):
            break


if __name__ == "__main__":
    main()
