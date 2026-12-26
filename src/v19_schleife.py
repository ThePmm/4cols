"""V19: Schleife aus Regelsuche und vollständigem Lauf für den Grad 7.

Ein Durchgang k besteht aus drei Schritten:

1. Regelsuche: Sieben Prozesse von v19_chain.py suchen Regeln für die offenen
   Fälle des vorigen Durchgangs (results/v19_work/s<k-1>/offen7.json). Basis
   ist die Regeldatei des vorigen Durchgangs.
2. Kürzen: v19_stage.py kuerzen streicht entbehrliche Regeln und schreibt
   results/v19_work/s<k>/rules.
3. Lauf: v19_stage.py pruefen s<k> 7 sammelt die offenen Fälle für den Grad 7
   mit der neuen Regeldatei.

Die Schleife endet, wenn kein offener Fall bleibt oder die Zahl der
Durchgänge erreicht ist. Jeder Durchgang steht mit Zahlen in
results/v19_work/schleife.jsonl.

Speicher: sieben Prozesse mit je rund 0,4 GB, danach acht Prozesse mit je
rund 0,3 GB.

Aufruf:  python3 v19_schleife.py VON BIS [--minuten 10] [--ohne-suche]
"""
import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v19_work"


def run(cmd, log=None):
    if log is None:
        return subprocess.run([sys.executable] + cmd, capture_output=True, text=True)
    with open(log, "w") as f:
        return subprocess.run([sys.executable] + cmd, stdout=f, stderr=subprocess.STDOUT)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("von", type=int)
    ap.add_argument("bis", type=int)
    ap.add_argument("--minuten", type=float, default=10)
    ap.add_argument("--budget", type=int, default=40)
    ap.add_argument("--ohne-suche", action="store_true",
                    help="im ersten Durchgang nur kürzen und laufen (die Suche lief schon)")
    a = ap.parse_args()
    for k in range(a.von, a.bis + 1):
        prev, cur = WORK / f"s{k - 1}", WORK / f"s{k}"
        offen = prev / "offen7.json"
        n_open = len(json.load(open(offen)))
        if n_open == 0:
            break
        shared = f"k{k}_shared.jsonl"
        t0 = time.time()
        if not (a.ohne_suche and k == a.von):
            procs = []
            for i in range(7):
                cmd = [sys.executable, "v19_chain.py", str(offen), f"k{k}_{i}", "--teil", str(i), "7",
                       "--minuten", str(a.minuten), "--budget", str(a.budget),
                       "--basis", str(prev / "rules"), "--gemeinsam", shared]
                procs.append(subprocess.Popen(cmd, stdout=open(WORK / f"k{k}_{i}.log", "w"),
                                              stderr=subprocess.STDOUT))
            for p in procs:
                p.wait()
        t1 = time.time()
        if not (WORK / shared).exists():
            (WORK / shared).write_text("")
        r = run(["v19_stage.py", "kuerzen", f"s{k}", shared, str(offen), "--basis", str(prev / "rules")])
        line = r.stdout.strip().split("\n")[-1] if r.stdout.strip() else r.stderr[-300:]
        run(["v19_stage.py", "pruefen", f"s{k}", "7", "--cap", "600"], WORK / f"s{k}.log")
        shutil.copy(cur / "offen.json", cur / "offen7.json")
        res = json.load(open(ROOT / "results" / f"v19_s{k}.json"))["degrees"]["7"]
        rec = dict(durchgang=k, offen_vorher=n_open, kuerzen=line,
                   regeln_neu=len(json.load(open(cur / "rules.json"))),
                   offen_nachher=res["open_count"], abgebrochen=res["aborted"], baum=res.get("tree"),
                   sekunden_suche=round(t1 - t0, 1), sekunden_lauf=res["seconds"])
        with open(WORK / "schleife.jsonl", "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(rec, flush=True)
        if res["open_count"] == 0 and not res["aborted"]:
            break


if __name__ == "__main__":
    main()
