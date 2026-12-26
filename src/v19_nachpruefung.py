"""V19: Unabhängige Nachprüfung von R und U'' mit den veröffentlichten Programmen.

Das Skript verwendet den gemeinsamen Datenindex und keinen Suchcode.
Es übersetzt die beiden lokal bereitgestellten Programme und ruft sie direkt auf:

- discharge.c prüft die acht Skripte (Grad 5 bis 12) gegen die Regeldatei R
  und die Teilliste des Grades.
- reduce.c prüft jede Konfiguration aus U'' auf D-Reduzierbarkeit.

Für reduce.c wird die V18-Fassung mit erweiterten Feldern lokal erzeugt.
Die Ausgabetabelle des Originals endet vor Ring 15 (siehe notes/v19.md).

Speicher: discharge.c 15 MB, reduce.c unter 50 MB je Prozess, höchstens 8 Prozesse.

Aufruf:
    python3 v19_nachpruefung.py
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile
import time

import v18_reduce as R18
from gradlisten import reference_lists

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, "discharge", "data")
FINAL = os.path.join(ROOT, "results", "v19_work", "s5", "final")
RULES = os.path.join(HERE, "discharge", "v19_regeln_ring15")
KOPF = os.path.join(ROOT, "results", "v19_work", "s5_kopf.conf")
CC = ["clang", "-std=gnu89", "-O2", "-w"]


def check_discharge(work):
    exe = os.path.join(work, "discharge")
    subprocess.run(CC + ["-o", exe, os.path.join(DATA, "steinberger_discharge.c")], check=True)
    out = {}
    subsets = reference_lists()
    for d in range(5, 13):
        # Eigenes Verzeichnis je Grad, weil das Programm outlet.et in das aktuelle Verzeichnis schreibt.
        sub = os.path.join(work, f"d{d}")
        os.makedirs(sub)
        shutil.copyfile(os.path.join(FINAL, "r2", f"present{d}"), os.path.join(sub, "present"))
        with open(os.path.join(sub, "conf"), "w") as f:
            f.write(subsets[d])
        shutil.copyfile(RULES, os.path.join(sub, "rules"))
        t0 = time.time()
        p = subprocess.run([exe, "present", "conf", "rules", "0", "0"], cwd=sub, capture_output=True, text=True)
        lines = sum(1 for _ in open(os.path.join(sub, "present")))
        out[str(d)] = {"exit": p.returncode, "verified": "present verified." in p.stdout, "lines": lines,
                       "seconds": round(time.time() - t0, 1), "last_output": p.stdout.strip().split("\n")[-1][:120]}
        print(f"discharge.c, Grad {d}: {out[str(d)]}", flush=True)
    return out


def check_reduce(work, workers=4):
    exe = R18.build(work)
    blocks = R18.blocks_of(KOPF)
    headers = [[int(x) for x in b.split("\n")[1].split()[:4]] for b in blocks]
    order = sorted(range(len(blocks)), key=lambda i: -headers[i][1])
    n_chunks = 6 * workers
    chunks = [[] for _ in range(n_chunks)]
    index = [[] for _ in range(n_chunks)]
    for pos, i in enumerate(order):
        chunks[pos % n_chunks].append(blocks[i])
        index[pos % n_chunks].append(i)
    results = [None] * len(blocks)
    failures = []
    t0 = time.time()
    with R18.ThreadPool(workers) as pool:
        jobs = [(exe, work, c, chunks[c]) for c in range(n_chunks) if chunks[c]]
        for idx, code, stdout, _ in pool.imap_unordered(R18.run_chunk, jobs):
            res = R18.parse(stdout)
            if code != 0 or len(res) != len(chunks[idx]):
                failures.append({"chunk": idx, "exit": code, "parsed": len(res), "expected": len(chunks[idx])})
            for i, r in zip(index[idx], res):
                results[i] = r
    done = [r for r in results if r is not None]
    out = {"program": "reduce.c mit V18-Feldgrössen und -funsigned-char", "sha256": R18.PATCH_SHA,
           "configurations": len(blocks), "processed": len(done), "workers": workers,
           "d_reducible": sum(r["d_reducible"] for r in done),
           "ring_equal": sum(r is not None and r["ring"] == h[1] for r, h in zip(results, headers)),
           "extension_count_equal": sum(r is not None and r["extend"] == h[2] for r, h in zip(results, headers)),
           "max_ring": max((r["ring"] for r in done), default=0), "failures": failures,
           "seconds": round(time.time() - t0, 1)}
    print("reduce.c:", out, flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=4)
    parser.add_argument("--protokoll", default=os.path.join(ROOT, "results", "v19_gegenprobe.json"))
    args = parser.parse_args()
    for path in [RULES, R18.SRC, os.path.join(DATA, "steinberger_discharge.c")]:
        if not os.path.isfile(path):
            parser.exit(1, f"Es fehlt {os.path.basename(path)}. Siehe src/discharge/data/QUELLEN.md.\n")
    out = {}
    with tempfile.TemporaryDirectory() as work:
        out["discharge"] = check_discharge(work)
        out["reduce"] = check_reduce(work, args.jobs)
    reduction = out["reduce"]
    if (not all(r["exit"] == 0 and r["verified"] for r in out["discharge"].values())
            or reduction["failures"]
            or any(reduction[key] != 6929 for key in
                   ("configurations", "processed", "d_reducible", "ring_equal", "extension_count_equal"))):
        raise SystemExit("V19 ist unvollständig oder widersprüchlich.")
    with open(args.protokoll, "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
        f.write("\n")


if __name__ == "__main__":
    main()
