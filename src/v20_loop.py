"""V20: offene Fälle einer Regelmenge bei Ringschranke 14 sammeln.

Das Skript benutzt die Sammelsuche aus V19 (v19_loop.collect) ohne
Abbruchgrenze und schreibt nach results/v20_work. Die Prozesse teilen die
geprüften Konfigurationen über results/v20_work/discovered_<KMAX>.jsonl. Der
Startbestand ist eine Kopie der Datei aus V19.

Speicher: 8 Prozesse mit je rund 0,3 GB.

Aufruf:
    python3 v20_loop.py REGELDATEI NAME [Grade] [--kmax 14] [--cap N] [--workers 8]

Ergebnis: results/v20_work/<NAME>/offen<Grad>.json (offene Fälle je Grad) und
results/v20_<NAME>.json (Zusammenfassung).
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

import v19_loop as L
from discharge import v20_core  # noqa: F401  (Rechenkern mit Platz für 4000 Outlets je Grad)

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "results" / "v20_work"
# v19_loop.share_file legt die gemeinsame Datei unter L.WORK an. Die Kinder des
# Pools erhalten den Pfad als Argument und schreiben deshalb nicht nach v19_work.
L.WORK = WORK


def share_file(kmax):
    WORK.mkdir(parents=True, exist_ok=True)
    path = WORK / f"discovered_{kmax}.jsonl"
    if not path.exists():
        shutil.copy(ROOT / "results" / "v19_work" / f"discovered_{kmax}.jsonl", path)
    return path


def run(rules, name, degrees, kmax=14, cap=10 ** 9, workers=8, log=print):
    """Sammelt die offenen Fälle je Grad. Die Zusammenfassung wird nach jedem
    Grad geschrieben, damit ein Abbruch wenig kostet."""
    share_file(kmax)
    work = WORK / name
    work.mkdir(parents=True, exist_ok=True)
    out = ROOT / "results" / f"v20_{name}.json"
    summary = json.loads(out.read_text()) if out.exists() else dict(kmax=kmax, degrees={})
    summary["rules"] = os.path.relpath(rules, ROOT)
    opened_all = {}
    for d in degrees:
        res, opened = L.collect(d, rules, kmax, workers=workers, cap=cap, log=log)
        summary["degrees"][str(d)] = res
        opened_all[d] = opened
        log(f"[{name}] Grad {d}: {res}")
        (work / f"offen{d}.json").write_text(json.dumps(opened))
        out.write_text(json.dumps(summary, indent=1))
    return summary, opened_all


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rules")
    ap.add_argument("name")
    ap.add_argument("degrees", nargs="*", type=int)
    ap.add_argument("--kmax", type=int, default=14)
    ap.add_argument("--cap", type=int, default=10 ** 9)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    run(a.rules, a.name, a.degrees or [5, 6, 7, 8, 9, 10, 11], a.kmax, a.cap, a.workers,
        log=lambda s: print(s, flush=True))


if __name__ == "__main__":
    main()
