"""V20: Probe einer Regeldatei an echten Triangulierungen.

Das Skript ruft v19_m1.py mit dem Rechenkern und den Pfaden von V20 auf.
Geprüft wird wie dort: Outlets gegen die Outlet-Datei des Referenzprogramms
für die Grade 5 bis 12, Summe der Endladungen 120, Endladung aus dem Cartwheel
gleich der globalen Rechnung. Hat ein Grad mehr als 500 Outlets, liest die
Kopie von discharge.c mit MAXOUTLETS 2000 die Regeln (Option --kopie, siehe
v20_final.py).

Aufruf:  python3 v20_m1.py REGELN NAME [Anzahl je Grösse] [LISTE] [--kopie]
Ergebnis: results/v20_<NAME>_m1.json
"""
import shutil
import subprocess
import sys
from pathlib import Path

import v20_loop as L20   # grösserer Rechenkern und Pfade von V20
from discharge import v17_base as B
from discharge import v17_ref
import v19_m1 as M1

KOPIE = "--kopie" in sys.argv
if KOPIE:
    sys.argv.remove("--kopie")


def kopie():
    work = L20.WORK / "ref"
    work.mkdir(parents=True, exist_ok=True)
    src, exe = work / "discharge_maxoutlets.c", work / "discharge_maxoutlets"
    text = (B.DATA / "steinberger_discharge.c").read_text().replace(
        "#define MAXOUTLETS 500", "#define MAXOUTLETS 2000")
    if not src.exists() or src.read_text() != text:
        src.write_text(text)
    if not exe.exists() or exe.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", str(exe), str(src)], check=True)
    return exe


def main():
    name = sys.argv[2]
    v17_ref.WORK = L20.WORK / "ref"
    if KOPIE:
        v17_ref.binary = kopie
    # v19_m1 schreibt nach ROOT/results/v19_<NAME>_m1.json. Das Ergebnis
    # entsteht deshalb in einem Arbeitsordner und wird danach umbenannt.
    tmp = L20.WORK / "m1tmp"
    (tmp / "results").mkdir(parents=True, exist_ok=True)
    M1.ROOT = tmp
    M1.main()
    out = L20.ROOT / "results" / f"v20_{name}_m1.json"
    shutil.move(str(tmp / "results" / f"v19_{name}_m1.json"), str(out))
    print("geschrieben:", out)


if __name__ == "__main__":
    main()
