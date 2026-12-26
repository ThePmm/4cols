"""V18: Kopfwerte für eine Konfigurationsliste berechnen.

reduce.c bricht ab, wenn die Kopfzeile einer Konfiguration nicht die richtige
Zahl fortsetzbarer Ringfärbungen nennt. Die Liste U' aus V17 trägt dort 0.
Dieses Skript berechnet die Zahl mit fastred und schreibt eine Liste mit
ausgefüllten Kopfzeilen. reduce.c prüft danach jede dieser Zahlen nach.

Speicher: 8 Prozesse, je unter 1 GB (Tabellen von fastred bis Ring 16).

Aufruf:
    python3 v18_kopfwerte.py EINGABE.conf AUSGABE.conf
"""
import multiprocessing as mp
import re
import sys
from pathlib import Path

import fastred
from fastred_test import read_conf


def work(item):
    name, ring, tris, _, _ = item
    r = fastred.check_disk(ring, tris)
    return name, r["k"], r["phi"], r["rest"], r["d_reducible"]


def main():
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    items = read_conf(src)
    fastred.prepare(*range(5, 17))
    with mp.get_context("fork").Pool(8) as pool:
        res = pool.map(work, items, chunksize=20)
    blocks = [b.strip("\n") for b in re.split(r"\n\s*\n", src.read_text().strip()) if b.strip()]
    assert len(blocks) == len(res)
    out = []
    bad = 0
    for b, (name, k, phi, rest, red) in zip(blocks, res):
        lines = b.split("\n")
        n, ring = lines[1].split()[:2]
        assert lines[0].strip() == name and int(ring) == k
        bad += not red
        lines[1] = f"{n} {ring} {phi} {rest}"
        out.append("\n".join(lines))
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("\n\n".join(out) + "\n\n")
    print(f"{len(out)} Konfigurationen, laut fastred nicht D-reduzierbar: {bad}, geschrieben nach {dst}")


if __name__ == "__main__":
    main()
