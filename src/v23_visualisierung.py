"""Erzeugt den Offline-Katalog aus den Belegdaten. Keine externen Pakete."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "beweis"))
from lokal import patches
from pruefen import parameters

OUTPUT = ROOT / "visualisierung/daten.js"
DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"


def catalog():
    confs = patches()
    table = parameters(confs)
    if len(confs) != 6929:
        raise ValueError("Unvollständige Kernliste")
    yield "// Erzeugt von src/v23_visualisierung.py aus s5_kopf.conf und parameter.tsv.\n"
    yield "// Je Kern: Ringlänge, fortsetzbare Typen, Fortsetzungen, Nachbarlisten.\n"
    yield "const katalog = [\n"
    for number, disk in confs.items():
        disk.inspect()
        # Ein Abschnitt je Knoten ab 0, eine Ziffer zur Basis 36 je Nachbar
        # mit höherer Nummer. Damit ist jede ungerichtete Kante einmal enthalten.
        adj = ".".join("".join(DIGITS[w-1] for w in nb if w > v)
                       for v, nb in disk.adj.items())
        row = [disk.ring, disk.extensions, table[number][-1], adj]
        yield json.dumps(row, separators=(",", ":")) + ",\n"
    yield "];\n"
    yield 'if (typeof module !== "undefined") module.exports = katalog;\n'


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Datei nur vergleichen")
    args = parser.parse_args()
    text = "".join(catalog())
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_text(encoding="utf-8") != text:
            raise SystemExit("Der Katalog weicht von den Belegdaten ab.")
        print("Alle 6929 Einträge stimmen mit den Belegdaten überein.")
    else:
        OUTPUT.write_text(text, encoding="utf-8")
        print(f"{OUTPUT.name} geschrieben, {len(text.encode('utf-8'))} Bytes.")
