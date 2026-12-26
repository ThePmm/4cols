"""Setzt die Regeldatei aus Steinbergers L_42 und den 93 Ergänzungen zusammen.

    python3 vorbereiten.py /pfad/zu/L_42
    python3 vorbereiten.py /pfad/zu/0905.0043.tar.gz
    python3 vorbereiten.py --download

Ohne Option wird nur nach einer lokalen Kopie gesucht. Zusätzlich zur
Einzeldatei wird das Quellarchiv mit dem Eintrag anc/L_42 akzeptiert.
"""
import argparse
import hashlib
import io
from pathlib import Path
import tarfile
from urllib.request import urlopen

from lokal import HERE, PROJECT, RULES


URL = "https://arxiv.org/src/0905.0043v3/anc/L_42"
PAPER = "https://arxiv.org/abs/0905.0043v3"
BASE_SHA = "a66cb6274385dcd3867365e1ec5db39ca0dbb0063e996f2d2c8595dd2b0293e2"
RULES_SHA = "aebef6b91ad05c6215e385b770838e98c604a99297ad1285fedb001e464d52dc"
MARKER = b"{{STEINBERGER_L_42}}\n"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def base_rules(data):
    """Liest nur die Regeldatei aus dem Archiv und entpackt nichts auf die Platte."""
    if len(data) > 64 * 1024 or tarfile.is_tarfile(io.BytesIO(data)):
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as archive:
            item = next((t for t in archive if t.name in ("anc/L_42", "./anc/L_42")), None)
            if item is None or not item.isfile() or item.size > 64 * 1024:
                raise ValueError("Im Archiv fehlt die Datei anc/L_42.")
            data = archive.extractfile(item).read()
    data = data.replace(b"\r\n", b"\n")
    if digest(data) != BASE_SHA:
        raise ValueError(f"Die Prüfsumme von L_42 weicht ab. Quelle: {PAPER}")
    return data


def check_rules(path=RULES):
    if digest(path.read_bytes().replace(b"\r\n", b"\n")) != RULES_SHA:
        raise ValueError(f"{path} weicht vom Prüfstand ab. Datei bleibt unverändert.")


def combine(data, template):
    template = template.replace(b"\r\n", b"\n")
    if template.count(MARKER) != 1:
        raise ValueError("Die Vorlage regeln-v19.txt ist unvollständig.")
    result = template.replace(MARKER, base_rules(data))
    if digest(result) != RULES_SHA:
        raise ValueError("Die Prüfsumme der zusammengesetzten Regeln weicht ab.")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("datei", type=Path, nargs="?", help="L_42 oder arXiv-Quellarchiv")
    source.add_argument("--download", action="store_true", help="L_42 einmalig von arXiv holen")
    args = parser.parse_args()
    try:
        if RULES.exists():
            check_rules()
            print("Die vorhandene Regeldatei stimmt mit dem Prüfstand überein.")
            return
        if args.download:
            with urlopen(URL, timeout=30) as response:
                raw = response.read(65537)
            if len(raw) > 65536:
                raise ValueError("Der Download ist keine einzelne Regeldatei.")
        else:
            path = args.datei or PROJECT / "src/discharge/data/steinberger_L_42"
            if not path.is_file():
                raise ValueError("Bitte den Pfad zu L_42 angeben oder --download verwenden.")
            raw = path.read_bytes()
        result = combine(raw, (HERE / "regeln-v19.txt").read_bytes())
        with RULES.open("xb") as f:
            f.write(result)
    except (OSError, ValueError, tarfile.TarError) as error:
        parser.exit(1, f"{error}\nL_42 steht unter „Ancillary files“ bei {PAPER}.\n")
    print("Regeldatei erstellt. Beide SHA-256-Prüfsummen stimmen.")


if __name__ == "__main__":
    main()
