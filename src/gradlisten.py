"""Geordnete V19-Teillisten aus einer gemeinsamen Liste und ihren Nummern."""
import json
from pathlib import Path

WORK = Path(__file__).resolve().parents[1] / "results/v19_work"
LIST = WORK / "s5_kopf.conf"
INDEX = WORK / "gradlisten.json"


def groups(numbers, path=INDEX):
    """Die Reihenfolge bestimmt die Nummern in den lokalen Fallprüfungen."""
    data = {int(d): ids for d, ids in json.loads(path.read_text()).items()}
    if set(data) != set(range(5, 13)):
        raise ValueError("Erwarte die Nabengrade 5 bis 12")
    for degree, ids in data.items():
        if not ids or ids != sorted(set(ids)) or any(type(i) is not int for i in ids):
            raise ValueError(f"Ungültige Teilliste für Grad {degree}")
    if set().union(*data.values()) != set(numbers):
        raise ValueError("Gradlisten und Konfigurationen stimmen nicht überein")
    return data


def reference_lists(path=LIST):
    """Das alte discharge.c erwartet lokale Nummern und leere Zählfelder."""
    bodies = {}
    for block in path.read_text().strip("\n").split("\n\n"):
        number, header, rest = block.split("\n", 2)
        n, k, _, _ = header.split()
        if int(number) != len(bodies) + 1:
            raise ValueError(f"Unerwartete Nummer {number}")
        # Die alten Teilmengen enden auch nach der letzten Koordinate mit
        # einem Leerzeichen. In der Gesamtliste fehlt es beim letzten Kern.
        bodies[int(number)] = f"{n} {k} 0 0\n{rest.rstrip(' ')} "
    return {d: "".join(f"{j}\n{bodies[i]}\n\n" for j, i in enumerate(ids, 1))
            for d, ids in groups(bodies).items()}
