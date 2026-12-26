"""V19: Liste mit der Kopie von reduce.c aus V18 prüfen.

Das Skript ruft die beiden Skripte aus V18 auf: v18_kopfwerte.py trägt in die
Kopfzeilen die Zahl der fortsetzbaren Ringfärbungen ein (berechnet mit
fastred), v18_reduce.py lässt die Kopie von reduce.c (Feldgrössen erweitert,
siehe notes/v18.md) auf der Liste laufen. Das Ergebnis wird unter dem Präfix
v19 abgelegt.

Aufruf:  python3 v19_reduce.py LISTE.conf NAME
Ergebnis: results/v19_<NAME>_reduce.json, Liste mit Kopfwerten in
results/v19_work/<NAME>_kopf.conf
"""
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main():
    src, name = sys.argv[1], sys.argv[2]
    kopf = ROOT / "results" / "v19_work" / f"{name}_kopf.conf"
    subprocess.run([sys.executable, "v18_kopfwerte.py", src, str(kopf)], check=True)
    tmp = f"v19tmp_{name}"
    subprocess.run([sys.executable, "v18_reduce.py", str(kopf), tmp, "8"], check=True)
    out = ROOT / "results" / f"v18_reduce_{tmp}.json"
    dst = ROOT / "results" / f"v19_{name}_reduce.json"
    out.rename(dst)
    res = json.loads(dst.read_text())
    print({k: v for k, v in res.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
