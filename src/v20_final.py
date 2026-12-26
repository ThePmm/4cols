"""V20: Schlusslauf für eine Regeldatei mit Ringschranke 14.

Das Skript benutzt den Ablauf aus v19_final.py (Runde 2, Einzelprüfung,
Fenster für Grad 12, Negativproben) mit den Pfaden von V20:

- Regeln: results/v20_work/<NAME>/rules
- Liste: alle D-reduzierbaren Konfigurationen aus
  results/v20_work/discovered_14.jsonl
- Ergebnisse: results/v20_<NAME>_final.json, results/v20_<NAME>_uprime.json,
  Arbeitsdateien unter results/v20_work/<NAME>/final
- Das Referenzprogramm wird unter results/v20_work/ref übersetzt.

Aufruf (wie v19_final.py):
    python3 v20_final.py NAME runde2 [Grade] [--kopie]
    python3 v20_final.py NAME pruefen fastred
    python3 v20_final.py NAME pruefen naive VON BIS [N]
    python3 v20_final.py NAME fenster
    python3 v20_final.py NAME negativ NUMMER ... [--kopie]
    python3 v20_final.py NAME kopie_test

Mit --kopie prüft eine Kopie von discharge.c, in der nur die Konstante
MAXOUTLETS von 500 auf 2000 gesetzt ist. Sie ist nötig, wenn ein Grad mehr
als 500 Outlets hat. `kopie_test` legt beiden Programmen die acht Skripte aus
V19 vor und vergleicht Ergebnis und Ausgabe.
"""
import json
import subprocess
import sys
from pathlib import Path

import v20_loop as L20   # setzt v19_loop.WORK auf results/v20_work

if not any(a.startswith("--kmax=") for a in sys.argv):
    sys.argv.append("--kmax=14")
KOPIE = "--kopie" in sys.argv
if KOPIE:
    sys.argv.remove("--kopie")

import v19_final as F   # noqa: E402  (liest NAME und KMAX aus sys.argv)
from discharge import v17_base as B   # noqa: E402
from discharge import v17_ref   # noqa: E402

M = F.M
NAME = F.NAME
M.OUT = L20.ROOT / "results" / f"v20_{NAME}_final.json"
M.UPRIME = L20.ROOT / "results" / f"v20_{NAME}_uprime.json"
v17_ref.WORK = L20.WORK / "ref"


def kopie():
    """Kopie des Referenzprogramms mit MAXOUTLETS 2000. Sonst unverändert."""
    work = L20.WORK / "ref"
    work.mkdir(parents=True, exist_ok=True)
    src, exe = work / "discharge_maxoutlets.c", work / "discharge_maxoutlets"
    text = (B.DATA / "steinberger_discharge.c").read_text()
    old = "#define MAXOUTLETS 500"
    if text.count(old) != 1:
        raise RuntimeError("MAXOUTLETS nicht genau einmal gefunden")
    text = text.replace(old, "#define MAXOUTLETS 2000")
    if not src.exists() or src.read_text() != text:
        src.write_text(text)
    if not exe.exists() or exe.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", str(exe), str(src)], check=True)
    return exe


ORIGINAL = v17_ref.binary
if KOPIE:
    v17_ref.binary = kopie


def kopie_test():
    """Vergleicht Original und Kopie an den acht Skripten aus V19 (Regeln R,
    Teillisten je Grad). Verglichen werden das Ergebnis, die Ausgabe und die
    Outlet-Datei."""
    v19 = L20.ROOT / "results" / "v19_work" / "s5"
    rules = L20.ROOT / "src" / "discharge" / "v19_regeln_ring15"
    out = {}
    for d in range(5, 13):
        script = v19 / "final" / "r2" / f"present{d}"
        confs = v19 / "final" / f"U_prime_{d}.conf"
        res = []
        for exe in (ORIGINAL, kopie):
            v17_ref.binary = exe
            res.append(v17_ref.run(script, confs, rules))
        out[d] = dict(original=res[0][0], kopie=res[1][0], ausgabe_gleich=res[0][1] == res[1][1],
                      outlets_gleich=res[0][2] == res[1][2])
        print(d, out[d], flush=True)
    v17_ref.binary = kopie if KOPIE else ORIGINAL
    r = M.load_result()
    r["kopie_test"] = dict(grade=out, bestanden=all(v["original"] and v["kopie"] and v["ausgabe_gleich"]
                                                    and v["outlets_gleich"] for v in out.values()),
                           diff="nur '#define MAXOUTLETS 500' -> 2000")
    M.save_result(r)
    print("bestanden:", r["kopie_test"]["bestanden"])


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "kopie_test":
        M.WORK.mkdir(parents=True, exist_ok=True)
        kopie_test()
    else:
        if len(sys.argv) > 2 and sys.argv[2] == "runde2":
            r0 = M.load_result() if M.OUT.exists() else {}
            r0["referenz"] = "Kopie mit MAXOUTLETS 2000" if KOPIE else "discharge.c unverändert"
            M.WORK.mkdir(parents=True, exist_ok=True)
            M.save_result(r0)
        F.main()
