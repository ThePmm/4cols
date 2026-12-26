"""V20: Nachprüfung der geschlossenen Grade für Ring bis 14 mit den veröffentlichten Programmen.

Das Skript verwendet discharge.c im Original und dieselbe lokale V18-Fassung
von reduce.c wie die heutige Gegenprobe für V19.

- discharge.c prüft die Skripte für die Grade 5, 6 und 8 bis 12 gegen die
  Regeldatei s9 und die Teilliste des Grades. Für den Grad 7 gibt es kein
  Skript, die Regeldatei hat dort mehr Outlets, als das Programm fasst.
- reduce.c prüft jede Konfiguration der Liste auf D-Reduzierbarkeit. Die
  Kopfwerte trägt vorher v18_kopfwerte.py ein.

Speicher: unter 1 GB, höchstens 8 Prozesse.

Aufruf:
    python3 v20_nachpruefung.py
"""
import json
import os
import subprocess
import sys
import tempfile

import v19_nachpruefung as N

FINAL = os.path.join(N.ROOT, "results", "v20_work", "s9", "final")
RULES = os.path.join(N.ROOT, "results", "v20_work", "s9", "rules")
KOPF = os.path.join(N.ROOT, "results", "v20_work", "s9_kopf.conf")
L42 = os.path.join(N.DATA, "steinberger_L_42")
DEGREES = (5, 6, 8, 9, 10, 11, 12)


def discharge(exe, work, tag, d, rules):
    sub = os.path.join(work, f"{tag}_{d}")
    os.makedirs(sub)
    for name, src in (("present", os.path.join(FINAL, "r2", f"present{d}")),
                      ("conf", os.path.join(FINAL, f"U_prime_{d}.conf")), ("rules", rules)):
        with open(src) as f, open(os.path.join(sub, name), "w") as g:
            g.write(f.read())
    p = subprocess.run([exe, "present", "conf", "rules", "0", "0"], cwd=sub, capture_output=True, text=True)
    lines = sum(1 for _ in open(os.path.join(sub, "present")))
    text = (p.stdout + p.stderr).strip().split("\n")[-1][:120]
    return {"exit": p.returncode, "verified": "present verified." in p.stdout, "lines": lines, "last_output": text}


def main():
    subprocess.run([sys.executable, os.path.join(N.HERE, "v18_kopfwerte.py"),
                    os.path.join(FINAL, "U_prime.conf"), KOPF], check=True)
    out = {"rules": os.path.relpath(RULES, N.ROOT), "discharge": {}}
    with tempfile.TemporaryDirectory() as work:
        exe = os.path.join(work, "discharge")
        subprocess.run(N.CC + ["-o", exe, os.path.join(N.DATA, "steinberger_discharge.c")], check=True)
        for d in DEGREES:
            out["discharge"][str(d)] = discharge(exe, work, "s9", d, RULES)
            print("Grad", d, out["discharge"][str(d)], flush=True)
        # Negativprobe: Das Skript für den Grad 8 braucht die neuen Regeln.
        out["negative_degree8_with_L42"] = discharge(exe, work, "l42", 8, L42)
        print("Grad 8 mit L_42:", out["negative_degree8_with_L42"], flush=True)
        N.KOPF = KOPF
        out["reduce"] = N.check_reduce(work)
    json.dump(out, open(os.path.join(N.ROOT, "results", "v20_nachpruefung.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
