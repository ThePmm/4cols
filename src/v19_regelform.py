"""V19: Form der Regeldatei R mit dem veröffentlichten Programm discharge.c prüfen.

Das Skript benutzt keinen Code aus V17 oder V19. Es lässt discharge.c die
Regeldatei für die Grade 5 bis 12 lesen und wertet die Datei outlet.et aus,
die das Programm dabei schreibt.

Geprüft wird:
- Das Programm liest R für jeden Grad ohne Fehler. Es bricht sonst ab, wenn
  ein Knoten einer Regel im Cartwheel der Quelle oder der Senke keine
  bestimmte Lage hat.
- Jedes Outlet erfüllt die Bedingungen (T1) bis (T4) aus «Discharging
  cartwheels», Abschnitt 2.
- Die Regelmenge ist unter Spiegelung abgeschlossen. Das braucht die
  Symmetriezeile der Skripte. Eine Regel ohne Eintrag «invert» muss dafür
  dieselben Outlets haben wie ihr Spiegelbild.
- Die ersten Einträge von R sind die Regeln von Steinberger.

Aufruf:
    python3 v19_regelform.py
"""
import json
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, "discharge", "data")
RULES = os.path.join(HERE, "discharge", "v19_regeln_ring15")
L42 = os.path.join(DATA, "steinberger_L_42")


def entries(path):
    """Einträge der Regeldatei: (Nummer, 'invert') oder (Nummer, Kopf, Zeile)."""
    out = []
    lines = [l.strip() for l in open(path).read().split("\n")]
    i = 0
    while i < len(lines):
        if not lines[i] or lines[i][0] in "#\\":
            i += 1
            continue
        tok = lines[i].split()
        if tok[1].startswith("i"):
            out.append((int(tok[0]), "invert"))
            i += 1
        else:
            # Wie im Programm gehört die folgende Zeile immer zur Regel, auch wenn sie leer ist.
            out.append((int(tok[0]), tuple(tok[1:3]), tuple(lines[i + 1].split())))
            i += 2
    return out


def outlets(exe, rules, d, work):
    """Outlets des Programms für den Grad d als Liste (Nummer, Wert, Menge der Tripel)."""
    sub = tempfile.mkdtemp(dir=work)
    with open(os.path.join(sub, "present"), "w") as f:
        f.write(f"Degree {d}\nL0 R\nQ.E.D.\n")
    with open(os.path.join(sub, "conf"), "w") as f:
        # Eine Konfiguration genügt, weil nur die Outlet-Datei gebraucht wird.
        f.write(open(os.path.join(ROOT, "results", "v19_work", "s5", "final", "U_prime_5.conf")).read())
    with open(os.path.join(sub, "rules"), "w") as f:
        f.write(rules)
    p = subprocess.run([exe, "present", "conf", "rules", "0", "0"], cwd=sub, capture_output=True, text=True)
    read_ok = f"outlets of degree {d}." in p.stdout
    res = []
    blocks = open(os.path.join(sub, "outlet.et")).read().strip().split("\n\n")
    for b in blocks:
        rows = [r.split() for r in b.strip().split("\n")]
        value, number = int(rows[0][1]), int(rows[0][2])
        res.append((number, value, tuple(sorted(tuple(int(x) for x in r) for r in rows[1:]))))
    return read_ok, res


def t_conditions(d, triples):
    """Bedingungen (T1) bis (T4) für ein Outlet vom Grad d."""
    exact = {p: lo for p, lo, up in triples if lo == up}
    for p, lo, up in triples:
        if not 1 <= p <= 5 * d:
            return "T1"
        if lo > up:
            return "T2"
        if lo not in (5, 6, 7, 8, 9) or up not in (5, 6, 7, 8, 12):
            return "T3"
        if p > 2 * d:
            j, i = (p - 1) // d, (p - 1) % d + 1
            if exact.get(i, 0) < j + 4:
                return "T4"
    return None


def main():
    text = open(RULES).read()
    ent = entries(RULES)
    base = entries(L42)
    no_invert = [e[0] for k, e in enumerate(ent)
                 if e[1] != "invert" and (k + 1 == len(ent) or ent[k + 1][1] != "invert")]
    # Für jede Regel ohne «invert» ein Spiegelbild unter neuer Nummer anhängen.
    lines = text.split("\n")
    extended = []
    k = 0
    while k < len(lines):
        extended.append(lines[k])
        s = lines[k].strip()
        if s and s[0] not in "#\\" and int(s.split()[0]) in no_invert and not s.split()[1].startswith("i"):
            extended.append(lines[k + 1])
            extended.append(f"{9000 + int(s.split()[0])}\tinvert")
            k += 1
        k += 1
    out = {"entries": len(ent), "entries_L42": len(base), "L42_is_prefix": ent[:len(base)] == base,
           "rules_without_invert": no_invert, "degrees": {}}
    with tempfile.TemporaryDirectory() as work:
        exe = os.path.join(work, "discharge")
        subprocess.run(["clang", "-std=gnu89", "-O2", "-w", "-o", exe,
                        os.path.join(DATA, "steinberger_discharge.c")], check=True)
        for d in range(5, 13):
            ok, outs = outlets(exe, text, d, work)
            ok0, outs0 = outlets(exe, open(L42).read(), d, work)
            _, outs_x = outlets(exe, "\n".join(extended), d, work)
            bad = [(n, t_conditions(d, tr)) for n, v, tr in outs if t_conditions(d, tr)]
            sym = {}
            for n in no_invert:
                for sign in (1, -1):
                    a = sorted(tr for m, v, tr in outs_x if m == sign * n)
                    b = sorted(tr for m, v, tr in outs_x if m == sign * (9000 + n))
                    sym[f"{sign * n}"] = a == b
            base_set = sorted((v, tr) for n, v, tr in outs0)
            new_first = sorted((v, tr) for n, v, tr in outs[:len(outs0)])
            out["degrees"][str(d)] = {"read_without_error": ok, "outlets": len(outs), "outlets_L42": len(outs0),
                                      "L42_outlets_contained": base_set == new_first,
                                      "T_violations": bad, "mirror_equal_for_rules_without_invert": sym}
            print(d, out["degrees"][str(d)], flush=True)
    json.dump(out, open(os.path.join(ROOT, "results", "v19_regelform.json"), "w"), indent=1)
    print({k: v for k, v in out.items() if k != "degrees"})


if __name__ == "__main__":
    main()
