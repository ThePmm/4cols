"""V23: Deckung der Zähl-Läufe festhalten.

Liest die Aufträge (`*.jobs`) und Ergebnisse (`*.res`) in `results/v23_work/`
und schreibt `results/v23_work/deckung.json`: welche Konfigurationen der Liste
U'' ein Zertifikat mit positivem debt haben, welche fehlen, welche Zeilen kein
Zertifikat belegen und wie die Stapel zueinander stehen.

Der eingefrorene Zähler schreibt je Auftrag eine Zeile mit zehn Spalten:
`id k schritte dämpfung reps debt gain bahnen erwartet summe`. Ältere Stapel
stammen von einer Fassung ohne die Spalte `reps` und haben neun Spalten. Ein
Zertifikat gilt als gültig, wenn `debt > 0` ist. Der Zähler verlangt zusätzlich
`gain <= (2^(k-1) - 2) * debt`; nur solche Zeilen heissen hier «streng».

Aufruf aus `beweis/`:  python3 deckung.py [--check]
"""
from __future__ import annotations

import argparse
import datetime
import json
from collections import Counter
from pathlib import Path

from lokal import patches
from pruefen import parameters

HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "results" / "v23_work"
LIST = HERE.parent / "results" / "v19_work" / "s5_kopf.conf"
OUT = WORK / "deckung.json"


def read_jobs(path):
    out = {}
    for line, row in enumerate(path.read_text().splitlines(), 1):
        if not row.strip():
            continue
        w = list(map(int, row.split()))
        if len(w) not in (3, 4) or min(w) < 0 or w[0] in out:
            raise ValueError(f"{path.name}, Zeile {line}: falscher oder doppelter Auftrag")
        out[w[0]] = tuple(w[1:])
    return out


def read_res(path):
    out = []
    for row in path.read_text().split("\n"):
        w = row.split()
        if not w:
            continue
        if len(w) == 9:
            kopf, rest = w[:4], w[4:]
        elif len(w) == 10:
            kopf, rest = w[:5], w[5:]
        else:
            raise ValueError(f"{path.name}: {len(w)} Spalten statt 9 oder 10")
        out.append(dict(id=int(kopf[0]), ring=int(kopf[1]), steps=int(kopf[2]),
                        damping=int(kopf[3]), reps=int(kopf[4]) if len(kopf) == 5 else None,
                        debt=int(rest[0]), gain=int(rest[1]),
                        orbits=int(rest[2]), expected=int(rest[3]), total=int(rest[4])))
    return out


def validate(name, jobs, rows, params):
    if len(rows) != len(jobs) or {row["id"] for row in rows} != set(jobs):
        raise ValueError(f"{name}: Aufträge und Ergebnisse stimmen nicht überein")
    for row in rows:
        i = row["id"]
        if i not in params or row["ring"] != params[i][1]:
            raise ValueError(f"{name}, Kern {i}: unbekannte Nummer oder falscher Ring")
        # Nur das alte Dreifeldformat benutzt 0 als automatische Schrittzahl.
        steps, damping, *extra = jobs[i]
        if (row["damping"] != damping or row["reps"] != (extra[0] if extra else None)
                or row["steps"] < 0 or ((extra or steps) and steps != row["steps"])):
            raise ValueError(f"{name}, Kern {i}: abweichende Suchparameter")
        stats = [row[key] for key in ("orbits", "expected", "total")]
        expected = params[i][-3:] if row["debt"] else [0, 0, 0]
        if (row["debt"] < 0 or row["gain"] < 0 or stats != expected
                or (not row["debt"] and row["gain"])):
            raise ValueError(f"{name}, Kern {i}: unplausible Ergebniszeile")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="nur mit deckung.json vergleichen")
    args = parser.parse_args()
    conf = patches(LIST)
    params = parameters(conf)
    for file in WORK.glob("*.res"):
        if not file.with_suffix(".jobs").is_file():
            raise ValueError(f"{file.name}: zugehörige Aufträge fehlen")
    jobs, res, nullzeilen = {}, {}, []
    stapel = []
    for path in sorted(WORK.glob("*.jobs")):
        name = path.stem
        part = read_jobs(path)
        jobs.update({i: (name, *p) for i, p in part.items()})
        rpath = WORK / f"{name}.res"
        if not rpath.exists():
            stapel.append(dict(stapel=name, auftraege=len(part), zeilen=0, ohne_ergebnis=True))
            continue
        rows = read_res(rpath)
        validate(name, part, rows, params)
        stapel.append(dict(stapel=name, auftraege=len(part), zeilen=len(rows), ohne_ergebnis=False))
        for row in rows:
            res.setdefault(row["id"], []).append(row)
            if row["debt"] == 0:
                nullzeilen.append(dict(id=row["id"], ring=row["ring"], stapel=name))
    unbekannt = sorted(set(jobs) - set(conf))
    if unbekannt:
        raise ValueError(f"Aufträge ohne Konfiguration: {unbekannt[:5]}")
    zert = {i for i, rows in res.items() if any(r["debt"] > 0 for r in rows)}
    # Der eingefrorene Prüfer verlangt zusätzlich gain <= (2^(k-1) - 2) * debt.
    streng = {i for i, rows in res.items()
              if any(r["debt"] > 0 and r["gain"] <= ((1 << (r["ring"] - 1)) - 2) * r["debt"]
                     for r in rows)}
    fehlend = sorted(set(conf) - zert)
    ohne_strenge = sorted(zert - streng)
    alle = Counter(p.ring for p in conf.values())
    ohne = Counter(conf[i].ring for i in fehlend)
    out = {
        "stand": datetime.datetime.now().isoformat(timespec="seconds"),
        "liste": str(LIST.relative_to(HERE.parent)),
        "konfigurationen": len(conf),
        "zertifiziert": len(zert),
        "zertifiziert_streng": len(streng),
        "ohne_strenge_bedingung": ohne_strenge,
        "ohne_zertifikat": len(fehlend),
        "fehlend": fehlend,
        "zeilen": sum(len(r) for r in res.values()),
        "konfigurationen_mit_mehreren_zeilen": sum(1 for r in res.values() if len(r) > 1),
        "nullzeilen": nullzeilen,
        "stapel": stapel,
        "per_ring": {str(k): dict(liste=alle[k], zertifiziert=alle[k] - ohne[k], fehlend=ohne[k])
                     for k in sorted(alle)},
    }
    if args.check:
        saved = json.loads(OUT.read_text())
        if out | {"stand": saved["stand"]} != saved:
            raise SystemExit("Die Auswertung weicht von deckung.json ab.")
    else:
        OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"Konfigurationen {out['konfigurationen']}, zertifiziert {out['zertifiziert']}, "
          f"davon streng (Quotientenbedingung) {out['zertifiziert_streng']}, "
          f"fehlend {out['ohne_zertifikat']}, Zeilen {out['zeilen']}, "
          f"Nullzeilen {len(nullzeilen)}")
    if ohne_strenge:
        print(f"  ohne strenge Bedingung: {ohne_strenge}")
    for k, v in out["per_ring"].items():
        print(f"  Ring {k:>2}: Liste {v['liste']:4d}  zertifiziert {v['zertifiziert']:4d}  "
              f"fehlend {v['fehlend']:3d}")
    print("Die Auswertung stimmt mit deckung.json überein." if args.check else f"geschrieben: {OUT}")


if __name__ == "__main__":
    main()
