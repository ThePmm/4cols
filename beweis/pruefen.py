"""Reproduktion des Vierfarbenbeweises. Benötigt Python ab 3.10 und C++17.

Regeldatei einmalig vorbereiten     python3 vorbereiten.py --download
Vollständiger Lauf                  python3 pruefen.py
Mehr oder weniger Rechenprozesse    python3 pruefen.py --jobs 6
Kurzer Test der Installation        python3 pruefen.py --kurz
Nur die lokale Fallunterscheidung   python3 pruefen.py --lokal
Einzelne Kerne mit ihren Gewichten  python3 pruefen.py --nummer 7 797
"""
import argparse
import json
import math
import os
import shlex
import subprocess
import tempfile
import threading
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import gegenprobe
import klein
import lokal as L
from vorbereiten import check_rules

HERE = Path(__file__).resolve().parent
FIELDS = 'id k n d z a b bahnen typen faerbungen'.split()


def orbit_count(k):
    return sum(math.comb(k, 2*m) * (math.comb(2*m, m)//(m+1)) * (1 << (m-1))
               for m in range(1, k//2+1))


def parameters(confs):
    lines = (HERE/'parameter.tsv').read_text().splitlines()
    L.check(lines[0].split() == FIELDS, 'Spalten')
    table = {}
    for line in lines[1:]:
        row = list(map(int, line.split()))
        i, k, n, d, z, a, b, orbits, ext, count = row
        K = confs[i]
        L.check(i not in table and K.ring == k and K.extensions == ext,
                'Zuordnung', i)
        L.check(orbits == orbit_count(k) and 0 < ext <= count, 'Statistik', i)
        L.check(a > 0 and 0 <= b <= (2**(k-1)-2)*a, 'Soll-Quotient', i)
        table[i] = row
    L.check(table.keys() == confs.keys(), 'fehlende Parameter')
    return table


def local_checks(confs, rules, degrees):
    data = {}
    used = set()
    for d in degrees:
        result, chosen = L.check_degree(d, confs, rules)
        data[d] = result
        used.update(chosen)
        label = 'ab 12' if d == 12 else str(d)
        print(f'Grad {label:5}  {len(chosen):5d} verschiedene Kerne, '
              f'{result["tests"]:7d} Prüfungen auf ein Bild', flush=True)
    data['used'] = len(used)
    data['unused_ids'] = sorted(set(confs)-used)
    return data


def build(tmp):
    exe = tmp/'zaehlen'
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    subprocess.run(compiler+['-std=c++17','-O3','-ftrapv','-Wall','-Wextra','-pedantic',
                             str(HERE/'zaehlen.cpp'),'-o',str(exe)], check=True)
    return exe


def distribute(ids, params, jobs):
    # Die Schätzung dient nur der Lastverteilung.
    weight = {i:3**params[i][1]*(40+params[i][2]+6*params[i][4]) for i in ids}
    lists = [[] for _ in range(jobs)]
    sums = [0]*jobs
    for i in sorted(ids, key=lambda i:(-weight[i], i)):
        j = min(range(jobs), key=sums.__getitem__)
        lists[j].append(i)
        sums[j] += weight[i]
    return [sorted(u) for u in lists if u]


def quantitative(tmp, confs, params, chosen, jobs):
    exe = build(tmp)
    found = {}
    lock = threading.Lock()
    begin = time.monotonic()

    def batch(data):
        j, ids = data
        job = tmp/f'auftrag{j}.txt'
        # Nur die Suchparameter werden übergeben, niemals die Soll-Ergebnisse.
        job.write_text(''.join(f'{i} {params[i][2]} {params[i][3]} {params[i][4]}\n'
                               for i in ids))
        cmd = [str(exe), str(L.LIST), str(job), str(HERE/'preise7.txt')]
        if j == 0:
            cmd.append(str(tmp/'klein.txt'))
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as run:
            pending = set(ids)
            try:
                for line in run.stdout:
                    row = list(map(int, line.split()))
                    i, k, n, d, z, a, b, count, e, m = row
                    L.check(i in pending and row == params[i], 'abweichendes Ergebnis', i, row)
                    L.check(0 < a and 0 <= b <= (2**(k-1)-2)*a and count == orbit_count(k),
                            'Schranke', i)
                    pending.remove(i)
                    with lock:
                        L.check(i not in found, 'doppelt', i)
                        found[i] = row
                        if len(found)%250 == 0 or len(found) == len(chosen):
                            print(f'Kerne {len(found):5d} / {len(chosen)}   '
                                  f'{time.monotonic()-begin:.1f} s', flush=True)
            except BaseException:
                run.terminate()
                raise
            L.check(run.wait() == 0 and not pending, 'unvollständiger Teil', j, len(pending))

    extra = {}
    rest = set(chosen)
    if set(range(1, 8)) <= rest:
        batch((0, list(range(1, 8))))
        extra = gegenprobe.exported(confs, tmp/'klein.txt', found)
        print('Unabhängige Nachzählung der Nummern 1 bis 7 bestanden.', flush=True)
        rest.difference_update(extra)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(batch, enumerate(distribute(rest, params, jobs), 1)))
    L.check(set(found) == set(chosen), 'fehlende Kerne')
    summary = {'checked':len(found), 'crosscheck':extra, 'rings':{}}
    for k in range(6,16):
        R = [row for row in found.values() if row[1]==k]
        if not R:
            continue
        record = dict(patches=len(R), words=(3**k+(-3 if k%2 else 15))//24,
                      orbits=sum(x[7] for x in R), extendible=sum(x[8] for x in R),
                      completions=sum(x[9] for x in R),
                      bound=2**(k-1)-1, worst_ceiling=max(1+(x[6]+x[5]-1)//x[5] for x in R))
        summary['rings'][k] = record
    summary['orbits'] = sum(x[7] for x in found.values())
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--jobs', type=int, default=min(os.cpu_count() or 1, 4),
                        choices=range(1,9), help='gleichzeitige Zähler, voreingestellt höchstens vier')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--kurz', action='store_true', help='nur Installationsprobe')
    mode.add_argument('--lokal', action='store_true', help='nur Unvermeidbarkeit und Trennkreise')
    mode.add_argument('--nummer', type=int, nargs='+', help='nur diese Kerne nachzählen')
    parser.add_argument('--protokoll', type=Path, help='zusätzliche Ergebnisdatei in JSON')
    args = parser.parse_args()
    start = time.monotonic()
    if not args.nummer and not L.RULES.is_file():
        parser.exit(1, "Regeldatei fehlt. Zuerst im Ordner des Prüfers ausführen:\n"
                       "  python3 vorbereiten.py --download\n"
                       "oder einen lokalen Pfad zu L_42 angeben. Details in LESEN.md.\n")
    if not args.nummer:
        try:
            check_rules()
        except (OSError, ValueError) as error:
            parser.exit(1, f"{error}\n")
    confs = L.patches()
    # Die reine Zählprüfung einer Auswahl braucht keine Entladungsregeln.
    rules = None if args.nummer else L.read_rules()
    L.check(len(confs) == 6929 and (rules is None or len(rules) == 272), 'Umfang der Belegdaten')
    cuts = Counter(K.inspect() for K in confs.values())
    report = dict(complete=False, patches=len(confs),
                  rule_entries=None if rules is None else len(rules), cuts=dict(cuts))
    text = f', Regeleinträge {len(rules)}' if rules is not None else ''
    print(f'Geprüfte Zeichnungen {len(confs)}{text}', flush=True)
    if not args.nummer:
        report['separators'] = {k:klein.small(k) for k in (4, 5)}
        print('Trennkreise der Längen 4 und 5 bestanden.', flush=True)
        degrees = (5, 12) if args.kurz else (5, 6, 7, 8, 9, 10, 11, 12)
        report['local'] = local_checks(confs, rules, degrees)
    if not args.lokal:
        params = parameters(confs)
        chosen = set(confs)
        if args.nummer:
            chosen = set(args.nummer)
            L.check(chosen <= confs.keys(), 'unbekannte Nummer')
        if args.kurz:
            chosen = set(range(1,8)) | {797}
            for k in range(9,16):
                chosen.add(min((i for i,row in params.items() if row[1]==k),
                               key=lambda i:params[i][2]+params[i][4]))
        with tempfile.TemporaryDirectory() as folder:
            report['count'] = quantitative(Path(folder), confs, params, chosen, args.jobs)
    report['complete'] = not (args.lokal or args.kurz or args.nummer)
    report['seconds'] = round(time.monotonic()-start, 2)
    if args.protokoll:
        args.protokoll.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    if report['complete']:
        print('Vollständige Prüfung bestanden.')
        print('Verwendete Kerne',report['local']['used'])
        print('Bahnungleichungen ohne leeren Träger',report['count']['orbits'])
    else:
        print('Teilprüfung bestanden. Dies war kein vollständiger Beweislauf.')
    print('Sekunden', report['seconds'])


if __name__ == '__main__':
    main()
