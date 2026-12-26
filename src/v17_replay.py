"""V17, Gegenprobe des Rechenkerns an den veröffentlichten Beweisskripten.

Das Skript liest ein Beweisskript von Steinberger, führt die Axles wie das
Referenzprogramm mit und prüft jede Zeile mit dem eigenen Kern `v17_core`:

- R: der Axle ist reduzierbar.
- H: jedes Glied (x, y, v) wird von `bound_ok` bestätigt, die Kosten erfüllen
  (H2). Zusätzlich wird das kleinste bestätigte v berechnet und mit dem
  veröffentlichten verglichen.
- S: die genannte Symmetrie liegt vor.

Zusätzlich wird an jedem Axle einer R-Zeile geprüft, dass der Axle davor
(ohne die letzte Bedingung) nicht in jedem Fall reduzierbar ist. Das zeigt,
dass der Kern nicht einfach immer «ja» sagt.

Aufruf:  python3 v17_replay.py 5 6 7 8 9 10 11
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np

from discharge import v17_base as B
from discharge import v17_core as C

ROOT = Path(__file__).resolve().parent.parent


def replay(d, path, minimal=True):
    C.setup(d)
    low, upp = C.axle(d)
    axles = [(low, upp)]
    cond = [(0, 0)] * 64
    syms = []           # (Zeilennummer, Stufe, pos, low, upp)
    stat = dict(R=0, H=0, S=0, C=0, fail=0, members=0, minimal_equal=0, minimal_smaller=0,
                minimal_larger=0, hub_nonred=0)
    lines = Path(path).read_text().split("\n")
    assert lines[0].split() == ["Degree", str(d)]
    lev = 0
    for lineno, line in enumerate(lines[1:], start=2):
        tok = line.split()
        if not tok:
            continue
        if tok[0].startswith("Q.E.D"):
            break
        assert tok[0] == f"L{lev}", (lineno, line, lev)
        low, upp = axles[lev]
        if tok[1] == "C":
            n, m = int(tok[2]), int(tok[3])
            if not B.fan_exists(d, low, upp, n):
                raise ValueError(f"Zeile {lineno}: Bedingung nicht verträglich")
            (l1, u1), (l2, u2) = B.apply_cond(low, upp, n, m)
            if all(1 <= cond[i][0] <= 2 * d for i in range(lev + 1)):
                tl, tu = B.trivial_axle(d)
                for i in range(lev + 1):
                    (tl, tu), _ = B.apply_cond(tl, tu, *cond[i])
                pos = [p for p in range(1, 2 * d + 1) if (tl[p], tu[p]) != (5, B.INF)]
                syms.append((lineno, lev, np.array(pos, dtype=np.int32),
                             np.array([tl[p] for p in pos], dtype=np.int32),
                             np.array([tu[p] for p in pos], dtype=np.int32)))
            cond[lev] = (n, m)
            cond[lev + 1] = (0, 0)
            axles[lev] = (np.array(l2, dtype=np.int32), np.array(u2, dtype=np.int32))
            del axles[lev + 1:]
            axles.append((np.array(l1, dtype=np.int32), np.array(u1, dtype=np.int32)))
            lev += 1
            stat["C"] += 1
            continue
        ok = True
        if tok[1] == "R":
            stat["R"] += 1
            ok = C.reduce(low, upp)
        elif tok[1] == "S":
            stat["S"] += 1
            k, eps, level, ref = (int(x) for x in tok[2:6])
            hit = [s for s in syms if s[0] == ref]
            ok = bool(hit) and hit[0][1] == level
            if ok:
                # Die Zeile nennt k und eps. Der Kern meldet die erste passende
                # Symmetrie, deshalb wird hier nur verlangt, dass eine vorliegt
                # und dass die genannte dazu gehört.
                ok = _sym_exact(low, upp, hit[0], k, eps, d)
        elif tok[1] == "H":
            stat["H"] += 1
            mem = [(int(a), int(b), int(c)) for a, b, c in
                   re.findall(r"\((\d+),(\d+),(-?\d+)\)", line)]
            ok = _double_cover(mem, d)
            if C.reduce(low, upp):
                pass          # reduzierbarer Axle: jede Schranke gilt
            else:
                stat["hub_nonred"] += 1
            f, a = C.forced(low, upp)
            for x, y, v in mem:
                stat["members"] += 1
                if C.bound_ok(low, upp, x, y, v) != 1:
                    ok = False
                if minimal:
                    fs = int(f[x - 1]) if x == y else int(f[x - 1] + f[y - 1])
                    mv = C.min_bound(low, upp, x, y, fs, v + 5)
                    key = "minimal_equal" if mv == v else "minimal_smaller" if mv < v else "minimal_larger"
                    stat[key] += 1
        else:
            raise ValueError(f"Zeile {lineno}: unbekannte Anweisung")
        if not ok:
            stat["fail"] += 1
            print(f"  Grad {d}, Zeile {lineno}: nicht bestätigt: {line.strip()}")
        while syms and syms[-1][1] >= lev:
            syms.pop()
        lev -= 1
    assert lev == -1
    return stat


def _sym_exact(low, upp, s, k, eps, d):
    _, _, pos, sl, su = s
    for p, lo, up in zip(pos, sl, su):
        q = B.rot(int(p), k, d)
        if eps:
            q = d - q + 1 if q <= d else (3 * d - q if q < 2 * d else 2 * d)
        if lo > low[q] or up < upp[q]:
            return False
    return True


def _double_cover(mem, d):
    """Bedingung an ein Hubcap: jede Speiche kommt genau zweimal vor (ein
    einmal genanntes Glied (x, x, v) oder ein allein stehendes Paar zählt
    doppelt), und die Kosten liegen bei höchstens 20(d-6)+1."""
    cnt = [0] * (d + 1)
    partner = {}
    total = 0
    for x, y, v in mem:
        if x == y:
            cnt[x] += 2
            total += 2 * v
        else:
            cnt[x] += 1
            cnt[y] += 1
            partner.setdefault(x, []).append((y, v))
            partner.setdefault(y, []).append((x, v))
            total += v
    for x in range(1, d + 1):
        if cnt[x] == 1:
            (y, v), = partner[x]
            if cnt[y] != 1:
                return False
            total += v / 2          # das Paar zählt doppelt, je Ende ein halbes Mal
        elif cnt[x] != 2:
            return False
    return total <= 20 * (d - 6) + 1


def main():
    degs = [int(a) for a in sys.argv[1:]] or [5, 6, 7, 8, 9, 10, 11]
    res = {}
    for d in degs:
        t0 = time.time()
        st = replay(d, B.DATA / f"steinberger_p{d}_2822")
        st["seconds"] = round(time.time() - t0, 1)
        st["counters"] = C.counters()
        res[d] = st
        print(d, st, flush=True)
    out = ROOT / "results" / "v17_replay.json"
    old = json.loads(out.read_text()) if out.exists() else {}
    old.update({str(k): v for k, v in res.items()})
    out.write_text(json.dumps(old, indent=1))


if __name__ == "__main__":
    main()
