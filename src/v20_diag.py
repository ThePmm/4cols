"""V20: Probe, wie die Seite der Senke einer neuen Regel schliesst.

Für vier Regionen der Ausgangslage (L_42, Ring bis 14, Grad 7) bildet das
Skript zu jeder Speiche mit bestimmtem Grad die Regel der Stufen B und D und
prüft den Axle der Senke:

- Treffer: Auf den festgelegten Positionen liegt eine D-reduzierbare
  Konfiguration mit Ring bis 14.
- reduzierbar: Reduce des Rechenkerns ist für den Axle erfolgreich.
- Ladung der Senke: Schranken aus den erzwungenen und den erlaubten Outlets,
  ohne und mit der neuen Regel.
- Baum: Blätter der Sammelsuche auf dem Axle der Senke (C Bedingungen,
  R reduzierbar, H Hubcap, O offen) oder «Grenze».

Aufruf:  python3 v20_diag.py
"""
import json

import numpy as np
from discharge import v19_core
from discharge import v17_base as B, v17_core as C, v17_search as S, v19_search as S19, v19_rules as R
import v17_prove as P
import v19_chain as CH, v20_chain as C20, v20_loop as L20
op = json.load(open('../results/v20_work/s0/offen7.json'))
ev = CH.Evaluator(14)
base = '../results/v20_work/s0/rules'
tmp = L20.WORK / 'diag.rules'
for idx in (872, 100, 3000, 6000):
    o = op[idx]; comp = C20.completion(o)
    print('Region', idx, C20.pattern(o), 'Ladung', o['charge'])
    for x in range(1, 8):
        lo, up = comp['low'][x], comp['upp'][x]
        if lo != up: continue
        for level in ('B', 'D'):
            ent = CH.candidate(comp, x, level)
            if ent is None: continue
            ax = CH.sink_axle(ent, lo)
            orc = ev.setup(lo, base)
            low = np.array(ax[0], dtype=np.int32); upp = np.array(ax[1], dtype=np.int32)
            hit, comp_ok = orc.exhaustive(low, upp)
            red = bool(orc.reduce_banning(low, upp)) if hit else False
            f, a = C.forced(low, upp)
            R.write_rules(base, [(ent, 'x')], tmp)
            orc = ev.setup(lo, tmp)
            f2, a2 = C.forced(low, upp)
            s = S19.Collector(lo, oracle=orc, node_limit=600, **P.OPTS); s.open_cap = 30
            try:
                tree = s.explore(low, upp, [])
                leaves = S19.count_leaves(tree)
            except S.Open:
                leaves = 'Grenze'
            print(f'  Speiche {x} ({lo}) Stufe {level}: Treffer {hit}, reduzierbar {red}, Ladung der Senke ohne Regel {10*(6-lo)+int(f.sum())}..{10*(6-lo)+int(f.sum()+a.sum())}, mit Regel {10*(6-lo)+int(f2.sum())}..{10*(6-lo)+int(f2.sum()+a2.sum())}, Baum {leaves}')
