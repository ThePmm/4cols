"""V19: Wie schliesst die Suche das Muster einer neuen Regel auf der Seite der Senke?

Für jede neue Regel der Regeldatei wird der Axle gebildet, den das Muster mit
der Senke als Nabe festlegt. Gezählt wird, ob dieser Axle als Ganzes
reduzierbar ist, ob ein Hubcap ihn erledigt oder ob eine Fallunterscheidung
nötig ist.

Aufruf:  python3 v19_senken.py
Ergebnis: results/v19_s5_senken.json
"""
import collections
import json

import numpy as np
import v19_chain as CH
from discharge import v17_base as B, v17_core as C
rules = B.read_rules('../results/v19_work/s5/rules')
ents = [r[2] for r in rules if r[0] > 87 and not r[1]]
ev = CH.Evaluator(15)
out = collections.Counter()
for ent in ents:
    lo, up = ent[1][1], ent[1][2]
    degs = (9, 10, 11) if lo >= 9 else (lo,)
    for e in degs:
        ax = CH.sink_axle(ent, e)
        if ax is None:
            out[(e, 'kein Axle')] += 1; continue
        ev.setup(e, '../results/v19_work/s5/rules')
        low = np.array(ax[0], dtype=np.int32); upp = np.array(ax[1], dtype=np.int32)
        if C.reduce(low, upp): out[(e, 'als Ganzes reduzierbar')] += 1
        elif C.hubcap(low, upp)[0] is not None: out[(e, 'Hubcap für das ganze Muster')] += 1
        else: out[(e, 'Fallunterscheidung nötig')] += 1
print(sorted(out.items()))
json.dump({f'{k[0]}:{k[1]}': v for k, v in out.items()}, open('../results/v19_s5_senken.json', 'w'), indent=1)
