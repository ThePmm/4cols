"""V20: Abbildung zur Wirkung der Regeln auf die Regionen der Ausgangslage.

Die Regeln eines Stands werden gierig nach ihrer Wirkung geordnet. Die Kurven
zeigen, wie viele der Regionen der Ausgangslage (L_42, Ring bis 14, Grad 7
und 8) die ersten k Regeln schliessen. «Ganz» heisst, dass die Endladung in
der ganzen Region nicht mehr positiv sein kann. «Ergänzung» heisst, dass das
für die Ergänzung der Region gilt (freie Positionen «9 oder mehr»). Eine
senkrechte Linie markiert die Zahl der Regeln, bis zu der der Grad 7
höchstens 500 Outlets hat (Grenze von discharge.c).

Aufruf:  python3 v20_figur.py STAND
Ergebnis: figures/v20_abdeckung.png, results/v20_abdeckung.json
"""
import json
import sys

import matplotlib.pyplot as plt
import numpy as np

import plotstyle as ps
import v20_stage as S
from discharge import v17_base as B
from discharge import v20_rules as V

ROOT = S.L20.ROOT


def main():
    name = sys.argv[1]
    work = S.WORK
    rules = [[tuple(e) for e in x["entries"]] for x in json.load(open(work / name / "rules.json"))]
    opened = S.load_open([str(work / "s0" / "offen7.json"), str(work / "s0" / "offen8.json")])
    charge = np.array([o["charge"] for o in opened])
    net_c = S.effects(rules, opened)
    net_w = S.effects(rules, opened, "low")
    need_c, need_w = charge.copy(), charge.copy()
    alive = np.ones(len(rules), dtype=bool)
    xs, whole, comp, outs = [0], [0], [0], [len(B.make_outlets(7, B.read_rules(work / "s0" / "rules")))]
    while alive.any():
        gain = np.minimum(need_w[None, :], net_w).sum(axis=1) + 0.2 * np.minimum(need_c[None, :], net_c).sum(axis=1)
        gain[~alive] = -1
        k = int(gain.argmax())
        if gain[k] <= 0:
            break
        alive[k] = False
        need_c = np.maximum(need_c - net_c[k], 0)
        need_w = np.maximum(need_w - net_w[k], 0)
        xs.append(len(xs))
        whole.append(int((need_w == 0).sum()))
        comp.append(int((need_c == 0).sum()))
        outs.append(outs[-1] + V.outlet_count(rules[k], 7))
    limit = max(i for i, o in enumerate(outs) if o <= 500)
    data = dict(stand=name, regeln=len(rules), regeln_mit_wirkung=len(xs) - 1, regionen=len(opened),
                ganz=whole, ergaenzung=comp, outlets_grad7=outs, regeln_bis_500_outlets=limit)
    (ROOT / "results" / "v20_abdeckung.json").write_text(json.dumps(data))
    ps.setup()
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ax.plot(xs, comp, color=ps.SERIES[1], label="Ergänzung der Region geschlossen")
    ax.plot(xs, whole, color=ps.SERIES[0], label="ganze Region geschlossen")
    ax.axhline(len(opened), color=ps.TEXT2, linewidth=0.8, linestyle=":")
    ax.annotate(f"{len(opened)} Regionen", (0, len(opened)), textcoords="offset points",
                xytext=(0, 4), ha="left", fontsize=8.5, color=ps.TEXT2)
    ax.axvline(limit, color=ps.TEXT2, linewidth=0.8, linestyle="--")
    ax.annotate("500 Outlets\nbei Grad 7", (limit, len(opened) * 0.33), textcoords="offset points",
                xytext=(-6, 0), ha="right", fontsize=8.5, color=ps.TEXT2)
    ax.set_xlabel("Zahl der Regeln, gierig nach Wirkung geordnet")
    ax.set_ylabel("Regionen der Ausgangslage")
    ax.set_ylim(0, len(opened) * 1.08)
    ax.set_title("Wirkung der neuen Regeln auf die offenen Fälle von L_42 bei Ring 14")
    ax.legend(loc="lower center", bbox_to_anchor=(0.34, 0.05))
    ps.save(fig, str(ROOT / "figures" / "v20_abdeckung"))
    print({k: v for k, v in data.items() if not isinstance(v, list)},
          "ganz", whole[-1], "Ergänzung", comp[-1], "Outlets", outs[-1])


if __name__ == "__main__":
    main()
