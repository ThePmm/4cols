"""V17: Schranke für Naben vom Grad 12 und mehr.

Für eine Nabe vom Grad ab 12 genügt, dass jede Speiche netto höchstens 5
Einheiten an die Nabe schickt, sofern keine Konfiguration der Liste erscheint:
10 * (6 - d) + 5 * d <= 0 für d >= 12. Steinberger beweist das von Hand
(arXiv 0905.0043, Lemma am Ende von Abschnitt 4). Dieses Skript rechnet die
Schranke nach:

1. Der Kern berechnet für den trivialen Axle vom Grad 12 die kleinste
   Schranke, die CheckBound für eine einzelne Speiche bestätigt.
2. Das Skript «Degree 12, ein Hubcap mit zwölf Gliedern (x, x, 5)» wird dem
   Referenzprogramm und dem Prüfskript vorgelegt.
3. Für die Übertragung auf Grade über 12 wird festgehalten, welche Positionen
   die Rechnung für die Speiche 1 berührt (Bedingungen der Outlets, Bilder der
   gefundenen Konfigurationen). Liegen sie alle im Fenster der Speichen
   11, 12, 1, 2, 3 mit ihren Hüten und Fächern, dann hängt die Rechnung nicht
   davon ab, wie viele Speichen die Nabe ausserhalb des Fensters hat.

Der Grad 12 steht in Axles für «12 oder mehr» (Manuskript, Abschnitt 1).

Aufruf:  python3 v17_grad12.py
"""
from __future__ import annotations

import json
from pathlib import Path

from discharge import v17_core as C
from discharge import v17_ref
import v17_check as K

ROOT = Path(__file__).resolve().parent.parent
D = 12
WINDOW = (11, 12, 1, 2, 3)


def in_window(p):
    if p == 0:
        return True
    layer, i = divmod(p - 1, D)
    i += 1
    if layer == 1:                      # Hut zwischen den Speichen i und i+1
        return i in (10, 11, 12, 1, 2, 3)
    return i in WINDOW


def main():
    res = {}
    outs = C.setup(D)
    low, upp = C.axle(D)
    f, a = C.forced(low, upp)
    res["outlets"] = len(outs)
    res["outlet_positions_in_window"] = all(in_window(p) for t in outs for p in t.pos)
    res["min_bound_single_spoke"] = C.min_bound(low, upp, 1, 1, int(f[0]), int(f[0] + a[0]))

    work = ROOT / "results" / "v17_work" / "grad12"
    work.mkdir(parents=True, exist_ok=True)
    script = work / "present12"
    v = res["min_bound_single_spoke"]
    script.write_text("Degree 12\nL0 H  " + " ".join(f"({x},{x},{v})" for x in range(1, D + 1))
                      + "\nQ.E.D.\n")
    ok, _, _ = v17_ref.run(script)
    res["reference_verified"] = ok
    chk = K.check_script(script)
    res["check_confirmed"] = chk["confirmed"]

    # Welche Positionen berührt die Rechnung für die Speiche 1?
    touched = set()
    images = set()
    orig = K.find_config

    def spy(d, lo, up, confs):
        touched.update(p for p in range(1, 5 * d + 1) if (lo[p], up[p]) != (5, K.INF))
        found = orig(d, lo, up, confs)
        if found is not None:
            images.update(found[1].values())
        return found

    K.find_config = spy
    rules = K.load_rules(K.DEF_RULES)
    confs = K.load_confs(K.DEF_CONFS)
    red = K.Reducer(D, confs)
    bounds = K.Bounds(D, rules, red)
    res["check_bound_spoke1"] = bool(bounds.check([int(x) for x in low], [int(x) for x in upp], 1, 1, v))
    K.find_config = orig
    res["skeleton_tests_spoke1"] = red.tests
    res["touched_positions"] = sorted(touched)
    res["image_positions"] = sorted(images)
    res["touched_in_window"] = all(in_window(p) for p in touched)
    res["images_in_window"] = all(in_window(p) for p in images)
    res["hub_in_image"] = 0 in images
    res["passed"] = bool(v <= 5 and ok and chk["confirmed"] and res["check_bound_spoke1"]
                         and res["outlet_positions_in_window"] and res["touched_in_window"]
                         and res["images_in_window"] and not res["hub_in_image"])
    print(json.dumps(res, indent=1))
    (ROOT / "results" / "v17_grad12.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
