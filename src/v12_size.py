"""V12: Grösse des Modells der Stufe 1.5 für verschiedene Gradklassen.

Zählt orientierte Typen, Zustände und Paarmuster für das Modell mit den Klassen
5 bis D-1 exakt und D für «D oder mehr». Für D = 8 stimmen die Zahlen mit dem
gebauten Modell überein, für D = 9 sind sie eine Abschätzung ohne Aufbau.

Aufruf: python3 v12_size.py
Schreibt results/v12_size.json.
"""
import itertools
import json

from v12_model import Model, necklace, period


def size(D):
    classes = tuple(range(5, D + 1))
    n_types = n_states = ordered = 0
    for d in range(5, D):
        seen = set()
        for seq in itertools.product(classes, repeat=d):
            nk = necklace(seq)
            if nk in seen:
                continue
            seen.add(nk)
            p = period(nk)
            n_states += p
            # Ein Zustand mit kleinem Nachbarn der Klasse b hat je einen Partner pro
            # Belegung der b - 3 freien Positionen des Nachbarn.
            ordered += sum(len(classes) ** (nk[i] - 3) for i in range(p) if nk[i] < D)
        n_types += len(seen)
    return {"D": D, "types": n_types, "states": n_states, "pair_patterns_estimate": ordered // 2}


if __name__ == "__main__":
    out = [size(8), size(9)]
    m = Model()
    out[0]["built"] = {"types": m.nT, "states": m.nS, "pair_patterns": m.nP}
    with open("../results/v12_size.json", "w") as f:
        json.dump(out, f, indent=1)
    print(out)
