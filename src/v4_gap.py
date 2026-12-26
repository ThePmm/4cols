"""V4: Schliesst der Kempe-Kegel (B) mehr aus als die mengenbasierte Kempe-Konsistenz?

Für eine Menge M von Ringtypen werden zwei Grössen verglichen:
- Psi(M): die grösste Kempe-konsistente Teilmenge von M (ringlib).
- Supp(M): der grösste Träger eines Elements des Kegels (B) innerhalb von M (LP).

Es gilt stets Supp(M) in Psi(M). Ist Supp(M) echt kleiner, schliesst der Kegel
mehr aus. Ist Supp(M) leer und Psi(M) nicht, wäre eine Konfiguration mit
Phi(K) = Komplement von M über (B) reduzierbar, aber nicht mengenbasiert.

Für k = 5 werden alle Mengen geprüft, für k = 6, 7, 8 Zufallsmengen. Für ein
Beispiel mit kleinerem Träger wird ein Farkas-Zertifikat berechnet und mit
Brüchen exakt nachgerechnet. Zusätzlich werden die inklusionsminimalen
konsistenten Mengen aufgezählt (k = 4 bis 6, bei k = 6 mit Zustandsgrenze). Enthält jede von ihnen den Träger
eines Kegelelements, entscheiden (S) und (B) die Reduzierbarkeit für diesen
Ring bei jeder denkbaren Menge Phi gleich.

Aufruf: python3 v4_gap.py
Ausgabe: results/v4_gap.json
"""
import json
import time
from fractions import Fraction
from multiprocessing import Pool

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from ringlib import int_to_mask, kempe_orbits, largest_consistent_subset, n_types, ring_types
from v4_cone import kempe_system, max_support

SEED = 20261224


def compare(args):
    k, bits = args
    T = n_types(k)
    M = int_to_mask(bits, T)
    psi = largest_consistent_subset(k, M)
    if not psi.any():
        return (bits, 0, 0)
    try:
        supp = max_support(k, False, zero_mask=~M)
    except AssertionError:
        supp = max_support(k, False, zero_mask=~M, method="highs-ds")
    assert not (supp & ~psi).any(), "Träger liegt nicht in der konsistenten Menge"
    return (bits, int(psi.sum()), int(supp.sum()))


def farkas_certificate(k, M, U=None):
    """Zertifikat dafür, dass jedes Kegelelement mit Träger in M auf U verschwindet.

    U ist eine Teilmenge von M (Standard: U = M). Gesucht ist ein Vektor lam über
    den Kempe-Gleichungen mit
      Summe der lam über die Gleichungen eines Typs t in U          >= 1,
      Summe der lam über die Gleichungen eines Typs t in M ohne U   >= 0,
      Summe der lam über die Gleichungen, in denen b_j vorkommt     <= 0.
    Für jede Lösung (n, b) des Systems mit n = 0 ausserhalb von M folgt dann
    0 = lam . (D n - M_b b) >= Summe von n über U, also n = 0 auf U.
    Rückgabe: (exakt geprüft, lam als Brüche, Nennerschranke) oder None."""
    if U is None:
        U = M
    ks = kempe_system(k)
    nrow = len(ks["row_type"])
    rows, cols, vals, ub = [], [], [], []
    r = 0
    type_rows = {}
    for i, t in enumerate(ks["row_type"]):
        type_rows.setdefault(t, []).append(i)
    var_rows = {}
    for i, vs in enumerate(ks["row_vars"]):
        for v in vs:
            var_rows.setdefault(v, []).append(i)
    for t in np.flatnonzero(M):
        for i in type_rows[int(t)]:
            rows.append(r)
            cols.append(i)
            vals.append(-1.0)
        ub.append(-1.0 if U[t] else 0.0)
        r += 1
    for v, rs in var_rows.items():
        for i in rs:
            rows.append(r)
            cols.append(i)
            vals.append(1.0)
        ub.append(0.0)
        r += 1
    A = sp.csr_matrix((vals, (rows, cols)), shape=(r, nrow))
    # lam = p - q mit p, q >= 0, minimiere die 1-Norm für eine einfache Ecke.
    A2 = sp.hstack([A, -A]).tocsr()
    res = linprog(np.ones(2 * nrow), A_ub=A2, b_ub=ub, bounds=[(0, None)] * (2 * nrow), method="highs-ds")
    if res.status != 0:
        return None
    lam = res.x[:nrow] - res.x[nrow:]
    for den in (1, 2, 3, 4, 6, 12, 60, 1000, 100000):
        lf = [Fraction(float(x)).limit_denominator(den) for x in lam]
        ok = all(sum(lf[i] for i in type_rows[int(t)]) >= (1 if U[t] else 0) for t in np.flatnonzero(M)) and \
            all(sum(lf[i] for i in rs) <= 0 for rs in var_rows.values())
        if ok:
            return True, lf, den
    return False, None, None


def minimal_consistent_sets(k, max_states=400000, budget=150.0):
    """Alle inklusionsminimalen nichtleeren Kempe-konsistenten Mengen von Ringtypen.

    Suche: Ausgehend von jedem einzelnen Typ wird eine verletzte Bedingung
    (Typ, Paarung) gewählt und über alle Kettenstrukturen verzweigt, deren Bahn
    hinzugenommen wird. Jede minimale konsistente Menge wird erreicht, weil sie
    zu jeder Bedingung eine Bahn enthält. Rückgabe: (Mengen als int-Masken, vollständig)."""
    orbits = kempe_orbits(k)
    T = len(orbits)
    orb_masks = [[[sum(1 << u for u in orb) for orb in per_th] for per_th in orbits[t]] for t in range(T)]
    seen = set()
    results = set()
    stack = [1 << t for t in range(T)]
    t0 = time.time()
    complete = True
    while stack:
        if len(seen) > max_states or time.time() - t0 > budget:
            complete = False
            break
        S = stack.pop()
        if S in seen:
            continue
        seen.add(S)
        viol = None
        x = S
        while x and viol is None:
            t = (x & -x).bit_length() - 1
            x &= x - 1
            for th in range(3):
                if not any(o & ~S == 0 for o in orb_masks[t][th]):
                    viol = (t, th)
                    break
        if viol is None:
            results.add(S)
            continue
        t, th = viol
        for o in orb_masks[t][th]:
            S2 = S | o
            if S2 not in seen:
                stack.append(S2)
    res = sorted(results, key=lambda v: bin(v).count("1"))
    minimal = []
    for a in res:
        if not any(b & ~a == 0 for b in minimal):
            minimal.append(a)
    return minimal, complete, len(seen)


def killed_search(k, ray_supports=None):
    """Minimale konsistente Mengen, die keinen Träger eines Kegelelements enthalten."""
    minimal, complete, states = minimal_consistent_sets(k)
    T = n_types(k)
    killed = []
    for a in minimal:
        if ray_supports is not None:
            has = any(r & ~a == 0 for r in ray_supports)
        else:
            has = bool(max_support(k, False, zero_mask=~int_to_mask(a, T)).any())
        if not has:
            killed.append(a)
    return {"k": k, "minimal_consistent_sets": len(minimal), "search_complete": complete,
            "states": states, "without_cone_element": len(killed),
            "method": "Extremstrahlen (exakt)" if ray_supports is not None else "LP"}, killed


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    out = {"seed": SEED, "by_k": []}
    examples = {}
    with Pool(8) as pool:
        for k, count in ((5, None), (6, 3000), (7, 3000), (8, 600)):
            T = n_types(k)
            if count is None:
                masks = list(range(1, 1 << T))
                how = "alle Mengen"
            else:
                masks = []
                for _ in range(count):
                    p = rng.uniform(0.35, 0.95)
                    m = rng.random(T) < p
                    masks.append(int(sum(1 << int(i) for i in np.flatnonzero(m))))
                how = "Zufallsmengen"
            t0 = time.time()
            res = pool.map(compare, [(k, b) for b in masks], chunksize=16)
            nonempty = [r for r in res if r[1] > 0]
            smaller = [r for r in nonempty if r[2] < r[1]]
            killed = [r for r in nonempty if r[2] == 0]
            out["by_k"].append({"k": k, "mode": how, "sets": len(masks),
                                "psi_nonempty": len(nonempty),
                                "support_smaller": len(smaller), "support_empty": len(killed)})
            print(f"k = {k}: {len(masks)} {how}, Psi nicht leer bei {len(nonempty)}, "
                  f"Träger kleiner als Psi bei {len(smaller)}, Träger leer bei {len(killed)} "
                  f"({time.time() - t0:.0f}s)", flush=True)
            if killed and "killed" not in examples:
                bits, a, b = min(killed, key=lambda r: r[1])
                examples["killed"] = (k, bits)
            if smaller and "smaller" not in examples:
                bits, a, b = min(smaller, key=lambda r: r[1])
                examples["smaller"] = (k, bits, a, b)
    out["examples"] = {}
    if "smaller" in examples:
        k, bits, a, b = examples["smaller"]
        types = ring_types(k)
        M = int_to_mask(bits, len(types))
        psi = largest_consistent_subset(k, M)
        supp = max_support(k, False, zero_mask=~psi)
        gap = psi & ~supp
        cert = farkas_certificate(k, psi, gap)
        info = {"k": k, "psi": ["".join(map(str, types[t])) for t in np.flatnonzero(psi)],
                "support": ["".join(map(str, types[t])) for t in np.flatnonzero(supp)],
                "excluded_by_cone": ["".join(map(str, types[t])) for t in np.flatnonzero(gap)],
                "certificate_found": cert is not None,
                "certificate_exact": bool(cert and cert[0])}
        if cert and cert[0]:
            info["certificate_denominator_bound"] = cert[2]
            info["certificate"] = {str(i): str(x) for i, x in enumerate(cert[1]) if x != 0}
        # Zweite Methode: Vereinigung der Träger aller Extremstrahlen innerhalb von Psi.
        try:
            rays = next(c for c in json.load(open("../results/v4_rays.json"))["cones"] if c["k"] == k)["ray_list"]
            union = np.zeros(len(types), dtype=bool)
            for r in rays:
                rs = np.array(r) != 0
                if not (rs & ~psi).any():
                    union |= rs
            info["rays_confirm_support"] = bool((union == supp).all())
        except StopIteration:
            info["rays_confirm_support"] = None
        out["examples"]["smaller"] = info
        print(f"Beispiel mit kleinerem Träger: k = {k}, |Psi| = {int(psi.sum())}, |Träger| = {int(supp.sum())}, "
              f"ausgeschlossen {info['excluded_by_cone']}, Zertifikat exakt: {info['certificate_exact']}, "
              f"Strahlen bestätigen: {info['rays_confirm_support']}")
    if "killed" in examples:
        k, bits = examples["killed"]
        types = ring_types(k)
        M = int_to_mask(bits, len(types))
        psi = largest_consistent_subset(k, M)
        # Zertifikat für die konsistente Menge selbst: kein Kegelelement mit Träger in Psi.
        cert = farkas_certificate(k, psi)
        info = {"k": k, "psi": ["".join(map(str, types[t])) for t in np.flatnonzero(psi)],
                "psi_size": int(psi.sum()),
                "certificate_found": cert is not None,
                "certificate_exact": bool(cert and cert[0])}
        if cert and cert[0]:
            lam = cert[1]
            info["certificate_nonzero_entries"] = sum(1 for x in lam if x != 0)
            info["certificate_denominator_bound"] = cert[2]
            info["certificate"] = {str(i): str(x) for i, x in enumerate(lam) if x != 0}
        out["examples"]["killed"] = info
        print(f"Beispiel mit leerem Träger: k = {k}, |Psi| = {info['psi_size']}, "
              f"Zertifikat exakt geprüft: {info['certificate_exact']}")
    out["minimal_consistent"] = []
    try:
        cones = {c["k"]: c for c in json.load(open("../results/v4_rays.json"))["cones"]}
    except FileNotFoundError:
        cones = {}
    for k in (4, 5, 6):
        t0 = time.time()
        supports = None
        if k in cones:
            supports = [sum(1 << i for i, x in enumerate(r) if x) for r in cones[k]["ray_list"]]
        res, killed = killed_search(k, supports)
        types = ring_types(k)
        if killed:
            res["example"] = ["".join(map(str, types[t])) for t in range(len(types)) if killed[0] >> t & 1]
            cert = farkas_certificate(k, int_to_mask(killed[0], len(types)))
            res["example_certificate_exact"] = bool(cert and cert[0])
        out["minimal_consistent"].append(res)
        print(f"k = {k}: {res['minimal_consistent_sets']} minimale konsistente Mengen "
              f"({'vollständig' if res['search_complete'] else 'Suche abgebrochen'}, {res['states']} Zustände), "
              f"davon {res['without_cone_element']} ohne Kegelelement ({res['method']}, "
              f"{time.time() - t0:.0f}s)", flush=True)
    with open("../results/v4_gap.json", "w") as f:
        json.dump(out, f, indent=1)
    print("geschrieben: results/v4_gap.json")
