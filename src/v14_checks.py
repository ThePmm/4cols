"""V14: Gegenproben.

1. Echte Triangulierungen mit grossen Graden erfüllen alle Gleichungen exakt,
   und ihre Modell-Ladung ist mindestens 12.
2. Der abgestumpfte Würfel ist in keinem Endzustand mit K >= 9 zulässig.
3. Ohne getypte grosse Naben kommen die Endwerte aus V12 heraus.
4. Schablonen für grosse Naben: Wo das Teilwort in einer echten Triangulierung
   vorkommt, ist die Scheibe dort D-reduzierbar (bei generischer Umgebung).
5. Alle Endzustände sind exakt nachgerechnet (primaler Punkt und duale Schranke).
6. Vergleich der Filter Ring - |S| <= 4 und <= 5 ab Ring 12.
7. Das LP über Zwillingsklassen hat dasselbe Optimum wie das volle LP.

Aufruf: python3 v14_checks.py [1 2 3 4 5 6 7]
Schreibt results/v14_checks.json (nur die gerechneten Teile werden ersetzt).
"""
from __future__ import annotations

import glob
import json
import os
import random
import re
import sys
import time
from fractions import Fraction
from math import lcm
from types import SimpleNamespace

import numpy as np

import fastred
import v12_frag
from triangulations import icosahedron
from v6_disks import disk_of
from v12_floor import truncated_cube_kis
from v12_frag import key_of_disk
from v12_model import BIG, cls_of
from v12_real import oriented_links
from v12_run import key_hash
from v14_model import BIG_DEGREES, UNTYPED_FROM, Model14
from v14_real import big_degree_triangulation, capped_antiprism, counts14, lp_vector, plant

SEED = 1400
OUT = "../results/v14_checks.json"
VARIANTS = ("own", "own4", "pub")


def sample_triangulations(rng, count):
    """Triangulierungen mit Minimalgrad 5 und gezielt erzeugten grossen Graden."""
    out = []
    while len(out) < count:
        n = rng.choice([30, 40, 60, 80, 120, 160])
        targets = [rng.choice([8, 8, 9, 9, 10, 11, 12, 13, 14, 16]) for _ in range(rng.randrange(1, 6))]
        out.append(big_degree_triangulation(n, targets, rng))
    return out


def check_real(model, rng, count=120):
    m = model.m
    at = np.ones(m.nT, dtype=bool)
    ap = np.ones(m.nP, dtype=bool)
    ball = {D: np.ones(len(model.reps[D]), dtype=bool) for D in model.big_degrees}
    lp = model.build(at, ap, ball)
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b))}
    tris = ([icosahedron(), truncated_cube_kis()] + [capped_antiprism(D) for D in (8, 9, 10, 11, 12, 13)]
            + sample_triangulations(rng, count))
    degs = {}
    typed = untyped = with_typed = with_untyped = 0
    min_charge = None
    rows_hit = np.zeros(lp["A"].shape[0], dtype=bool)
    for t in tris:
        x, xb, y, Z, _, _ = counts14(model, t)
        z = lp_vector(model, lp, pidx, x, xb, y, Z)
        r = lp["A"] @ z
        norm = r[lp["norm_row"]]
        r[lp["norm_row"]] = 0
        assert np.abs(r).max() == 0, "Gleichung verletzt"
        rows_hit |= np.asarray(np.abs(lp["A"]) @ z > 0).ravel()
        # Normierung: kleine Knoten zählen 1, grosse Knoten mit ihrem Grad.
        d = t.degrees()
        assert norm == sum(1 if k < BIG else k for k in d)
        charge = float(lp["c"] @ z)
        exact = sum(6 - k if k < UNTYPED_FROM else -Fraction(k, 2) for k in d)
        assert abs(charge - float(exact)) < 1e-9 and exact >= 12
        min_charge = charge if min_charge is None else min(min_charge, charge)
        for k in d:
            degs[k] = degs.get(k, 0) + 1
        nt = sum(1 for k in d if BIG <= k < UNTYPED_FROM)
        nu = sum(1 for k in d if k >= UNTYPED_FROM)
        typed += nt
        untyped += nu
        with_typed += nt > 0
        with_untyped += nu > 0
    out = {"triangulations": len(tris), "equations": int(lp["A"].shape[0]), "columns": int(lp["A"].shape[1]),
           "rows_touched": int(rows_hit.sum()),
           "degree_histogram": {str(k): degs[k] for k in sorted(degs)},
           "typed_big_vertices": typed, "untyped_big_vertices": untyped,
           "triangulations_with_typed": int(with_typed), "triangulations_with_untyped": int(with_untyped),
           "min_model_charge": min_charge}
    print(f"ok  1: {len(tris)} echte Triangulierungen erfüllen alle {lp['A'].shape[0]} Gleichungen exakt, "
          f"kleinste Modell-Ladung {min_charge}, {typed} getypte und {untyped} ungetypte grosse Knoten")
    return out


def states():
    for path in sorted(glob.glob("../results/v14_*_state_K*.npz"),
                       key=lambda p: (p.split("_state_")[0], int(re.search(r"K(\d+)", p).group(1)))):
        name = os.path.basename(path)[:-4]
        variant = name.split("_")[1]
        yield name, variant, int(re.search(r"K(\d+)", name).group(1)), np.load(path)


def check_cube(model):
    """Der abgestumpfte Würfel mit Achteck-Knoten braucht den Typ (8; 5^8)."""
    t = truncated_cube_kis()
    x, xb, y, Z, _, _ = counts14(model, t)
    assert set(xb) == {(8, model.big_index(8, (5,) * 8))} and not y
    ti = model.big_index(8, (5,) * 8)
    out = {}
    for name, variant, k, st in states():
        if variant == "nobig":
            continue
        allowed = bool(st["big8"][ti])
        small_ok = all(bool(st["at"][i]) for i in x)
        out[name] = {"type_8_5x8_allowed": allowed, "small_types_allowed": small_ok}
        assert k < 9 or not allowed, f"{name}: (8; 5,5,5,5,5,5,5,5) ist noch erlaubt"
    print(f"ok  2: Typ (8; 5,5,5,5,5,5,5,5) ist in allen {len(out)} Endzuständen verboten")
    return out


def check_nobig():
    out = {}
    for path in sorted(glob.glob("../results/v14_nobig_K*.json"), key=lambda p: int(re.search(r"K(\d+)", p).group(1))):
        k = int(re.search(r"K(\d+)", path).group(1))
        a = json.load(open(path))["final_optimum"]
        ref = f"../results/v12_fast_K{k}.json"
        if not os.path.exists(ref):
            continue
        b = json.load(open(ref))["final_optimum"]
        out[str(k)] = {"v14_nobig": a, "v12": b, "equal": abs(a - b) < 1e-9}
        assert abs(a - b) < 1e-9, (k, a, b)
    print(f"ok  3: ohne getypte grosse Naben stimmen {len(out)} Endwerte mit V12 überein: "
          + ", ".join(f"K={k}: {v['v14_nobig']:.6f}" for k, v in out.items()))
    return out


def occurrences(word, D, items):
    """Alle Lagen einer Schablone in einem Wort (Positionen in der Reihenfolge von items)."""
    seen = set()
    for mir in (1, -1):
        for r in range(D):
            if all(word[(mir * o + r) % D] == c for o, c in items):
                pos = tuple((mir * o + r) % D for o, _ in items)
                if frozenset(pos) not in seen:
                    seen.add(frozenset(pos))
                    yield pos


def check_templates(model, rng, count=1500):
    """Schablonen grosser Naben an echten Triangulierungen.

    Für jede Lage eines Teilworts wird die Scheibe aus der echten Triangulierung
    gebildet. Generisch heisst: Der Ring hat die Länge der Schablone. Dann muss
    der Schlüssel übereinstimmen, und fastred muss die echte Scheibe als
    D-reduzierbar bestätigen (ohne Rückgriff auf den Katalog). Schablonen, die
    aus den veröffentlichten Listen stammen, werden nur über den Schlüssel
    geprüft.

    Erste Phase: zufällige Triangulierungen mit grossen Graden. Zweite Phase für
    Schablonen ohne Vorkommen: Triangulierungen, in denen das Teilwort gezielt
    hergestellt wird (v14_real.plant)."""
    templates = {}
    for variant in VARIANTS:
        path = f"../results/v14_templates_{variant}.json"
        if not os.path.exists(path):
            continue
        for e in json.load(open(path)):
            key = (e["D"], e["hub_in"], tuple(tuple(x) for x in e["items"]))
            templates.setdefault(key, dict(e, variants=[]))["variants"].append(variant)
    by_D = {}
    for key in templates:
        by_D.setdefault(key[0], []).append(key)
    hits = {key: 0 for key in templates}
    stats = {"nongeneric": 0, "checked": 0, "direct": 0, "pub_only": 0}
    fastred.prepare(*range(4, 17))

    def scan(t, keys_by_D, hubs=None):
        links, otris = oriented_links(t)
        real = SimpleNamespace(tris=otris)
        for v in (range(t.n) if hubs is None else hubs):
            D = t.deg(v)
            if D not in keys_by_D:
                continue
            word = [cls_of(t.deg(u)) for u in links[v]]
            for key in keys_by_D[D]:
                if hits[key] >= 5:
                    continue
                _, hub_in, items = key
                info = templates[key]
                for pos in occurrences(word, D, items):
                    S = ([v] if hub_in else []) + [links[v][p] for p in pos]
                    d = disk_of(real, S)
                    if d is None or len(d[0]) != info["ring"]:
                        stats["nongeneric"] += 1
                        continue
                    dk = key_of_disk(*d)
                    assert dk is not None and key_hash(dk[0]) == info["key"], ("Scheibe weicht ab", key)
                    if info["source"] == "own":
                        assert fastred.check_disk(*d)["d_reducible"], ("nicht D-reduzierbar", key)
                        stats["direct"] += 1
                    else:
                        stats["pub_only"] += 1
                    hits[key] += 1
                    stats["checked"] += 1
                    break

    old = v12_frag.SHELLING
    v12_frag.SHELLING = "none"
    try:
        for t in [capped_antiprism(D) for D in BIG_DEGREES] + sample_triangulations(rng, count):
            scan(t, by_D)
        random_covered = sum(1 for v in hits.values() if v)
        planted = planted_failed = 0
        for key in [k for k, v in hits.items() if not v]:
            for _ in range(40):
                res = plant(key[0], key[2], rng)
                if res is None:
                    planted_failed += 1
                    continue
                planted += 1
                scan(res[0], {key[0]: [key]}, hubs=[res[1]])
                if hits[key]:
                    break
    finally:
        v12_frag.SHELLING = old
    covered = sum(1 for v in hits.values() if v)
    uncovered = [{"D": k[0], "hub_in": k[1], "items": [list(x) for x in k[2]], "ring": templates[k]["ring"]}
                 for k, v in hits.items() if not v]
    out = {"templates": len(templates), "templates_with_occurrence_random": random_covered,
           "templates_with_occurrence": covered, "occurrences_checked": stats["checked"],
           "d_reducible_confirmed_on_real_disk": stats["direct"], "published_key_only": stats["pub_only"],
           "nongeneric_skipped": stats["nongeneric"], "random_triangulations": count,
           "planted_triangulations": planted, "planting_failed": planted_failed, "uncovered": uncovered}
    print(f"ok  4: {covered} von {len(templates)} Schablonen in echten Triangulierungen geprüft "
          f"({random_covered} in zufälligen, {covered - random_covered} in gezielt erzeugten), "
          f"{stats['checked']} Lagen, {stats['direct']} direkt als D-reduzierbar bestätigt, "
          f"{stats['nongeneric']} nicht generische Lagen übersprungen")
    assert covered == len(templates), "Schablonen ohne geprüftes Vorkommen"
    return out


def exact_dual(lp, dual):
    """Exakte obere Schranke aus rationalisierten Dualwerten.

    Für jedes mu gilt Optimum <= mu·b + Summe über Spalten max(0, c_j - (A^T mu)_j) * u_j,
    wenn u_j eine obere Schranke für die Variable j ist. Wegen der Normierung
    ist jedes x und y höchstens 1 und jedes w höchstens 7 (Vielfachheit mal x).
    Die Dualwerte werden auf einen gemeinsamen Nenner L gebracht. Die
    reduzierten Kosten aller Spalten werden in ganzen Zahlen gerechnet
    (4 L c - 4 A^T n), in int64, solange L das zulässt, sonst mit ganzen Zahlen
    beliebiger Länge.
    Rückgabe: (mu·b, grösste reduzierte Kosten, exakte obere Schranke, Nenner)."""
    A = lp["A"].tocsr()
    Ai = A.astype(np.int64)
    assert (Ai != A).nnz == 0
    c4 = np.rint(4 * lp["c"]).astype(np.int64)
    assert np.abs(4 * lp["c"] - c4).max() == 0
    best = None
    for den in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8):
        mu = [Fraction(float(v)).limit_denominator(den) for v in dual]
        L = 1
        for f in mu:
            L = lcm(L, f.denominator)
        n = [int(f * L) for f in mu]
        if L <= 10 ** 12:
            rc = (c4 * L - 4 * (Ai.T @ np.array(n, dtype=np.int64))).tolist()
        else:
            acc = np.zeros(A.shape[1], dtype=object)
            for i, ni in enumerate(n):
                if ni:
                    lo, hi = Ai.indptr[i], Ai.indptr[i + 1]
                    acc[Ai.indices[lo:hi]] += ni * Ai.data[lo:hi].astype(object)
            rc = [int(c) * L - 4 * a for c, a in zip(c4.tolist(), acc.tolist())]
        worst = Fraction(max(rc), 4 * L)
        bound = mu[lp["norm_row"]]
        upper = bound + 7 * Fraction(sum(r for r in rc if r > 0), 4 * L)
        if best is None or upper < best[2]:
            best = (bound, worst, upper, den)
        if worst <= 0:
            break
    return best


def rows_exact(A, ze):
    """Exakte Zeilensummen A z für einen dünn besetzten rationalen Vektor."""
    rows = {}
    for j, v in ze.items():
        for t in range(A.indptr[j], A.indptr[j + 1]):
            r = int(A.indices[t])
            rows[r] = rows.get(r, 0) + int(round(A.data[t])) * v
    return rows


def exact_primal(model, st, typed):
    """Exakter zulässiger Punkt des vollen LP aus dem gespeicherten Endzustand.

    Die gespeicherten w sind aus dem LP über Zwillingsklassen zurückgeführt und
    deshalb Produkte. Rationalisiert wird die Lösung des kleinen LP (x, y, W,
    grosse Typen). Daraus entsteht w exakt nach der Formel aus Model14.build.
    Geprüft werden alle Gleichungen des vollen LP. Rückgabe: (Wert, Trägergrösse)."""
    m = model.m
    big = {D: st[f"big{D}"] for D in model.big_degrees} if typed else None
    yc = -0.5 if typed else -0.25
    lpa = model.build(st["at"], st["ap"], big, y_charge=yc, bb_sym=typed, aggregate=True)
    lp = model.build(st["at"], st["ap"], big, y_charge=yc, bb_sym=typed, aggregate=False)
    srow, inv, act = lpa["srow"], lpa["agg"]["inv"], lpa["agg"]["act"]
    pcols = lpa["pcols"]
    pa, pb = m.p_a[pcols], m.p_b[pcols]
    fac = np.where((srow[pa] == srow[pb]) & (pa != pb), 2.0, 1.0)
    W = np.bincount(inv, weights=st["w"][pcols] * fac, minlength=lpa["nw"])
    parts = [st["x"][lpa["tcols"]], st["y"], W]
    if typed:
        parts += [st[f"xb{D}"][lpa["bcols"][D]] for D in model.big_degrees]
    z = np.concatenate(parts)
    Aa = lpa["A"].tocsc()
    A = lp["A"].tocsc()
    nx, ny, nwa = lpa["nx"], lpa["ny"], lpa["nw"]
    for den in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8):
        ze = {int(j): Fraction(float(z[j])).limit_denominator(den) for j in np.flatnonzero(z > 1e-11)}
        rows = rows_exact(Aa, ze)
        norm = rows.pop(lpa["norm_row"], Fraction(0))
        if not (all(v == 0 for v in rows.values()) and norm > 0):
            continue
        # Exakte Rückführung auf das volle LP.
        xe = {j: v for j, v in ze.items() if j < nx}
        s = {}
        s_cls = {}
        for h in act:
            v = xe.get(int(lpa["t_new"][m.s_type[h]]))
            if v:
                s[int(h)] = int(m.s_mult[h]) * v
                s_cls[int(srow[h])] = s_cls.get(int(srow[h]), 0) + s[int(h)]
        full = {j: v for j, v in ze.items() if j < nx + ny}
        for j, v in ze.items():
            if j >= nx + ny + nwa:
                full[j - nwa + lp["nw"]] = v
        for t in np.flatnonzero(np.isin(inv, [j - nx - ny for j in ze if nx + ny <= j < nx + ny + nwa])):
            ha, hb = int(pa[t]), int(pb[t])
            if ha in s and hb in s:
                Wv = ze[nx + ny + int(inv[t])]
                full[nx + ny + int(t)] = Wv * s[ha] * s[hb] / (s_cls[int(srow[ha])] * s_cls[int(srow[hb])])
        rows = rows_exact(A, full)
        norm2 = rows.pop(lp["norm_row"], Fraction(0))
        assert norm2 == norm and all(v == 0 for v in rows.values()), "Rückführung verletzt eine Gleichung"
        charge = sum(Fraction(float(lp["c"][j])).limit_denominator(4) * v for j, v in full.items()) / norm
        return charge, len(full), lp
    return None, None, lp


def check_final_states(model):
    out = {}
    for name, variant, k, st in states():
        typed = variant != "nobig"
        value, support, lp = exact_primal(model, st, typed)
        bound, worst, upper, den = exact_dual(lp, st["dual"])
        certified = value is not None and worst <= 0 and value == bound
        assert value is not None and value <= upper and float(upper - value) < 1e-9, name
        out[name] = {"primal_value": str(value), "primal_float": float(value),
                     "support": support, "dual_bound": str(bound), "dual_worst_reduced_cost": float(worst),
                     "upper_bound_minus_value": float(upper - value),
                     "dual_denominator": den, "optimum_certified": bool(certified),
                     "columns": int(lp["A"].shape[1]), "rows": int(lp["A"].shape[0])}
        print(f"ok  5: {name}: exakter Wert {value}, exakte obere Schranke Wert + {float(upper - value):.1e}"
              f"{'' if certified else ' (duale Rationalisierung nicht exakt zulässig)'}, {lp['A'].shape[1]} Spalten")
    return out


def check_aggregation(model):
    """Das LP über Zwillingsklassen hat dasselbe Optimum wie das volle LP."""
    out = {}
    for name in ("v14_own_state_K9", "v14_own_state_K11", "v14_nobig_state_K11", "v14_nobig_state_K16"):
        path = f"../results/{name}.npz"
        if not os.path.exists(path):
            continue
        st = np.load(path)
        typed = "_nobig_" not in name
        big = {D: st[f"big{D}"] for D in model.big_degrees} if typed else None
        yc = -0.5 if typed else -0.25
        t0 = time.time()
        full = model.solve(st["at"], st["ap"], big, y_charge=yc, bb_sym=typed, aggregate=False)
        t1 = time.time()
        small = model.solve(st["at"], st["ap"], big, y_charge=yc, bb_sym=typed, aggregate=True)
        t2 = time.time()
        assert abs(full["opt"] - small["opt"]) < 1e-9, (name, full["opt"], small["opt"])
        lp = full["lp"]
        parts = [small["x"][lp["tcols"]], small["y"], small["w"][lp["pcols"]]]
        if typed:
            parts += [small["xb"][D][lp["bcols"][D]] for D in model.big_degrees]
        z = np.concatenate(parts)
        resid = float(np.abs(lp["A"] @ z - lp["b"]).max())
        rc = float((lp["c"] - lp["A"].T @ small["dual"]).max())
        assert resid < 1e-9 and rc < 1e-9
        out[name] = {"full_optimum": float(full["opt"]), "aggregated_optimum": float(small["opt"]),
                     "full_columns": int(lp["A"].shape[1]), "full_rows": int(lp["A"].shape[0]),
                     "aggregated_columns": int(small["lp"]["A"].shape[1]), "aggregated_rows": int(small["lp"]["A"].shape[0]),
                     "lifted_primal_residual": resid, "lifted_dual_max_reduced_cost": rc,
                     "full_seconds": round(t1 - t0, 1), "aggregated_seconds": round(t2 - t1, 1)}
        print(f"ok  7: {name}: volles LP {full['opt']:.9f} ({lp['A'].shape[1]} Spalten), "
              f"über Zwillingsklassen {small['opt']:.9f} ({small['lp']['A'].shape[1]} Spalten)")
    return out


def check_filter():
    out = {}
    for path in sorted(glob.glob("../results/v14_own_K*.json"), key=lambda p: int(re.search(r"K(\d+)", p).group(1))):
        k = int(re.search(r"K(\d+)", path).group(1))
        other = f"../results/v14_own4_K{k}.json"
        if not os.path.exists(other):
            continue
        a = json.load(open(path))
        b = json.load(open(other))
        out[str(k)] = {"diff5_from_ring12": a["final_optimum"], "diff4": b["final_optimum"],
                       "equal": abs(a["final_optimum"] - b["final_optimum"]) < 1e-9,
                       "big_templates_diff5": a["big_templates"], "big_templates_diff4": b["big_templates"],
                       "allowed_diff5": a["allowed"], "allowed_diff4": b["allowed"]}
    print("ok  6: Filtervergleich: " + ", ".join(
        f"K={k}: {v['diff5_from_ring12']:.6f} / {v['diff4']:.6f}" for k, v in out.items()))
    return out


def main():
    which = [int(a) for a in sys.argv[1:]] or [1, 2, 3, 4, 5, 6, 7]
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    model = Model14()
    if 1 in which:
        res["real"] = check_real(model, random.Random(SEED))
    if 2 in which:
        res["cube"] = check_cube(model)
    if 3 in which:
        res["nobig"] = check_nobig()
    if 4 in which:
        res["templates"] = check_templates(model, random.Random(SEED + 4))
    if 5 in which:
        res["final_states"] = check_final_states(model)
    if 6 in which:
        res["filter"] = check_filter()
    if 7 in which:
        res["aggregation"] = check_aggregation(model)
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
