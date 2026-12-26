"""V15: Gegenproben.

1. Echte Triangulierungen (auch mit grossen Knoten): Annahmen des Modells an jeder
   Ecke, alle Gleichungen der Fluss-Form mit bedingten Kopien exakt, Ladung mindestens 12.
2. Ohne Kopplung kommt der Wert von V14 heraus.
3. Die Träger der Endlösungen von V14 sind in Stufe a und b unzulässig oder haben
   einen kleineren Wert. Die Triangulierung mit 42 Knoten aus V14 ist für K <= 11
   zulässig und hat den Wert 1/7.
4. Endzustände: Das LP wird neu aufgebaut und gelöst. Ein rationaler Punkt ist
   exakt zulässig, und die duale Lösung liefert eine exakte obere Schranke über
   alle Spalten einschliesslich aller erlaubten grossen Typen.
5. Stern-Schablonen aus Stufe c an echten Triangulierungen.

Aufruf: python3 v15_checks.py [1 2 3 4 5] [--workers N]
Schreibt results/v15_checks.json (nur die gerechneten Teile werden ersetzt).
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

import numpy as np

from triangulations import Triangulation, icosahedron, random_min5
from v12_floor import truncated_cube_kis
from v12_model import BIG
from v14_real import big_degree_triangulation, capped_antiprism
from v15_model import ROW_NORM, TOL, Model15
from v14_checks import rows_exact
from v15_real import check_conventions, lp_point, stars

SEED = 1500
OUT = "../results/v15_checks.json"
KS = (9, 10, 11, 12, 14, 16)


def t42():
    e = json.load(open("../results/v14_bigonly.json"))["own_K9"]
    t = Triangulation(e["realisation_n"], [tuple(x) for x in e["realisation_triangles"]])
    t.check()
    return t


def real_cases(rng, count):
    cases = [("Ikosaeder", icosahedron()), ("abgestumpfter Würfel", truncated_cube_kis()), ("42 Knoten aus V14", t42())]
    cases += [(f"Antiprisma {D}", capped_antiprism(D)) for D in (6, 7, 8, 12)]
    while len(cases) < count:
        n = rng.choice([14, 16, 20, 24, 30, 40, 60])
        if rng.random() < 0.5:
            t = random_min5(n, rng)
        else:
            t = big_degree_triangulation(max(n, 30), [rng.choice([8, 9, 10, 11, 12, 13])
                                                     for _ in range(rng.randrange(1, 4))], rng)
        cases.append((f"zufällig n={t.n}", t))
    return cases


def check_real(count=40):
    rng = random.Random(SEED)
    cases = real_cases(rng, count)
    base = np.load("../results/v14_own_state_K9.npz")
    out = {}
    for mode in ("a", "b"):
        M = Model15(mode)
        m = M.m
        pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b))}
        big = {D: np.ones(len(M.reps[D]), dtype=bool) for D in M.big_degrees}
        corners = copies = arcs = with_big = 0
        min_charge = None
        for name, t in cases:
            star_list, info, links = stars(M, t)
            corners += check_conventions(M, t, star_list, info)
            types = sorted({ti for _, ti, _, _ in star_list})
            pairs = set()
            for v, ti, nb, partners in star_list:
                p = m.t_period[ti]
                for i, hp in enumerate(partners):
                    if hp >= 0:
                        h = int(M.t_base[ti] + i % p)
                        pairs.add(pidx[(min(h, hp), max(h, hp))])
            # Verbotsmenge des Endzustands K = 9 aus V14, aber mit allen Typen und Paarmustern dieser Triangulierung.
            at = base["at"].copy()
            ap = base["ap"].copy()
            at[types] = True
            ap[sorted(pairs)] = True
            fine = M.no_big.copy()
            fine[types] = True
            flagged = {ti for ti in types if M.no_big[ti]}
            lp = M.build_flow(at, ap, big, mode=mode, fine=fine, flagged=flagged)
            z = lp_point(M, lp, t, star_list, info, links)
            r = lp["A"] @ z
            norm = r[lp["r0_tail"] + ROW_NORM]
            r[lp["r0_tail"] + ROW_NORM] = 0
            assert np.abs(r).max() == 0, (name, mode, float(np.abs(r).max()))
            assert (z <= lp["ub"]).all()
            degs = t.degrees()
            assert norm == sum(1 if d < BIG else d for d in degs)
            charge = float(lp["c"] @ z)
            assert charge >= 12 - 1e-9, (name, charge)
            min_charge = charge if min_charge is None else min(min_charge, charge)
            copies += int(z[lp["n1"] - lp["n_copy"]:lp["n1"]].sum() > 0)
            arcs += lp["n_arc"] > 0
            with_big += max(degs) >= BIG
        out[mode] = {"triangulations": len(cases), "corners_checked": corners, "with_big_vertices": int(with_big),
                     "with_conditional_copies": int(copies), "with_arc_columns": int(arcs), "min_model_charge": min_charge}
        print(f"ok  1 ({mode}): {len(cases)} echte Triangulierungen erfüllen alle Gleichungen exakt, {corners} Ecken geprüft, "
              f"{with_big} mit grossen Knoten, {copies} mit bedingten Kopien, kleinste Ladung {min_charge}", flush=True)
    return out


def _none_value(args):
    variant, k = args
    st = np.load(f"../results/v14_{variant}_state_K{k}.npz")
    M = MODELS["none"]
    M.reset()
    big = {D: st[f"big{D}"] for D in M.big_degrees}
    sol = M.solve(st["at"], st["ap"], big)
    return variant, k, float(sol["opt"]), int(sol["passes"])


def check_none(pool):
    """Ohne Kopplung ist die Fluss-Form das Modell aus V14."""
    out = {}
    for variant, k, val, passes in pool.map(_none_value, [(v, k) for v in ("own", "pub") for k in KS], chunksize=1):
        ref = json.load(open(f"../results/v14_{variant}_K{k}.json"))["final_optimum"]
        assert abs(val - ref) < 1e-9, (variant, k, val, ref)
        out[f"{variant}_K{k}"] = {"v15_without_coupling": val, "v14": ref, "lp_passes": passes}
    print("ok  2: ohne Kopplung liefert die Fluss-Form in 12 Endzuständen den Wert aus V14 "
          f"(grösste Abweichung {max(abs(v['v15_without_coupling'] - v['v14']) for v in out.values()):.1e})", flush=True)
    return out


def _support_value(args):
    variant, k, mode = args
    M = MODELS[mode]
    m = M.m
    M.reset()
    M.y_zero = True
    st = np.load(f"../results/v14_{variant}_state_K{k}.npz")
    at = st["x"] > TOL
    ap = (st["w"] > TOL) & at[m.s_type[m.p_a]] & at[m.s_type[m.p_b]]
    at, ap = m.propagate(at, ap)
    try:
        val = float(M.solve(at, ap, None)["opt"]) if at.any() else None
    except RuntimeError:
        val = None
    finally:
        M.y_zero = False
    return variant, k, mode, val, int((st["x"] > TOL).sum())


def check_v14_supports():
    """Die Träger der Endlösungen von V14, eingeschränkt auf ihre Typen und Paarmuster."""
    out = {}
    jobs = [(v, k, mode) for v in ("own", "pub") for k in KS for mode in ("a", "b")]
    for variant, k, mode, val, nt in map(_support_value, jobs):
        ref = json.load(open(f"../results/v14_{variant}_K{k}.json"))["final_optimum"]
        assert val is None or val < ref - 1e-7, (variant, k, mode, val, ref)
        out.setdefault(f"{variant}_K{k}", {"v14": ref, "support_types": nt})[mode] = val
    for name, e in out.items():
        print(f"ok  3: Träger von V14 {name} ({e['support_types']} Typen, Wert {e['v14']:.6f}): "
              + ", ".join(f"Stufe {mode} " + ("unzulässig" if e[mode] is None else f"{e[mode]:.6f}") for mode in ("a", "b")),
              flush=True)
    return out


def check_t42():
    """Die Triangulierung mit 42 Knoten aus V14 in den Endzuständen von V15."""
    t = t42()
    out = {}
    for mode in ("a", "b"):
        M = MODELS[mode]
        m = M.m
        pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b))}
        star_list, info, links = stars(M, t)
        types = sorted({ti for _, ti, _, _ in star_list})
        pairs = set()
        for v, ti, nb, partners in star_list:
            p = m.t_period[ti]
            for i, hp in enumerate(partners):
                if hp >= 0:
                    h = int(M.t_base[ti] + i % p)
                    pairs.add(pidx[(min(h, hp), max(h, hp))])
        pairs = sorted(pairs)
        bigs = [(t.deg(v), M.big_index(t.deg(v), [min(t.deg(u), BIG) for u in links[v]]))
                for v in range(t.n) if t.deg(v) >= BIG]
        for variant in ("own", "pub"):
            for k in KS:
                st = np.load(f"../results/v15_{mode}_{variant}_state_K{k}.npz")
                allowed = bool(st["at"][types].all() and st["ap"][pairs].all()
                               and all(st[f"big{D}"][ti] for D, ti in bigs))
                entry = {"allowed": allowed}
                if allowed:
                    big = {D: st[f"big{D}"] for D in M.big_degrees}
                    fine = st["fine"].copy()
                    fine[types] = True
                    lp = M.build_flow(st["at"], st["ap"], big, mode=mode, fine=fine, flagged=set(st["flagged"].tolist()))
                    z = lp_point(M, lp, t, star_list, info, links)
                    r = lp["A"] @ z
                    norm = r[lp["r0_tail"] + ROW_NORM]
                    r[lp["r0_tail"] + ROW_NORM] = 0
                    assert np.abs(r).max() == 0 and (z <= lp["ub"]).all()
                    value = Fraction(int(round(float(lp["c"] @ z))), int(norm))
                    assert value == Fraction(1, 7)
                    opt = json.load(open(f"../results/v15_{mode}_{variant}_K{k}.json"))["final_optimum"]
                    assert opt >= 1 / 7 - 1e-9
                    entry.update({"value": str(value), "optimum": opt})
                out[f"{mode}_{variant}_K{k}"] = entry
                if variant == "own" and k <= 11:
                    assert allowed, (mode, variant, k)
    ok = sorted(name for name, e in out.items() if e["allowed"])
    print(f"ok  3: Die Triangulierung mit 42 Knoten ist zulässig mit Wert 1/7 in: {', '.join(ok)}", flush=True)
    return out


def exact_upper(A, c, norm_row, dual, bits=44):
    """Exakte obere Schranke aus Dualwerten, gerundet auf Vielfache von 2^-bits.

    Für jedes mu gilt Optimum <= mu·b + Summe über Spalten max(0, c_j - (A^T mu)_j) * u_j.
    Wegen der Normierung ist jede Variable höchstens 7. Mit dem gemeinsamen Nenner
    2^bits bleiben alle Grössen in int64. Die Rechnung mit einem gemeinsamen Nenner aus
    rationalisierten Dualwerten (v14_checks.exact_dual) braucht bei über einer Million
    Spalten ganze Zahlen mit Tausenden Stellen je Spalte und damit zweistellige GB.
    Rückgabe: (mu·b, grösste reduzierte Kosten, obere Schranke) als Brüche."""
    Ai = A.astype(np.int64).tocsc()
    assert abs(Ai - A).max() == 0
    L = 1 << bits
    n = np.rint(np.asarray(dual) * L).astype(np.int64)
    c4 = np.rint(4 * c).astype(np.int64)
    assert np.abs(4 * c - c4).max() == 0
    colsum = int(abs(Ai).sum(axis=0).max())
    assert 4 * colsum * int(np.abs(n).max()) + 4 * int(np.abs(c4).max()) * L < 2 ** 62, "Überlauf in int64"
    rc = c4 * L - 4 * (Ai.T @ n)
    pos = sum(int(v) for v in rc[rc > 0])
    bound = Fraction(int(n[norm_row]), L)
    return bound, Fraction(int(rc.max()), 4 * L), bound + 7 * Fraction(pos, 4 * L)


def _final_state(args):
    mode, variant, k = args
    M = MODELS[mode]
    name = f"{mode}_{variant}_K{k}"
    st = np.load(f"../results/v15_{mode}_{variant}_state_K{k}.npz")
    big = {D: st[f"big{D}"] for D in M.big_degrees}
    fine = st["fine"]
    flagged = set(st["flagged"].tolist()) if mode == "b" else set()
    master = {D: st[f"master_big{D}"] & big[D] for D in M.big_degrees}
    t0 = time.time()
    sol = M.solve_flow(st["at"], st["ap"], master, mode=mode, fine=fine, flagged=flagged)
    lp = sol["lp"]
    stored = json.load(open(f"../results/v15_{mode}_{variant}_K{k}.json"))["final_optimum"]
    assert abs(sol["opt"] - stored) < 1e-8, (name, sol["opt"], stored)
    # Träger: nur verfeinerte Typen, und in Stufe b zerfällt jeder Fluss in Sterne mit einem Umlauf.
    sup = np.flatnonzero(sol["x"] > TOL)
    assert fine[sup].all(), name
    undecomposed = 0
    if mode == "b":
        for ti in sup:
            if M.no_big[ti] and int(ti) not in flagged:
                mass, _ = M.decompose(sol["S"], int(ti), sol["flow"])
                undecomposed += mass < sol["x"][ti] - 1e-8
    assert undecomposed == 0, name
    # Exakter zulässiger Punkt des gelösten LP.
    A = lp["A"].tocsc()
    norm_row = lp["r0_tail"] + ROW_NORM
    z = np.maximum(sol["raw"], 0.0)
    value = None
    for den in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8, 10 ** 10):
        ze = {int(j): Fraction(float(z[j])).limit_denominator(den) for j in np.flatnonzero(z > 1e-11)}
        rows = rows_exact(A, ze)
        norm = rows.pop(norm_row, Fraction(0))
        if all(v == 0 for v in rows.values()) and norm > 0 and all(lp["ub"][j] > 0 for j in ze):
            value = sum(Fraction(float(lp["c"][j])).limit_denominator(4) * v for j, v in ze.items()) / norm
            break
    # Exakte obere Schranke über alle Spalten, auch über die grossen Typen ausserhalb des gelösten LP.
    full = M.build_flow(st["at"], st["ap"], big, mode=mode, fine=fine, flagged=flagged)
    assert full["A"].shape[0] == lp["A"].shape[0]
    keep = np.flatnonzero(full["ub"] > 0)          # gesperrte Spalten sind auf 0 fixiert
    bound, worst, upper = exact_upper(full["A"][:, keep], full["c"][keep], norm_row, sol["dual"])
    return name, {"optimum_float": float(sol["opt"]), "primal_exact": None if value is None else str(value),
                  "primal_denominator": None if value is None else den,
                  "dual_bound": str(bound), "dual_bound_float": float(bound),
                  "dual_worst_reduced_cost": float(worst), "upper_bound_float": float(upper),
                  "gap": float(upper - (value if value is not None else Fraction(float(sol["opt"])))),
                  "rows": int(full["A"].shape[0]), "columns": int(full["A"].shape[1]),
                  "refined_types": int(fine.sum()), "types_with_copies": len(flagged),
                  "seconds": round(time.time() - t0, 1)}


def check_final_states(pool, out, save):
    """Rechnet die Endzustände, die in out noch fehlen, und sichert nach jedem Fall."""
    jobs = [(mode, v, k) for k in (16, 12, 9, 14, 11, 10) for mode in ("a", "b") for v in ("own", "pub")
            if os.path.exists(f"../results/v15_{mode}_{v}_state_K{k}.npz") and f"{mode}_{v}_K{k}" not in out]
    for name, e in pool.imap_unordered(_final_state, jobs, chunksize=1):
        out[name] = e
        save()
        print(f"ok  4: {name}: Wert {e['primal_exact'] or e['optimum_float']}, exakte obere Schranke Wert + {e['gap']:.1e}, "
              f"{e['columns']} Spalten, {e['seconds']} s", flush=True)
    assert all(e["gap"] < 1e-6 for e in out.values())


def doubled(frag):
    """Geschlossene Triangulierung aus zwei Kopien eines Fragments, am Rand verklebt.
    Rückgabe: (Triangulierung, Abbildung der Fragmentknoten) oder None, wenn das Ergebnis
    kein einfacher Graph ist."""
    cnt = {}
    for a, b, c in frag.tris:
        for e in ((a, b), (b, c), (a, c)):
            e = (min(e), max(e))
            cnt[e] = cnt.get(e, 0) + 1
    assert max(cnt.values()) <= 2
    rim = {v for e, k in cnt.items() if k == 1 for v in e}
    used = sorted({v for t in frag.tris for v in t})
    first = {v: i for i, v in enumerate(used)}
    second = dict(first)
    n = len(used)
    for v in used:
        if v not in rim:
            second[v] = n
            n += 1
    tris = [(first[a], first[b], first[c]) for a, b, c in frag.tris]
    if rim:
        tris += [(second[c], second[b], second[a]) for a, b, c in frag.tris]
    try:
        t = Triangulation(n, tris)
        t.check()
    except Exception:
        return None
    return t, first


def real_positions(t, links, v, nb):
    """Lagen eines Sterns in einer echten Triangulierung: Lage -> Knoten."""
    d = len(nb)
    real = {("u",): v}
    for i, u in enumerate(nb):
        real[("v", i)] = u
    for i, u in enumerate(nb):
        if t.deg(u) >= BIG:
            continue
        lk = list(links[u])
        a = lk.index(v)
        rot = lk[a:] + lk[:a]
        if rot[1] != nb[i - 1]:
            rot = [rot[0]] + rot[1:][::-1]
        assert rot[1] == nb[i - 1] and rot[-1] == nb[(i + 1) % d]
        real[("w", (i - 1) % d)] = rot[2]
        real[("w", i)] = rot[-2]
        for k in range(3, len(rot) - 2):
            real[("p", i, k - 3)] = rot[k]
    return real


def check_star_templates(count=400):
    """Stern-Schablonen an echten Triangulierungen.

    Teil 1: Für jede Schablone wird das Fragment ihres Ursprungssterns verdoppelt. In
    dieser Triangulierung haben die Knoten von S die Grade der Schablone. Die Scheibe
    von S muss den Schlüssel der Schablone haben. Bei Funden des eigenen Orakels
    bestätigt fastred die Scheibe direkt als D-reduzierbar, bei Funden aus den Listen
    muss der Schlüssel in den Listen stehen.
    Teil 2: In zufälligen Triangulierungen werden alle Sterne gegen alle Schablonen
    geprüft. Passt eine Schablone und liegt die Scheibe generisch, dann gilt dieselbe
    Prüfung an der echten Scheibe."""
    import fastred
    import v12_frag
    import v15_star
    from types import SimpleNamespace
    from v6_disks import disk_of
    from v12_frag import key_of_disk
    from v12_real import oriented_links
    from v12_run import key_hash, load_published
    from v15_star import placements, star_classes, star_fragment
    M = MODELS["b"]
    fastred.prepare(*range(4, 17))
    pub = load_published()
    templates = {}
    # Nur die Läufe auf dem Träger von Stufe b (v15_c_...). Die Läufe auf grösseren Typmengen
    # erzeugen mehrere tausend Schablonen, deren direkte Prüfung zu lange dauert.
    for path in sorted(glob.glob("../results/v15_c_*_K*.json")):
        for e in json.load(open(path)).get("templates", []):
            if "origin_type" not in e:
                continue
            cond = {tuple(q): v for q, v in e["cond"]}
            sig = (e["d"], frozenset(cond.items()), e["key"])
            templates.setdefault(sig, {"d": e["d"], "cond": cond, "S": tuple(tuple(q) for q in e["S"]), "key": e["key"],
                                       "ring": e["ring"], "source": e["source"],
                                       "origin": (e["origin_type"], tuple(e["origin_star"]))})
    tpls = list(templates.values())

    def key_of(dsk):
        old = v12_frag.SHELLING
        v12_frag.SHELLING = "none"
        try:
            dk = key_of_disk(*dsk)
        finally:
            v12_frag.SHELLING = old
        return None if dk is None else key_hash(dk[0])

    def confirm(tpl, dsk):
        assert key_of(dsk) == tpl["key"], ("Scheibe weicht ab", tpl["S"])
        if tpl["source"] == "own":
            assert fastred.check_disk(*dsk)["d_reducible"], ("nicht D-reduzierbar", tpl["S"])
            return "direct"
        assert tpl["key"] in pub, ("Schlüssel nicht in den Listen", tpl["S"])
        return "published"

    stats = {"templates": len(tpls), "doubled": 0, "not_simple": 0, "direct": 0, "published": 0}
    for tpl in tpls:
        ti, star = tpl["origin"]
        frag, pos = star_fragment(M, ti, star)
        inv = {q: v for v, q in pos.items()}
        res = doubled(frag)
        if res is None:
            stats["not_simple"] += 1
            continue
        t, lab = res
        S = [lab[inv[q]] for q in tpl["S"]]
        assert all(t.deg(v) == tpl["cond"][q] for v, q in zip(S, tpl["S"]))
        _, otris = oriented_links(t)
        dsk = disk_of(SimpleNamespace(tris=otris), S)
        assert dsk is not None and len(dsk[0]) == tpl["ring"]
        stats[confirm(tpl, dsk)] += 1
        stats["doubled"] += 1
    # Teil 2: zufällige Triangulierungen.
    rng = random.Random(SEED + 5)
    by_d = {}
    for tpl in tpls:
        by_d.setdefault(tpl["d"], []).append(tpl)
    nat = {"triangulations": 0, "stars": 0, "matches": 0, "generic": 0, "templates_hit": set(),
           "t42_matches": 0, "t42_generic": 0, "t42_rings": []}
    # Die Triangulierung mit 42 Knoten aus V14 steht am Anfang. Ihre Treffer werden getrennt gezählt.
    for trial in range(count + 1):
        t = t42() if trial == 0 else random_min5(rng.choice([20, 30, 40, 60]), rng)
        nat["triangulations"] += 1
        star_list, info, links = stars(M, t)
        _, otris = oriented_links(t)
        real = SimpleNamespace(tris=otris)
        for v, ti, nb, partners in star_list:
            nat["stars"] += 1
            classes = None
            for j, tpl in enumerate(by_d.get(len(nb), ())):
                if classes is None:
                    classes = star_classes(M, ti, tuple(partners))
                for cond, lagen in placements(tpl):
                    if any(classes.get(q) != c for q, c in cond.items()):
                        continue
                    nat["matches"] += 1
                    nat["t42_matches"] += trial == 0
                    rp = real_positions(t, links, v, nb)
                    S = [rp[q] for q in lagen]
                    dsk = disk_of(real, S) if len(set(S)) == len(S) else None
                    if dsk is None or len(dsk[0]) != tpl["ring"]:
                        continue
                    confirm(tpl, dsk)
                    nat["generic"] += 1
                    nat["templates_hit"].add((len(nb), j))
                    if trial == 0:
                        nat["t42_generic"] += 1
                        nat["t42_rings"].append(tpl["ring"])
    nat["templates_hit"] = len(nat["templates_hit"])
    nat["t42_rings"] = sorted(set(nat["t42_rings"]))
    stats["random"] = nat
    print(f"ok  5: {stats['templates']} Stern-Schablonen, {stats['doubled']} in verdoppelten Fragmenten geprüft "
          f"({stats['direct']} direkt als D-reduzierbar bestätigt, {stats['published']} über die Listen), "
          f"{stats['not_simple']} ohne einfache Verdopplung. Echte Triangulierungen: {nat['triangulations']} mit "
          f"{nat['stars']} Sternen, {nat['matches']} passende Lagen, {nat['generic']} generisch und bestätigt. "
          f"Davon in der Triangulierung mit 42 Knoten: {nat['t42_matches']} passende Lagen, {nat['t42_generic']} bestätigt, "
          f"Ringe {nat['t42_rings']}", flush=True)
    return stats


MODELS = {}


def main():
    """Aufruf: python3 v15_checks.py [1 2 3 4] [--workers N] [--only FALL].
    Probe 4 baut je Fall zwei volle LP auf. Jeder Fall läuft in einem frischen Prozess
    (maxtasksperchild=1). --only rechnet einen einzelnen Fall von Probe 4, zum Beispiel
    b_own_K16, und schreibt nichts (für die Speichermessung)."""
    import multiprocessing as mp
    args = sys.argv[1:]
    workers = 1
    if "--workers" in args:
        i = args.index("--workers")
        workers = int(args[i + 1])
        del args[i:i + 2]
    if "--only" in args:
        mode, variant, k = args[args.index("--only") + 1].split("_")
        MODELS[mode] = Model15(mode)
        print(_final_state((mode, variant, int(k[1:]))))
        return
    which = [int(a) for a in args] or [1, 2, 3, 4]
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}

    def save():
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)

    if 1 in which:
        res["real"] = check_real()
        save()
    if set(which) & {2, 3, 4}:
        MODELS["none"] = Model15("none", method="highs-ds")
        MODELS["a"] = Model15("a")
        MODELS["b"] = Model15("b")
    if 2 in which:
        with mp.get_context("fork").Pool(workers, maxtasksperchild=1) as pool:
            res["without_coupling"] = check_none(pool)
        save()
    if 3 in which:
        res["v14_supports"] = check_v14_supports()
        res["t42"] = check_t42()
        save()
    if 5 in which:
        MODELS.setdefault("b", Model15("b"))
        res["star_templates"] = check_star_templates()
        save()
    if 4 in which:
        res.setdefault("final_states", {})
        with mp.get_context("fork").Pool(workers, maxtasksperchild=1) as pool:
            check_final_states(pool, res["final_states"], save)
        save()


if __name__ == "__main__":
    main()
