"""V5: Unvermeidbarkeit als lineares Programm. Führt alle Schritte aus und
schreibt results/v5_results.json.

Aufruf: python3 v5_run.py
"""
from __future__ import annotations

from fractions import Fraction
import json
import multiprocessing as mp
import random
import time

import numpy as np

from triangulations import icosahedron, random_min5
from v5_model import Model, fan_reducible, fan_ring_size, fans_of_type

SEED = 5
K_MAX = (6, 7, 8, 9)
SAMPLE_N = (14, 16, 20, 24, 30, 40, 50, 60, 80, 100, 140, 200)
SAMPLES_PER_N = 20
WIDE_N = (14, 16, 18, 20, 22, 24, 26, 28, 30, 34, 38, 42, 50, 60)
WIDE_PER_N = 300


def frac(x):
    return str(Fraction(x)) if not isinstance(x, str) else x


def support(model, x, tol=1e-9):
    idx = [j for j in range(model.ncols) if x[j] > tol]
    idx.sort(key=lambda j: -x[j])
    return [{"label": model.label(j), "weight": float(x[j]), **model.describe(j)} for j in idx]


def edge_rule(model, amount, sources, sinks):
    """Regel: Jeder Knoten einer Quellklasse gibt `amount` an jeden Nachbarn einer Zielklasse."""
    mu = {}
    for i, r in enumerate(model.rows):
        if r[0] == "edge" and r[1] in sources and r[2] in sinks:
            mu[i] = Fraction(amount)
    return mu


def rule_interval(model, forbidden, sources, sinks):
    """Zulässiges Intervall für w in der Regel «Quelle gibt w an jede Senke», exakt."""
    unit = edge_rule(model, 1, sources, sinks)
    fb = set(forbidden)
    lo, hi = None, None
    feasible = True
    for j in range(model.ncols):
        if j in fb:
            continue
        nj = sum(Fraction(v) * unit.get(r, 0) for r, v in model.col_entries[j].items())
        cj = model.charge[j]
        if nj > 0:
            b = cj / nj
            lo = b if lo is None or b > lo else lo
        elif nj < 0:
            b = cj / nj
            hi = b if hi is None or b < hi else hi
        elif cj > 0:
            feasible = False
    return feasible, lo, hi


def real_samples(model, rng):
    """Zählvektoren echter Triangulierungen samt exakter Prüfung der Gleichungen."""
    out = []
    tris = [icosahedron()]
    for n in SAMPLE_N:
        for _ in range(SAMPLES_PER_N):
            tris.append(random_min5(n, rng))
    for t in tris:
        z = model.stats(t)
        ok, charge = model.check_point(z)
        euler = sum(6 - d for d in t.degrees())
        assert ok, "Konsistenzgleichung verletzt"
        assert euler == 12
        assert charge >= 12, charge
        out.append({"n": t.n, "z": z, "charge": charge})
    return out


def wide_samples(model, rng):
    """Grössere Stichprobe kleiner Triangulierungen, nur Typmengen (für die Frage,
    wie oft echte Triangulierungen alle verbotenen Typen vermeiden)."""
    out = []
    for n in WIDE_N:
        for _ in range(WIDE_PER_N):
            t = random_min5(n, rng)
            out.append({"n": n, "z": set(model.stats(t))})
    return out


def avoiding_by_n(samples, forbidden):
    fb = set(forbidden)
    out = {}
    for s in samples:
        if not any(j in fb for j in s["z"]):
            out[str(s["n"])] = out.get(str(s["n"]), 0) + 1
    return out


def share_with_forbidden(samples, forbidden):
    fb = set(forbidden)
    hit = sum(1 for s in samples if any(j in fb for j in s["z"]))
    return hit, len(samples)


def classical(model, samples, name, hub, full, ypat, sources, sinks, textbook):
    """Wernicke oder Franklin: Optimum, erzwungene Nullen, Regeln."""
    out = {"name": name}
    opt_h, x_h, _, _ = model.solve(hub)
    opt_f, x_f, mu_f, lam_f = model.solve(full)
    out["optimum_hub"] = opt_h
    out["optimum_full"] = opt_f
    out["forbidden_hub"] = len(hub)
    out["forbidden_full"] = len(full)
    out["support_hub"] = support(model, x_h)

    # Folgen die zusätzlichen Verbote (Kante zwischen Nachbarn, y-Muster) aus der
    # Konsistenz? Maximiere ihre Summe unter den Naben-Verboten allein.
    extra = sorted((set(full) - set(hub)) | set(ypat))
    obj = np.zeros(model.ncols)
    obj[extra] = 1.0
    forced, _, _, _ = model.solve(hub, objective=obj)
    out["extra_patterns"] = len(extra)
    out["extra_patterns_max_weight"] = forced
    # Dasselbe exakt: Abschluss der erzwungenen Nullen ohne Gleitkommazahlen.
    closure = model.propagate_zero(hub)
    out["extra_patterns_forced_exact"] = all(j in closure for j in extra)
    out["zero_closure_hub"] = len(closure)

    # Lehrbuchregel exakt prüfen.
    mu_t = edge_rule(model, textbook, sources, sinks)
    worst_f, arg_f = model.verify_rule(mu_t, full)
    worst_h, arg_h = model.verify_rule(mu_t, hub)
    out["textbook_rule"] = {
        "amount": frac(textbook),
        "worst_residual_full": frac(worst_f), "worst_column_full": model.label(arg_f),
        "worst_residual_hub": frac(worst_h), "worst_column_hub": model.label(arg_h),
    }
    feas, lo, hi = rule_interval(model, full, sources, sinks)
    out["rule_interval_full"] = {"feasible": feas, "lo": frac(lo), "hi": frac(hi)}

    # Restladung je Nabenklasse unter der Lehrbuchregel (Maximum über erlaubte Spalten).
    fb = set(full)
    per_class = {}
    for j in range(model.ncols):
        if j in fb:
            continue
        key = str(model.types[j][0]) if j < len(model.types) else f"{model.D}+ (je Kantenende)"
        rc = model.reduced_charge(mu_t, j)
        if key not in per_class or rc > per_class[key]:
            per_class[key] = rc
    out["textbook_residual_by_class"] = {k: frac(v) for k, v in per_class.items()}

    # Aus dem LP abgelesene duale Lösung mit kleinster 1-Norm, exakt nachgeprüft.
    mu_s = model.sparse_dual(full, lam=0.0)
    if mu_s is None:
        out["sparse_dual"] = None
    else:
        mu_e = {i: Fraction(float(v)).limit_denominator(1000) for i, v in enumerate(mu_s) if abs(v) > 1e-9}
        worst, arg = model.verify_rule(mu_e, full)
        out["sparse_dual"] = {
            "entries": [{"row": list(map(str, model.rows[i])), "value": frac(v)} for i, v in sorted(mu_e.items())],
            "worst_residual": frac(worst), "worst_column": model.label(arg),
            "norm1": frac(sum(abs(v) for v in mu_e.values())),
        }
    # Dualwerte des Solvers zum Vergleich (nicht eindeutig).
    out["highs_dual_nonzero"] = [
        {"row": list(map(str, model.rows[i])), "value": float(v)} for i, v in enumerate(mu_f) if abs(v) > 1e-9
    ]
    hit, tot = share_with_forbidden(samples, hub)
    out["real_samples_with_forbidden_type"] = [hit, tot]
    return out


def reducible_fans(model, pool):
    """Testet alle Fächer mit Ring <= max(K_MAX). Rückgabe: dict key -> (Ring, reduzierbar)."""
    keys = set()
    for d, seq in model.types:
        keys |= fans_of_type(model, d, seq)
    sized = [(k, fan_ring_size(k)) for k in keys]
    todo = [k for k, r in sized if 4 <= r <= max(K_MAX)]
    res = {}
    for key, k, ok in pool.imap_unordered(fan_reducible, todo, chunksize=8):
        res[key] = (k, ok)
    return res, len(keys)


def forbidden_by_fans(model, fans, k_max):
    out = set()
    for j, (d, seq) in enumerate(model.types):
        for key in fans_of_type(model, d, seq):
            hit = fans.get(key)
            if hit is not None and hit[1] and hit[0] <= k_max:
                out.add(j)
                break
    return out


def run_model(D, pool, rng):
    t0 = time.time()
    model = Model(D)
    res = {"D": D, "types": len(model.types), "y_columns": len(model.ycols), "rows": len(model.rows),
           "big_coef": frac(model.big_coef)}
    print(f"[D={D}] Modell: {len(model.types)} Typen, {len(model.ycols)} y-Spalten, {len(model.rows)} Zeilen "
          f"({time.time() - t0:.1f} s)")

    # Schritt 1: Gegenproben der Modellierung.
    opt, x, _, _ = model.solve()
    res["empty"] = {"optimum": opt, "support": support(model, x)}
    samples = real_samples(model, rng)
    res["real_check"] = {
        "triangulations": len(samples),
        "n_values": sorted({s["n"] for s in samples}),
        "all_equations_exact": True,
        "min_model_charge": frac(min(s["charge"] for s in samples)),
    }
    print(f"[D={D}] leer: Optimum {opt:.6f}; {len(samples)} echte Triangulierungen erfüllen alle Gleichungen")

    # Schritte 2 und 3.
    big = [c for c in model.classes if c >= 7]
    res["wernicke"] = classical(model, samples, "Wernicke", model.wernicke(False), model.wernicke(True),
                                model.wernicke_y(), {5}, set(big), Fraction(1, 5))
    res["franklin"] = classical(model, samples, "Franklin", model.franklin(False), model.franklin(True),
                                model.franklin_y(), {5}, set(big), Fraction(1, 4))
    for key in ("wernicke", "franklin"):
        r = res[key]
        print(f"[D={D}] {r['name']}: Optimum {r['optimum_hub']:.3e} (Nabe), {r['optimum_full']:.3e} (voll); "
              f"Lehrbuchregel Rest {r['textbook_rule']['worst_residual_full']}; "
              f"Intervall {r['rule_interval_full']}")

    # Schritt 4: reduzierbare Fächer.
    t1 = time.time()
    fans, n_keys = reducible_fans(model, pool)
    red = {k: v for k, v in fans.items() if v[1]}
    res["fans"] = {
        "distinct": n_keys,
        "tested": len(fans),
        "reducible": len(red),
        "reducible_by_ring": {str(r): sum(1 for v in red.values() if v[0] == r) for r in sorted({v[0] for v in red.values()})},
        "tested_by_ring": {str(r): sum(1 for v in fans.values() if v[0] == r) for r in sorted({v[0] for v in fans.values()})},
        "reducible_list": sorted(
            [{"hub": k[0], "neighbours": list(k[1]), "wheel": k[2], "ring": v[0]} for k, v in red.items()],
            key=lambda e: (e["ring"], len(e["neighbours"]), e["hub"], e["neighbours"]))[:60],
    }
    print(f"[D={D}] Fächer: {n_keys} verschieden, {len(fans)} mit Ring <= {max(K_MAX)} getestet, "
          f"{len(red)} D-reduzierbar ({time.time() - t1:.1f} s)")
    wide = wide_samples(model, random.Random(SEED + 1000 + D))
    res["wide_sample"] = {"triangulations": len(wide), "n_values": list(WIDE_N), "per_n": WIDE_PER_N}
    res["stages"] = []
    for k_max in K_MAX:
        F = forbidden_by_fans(model, fans, k_max)
        opt, x, mu, _ = model.solve(F)
        ok, exact, xe = model.exact_point(x, F)
        # Obere Schranke exakt: Dualwerte rationalisieren und die grösste Restladung
        # über alle erlaubten Spalten mit Brüchen nachrechnen.
        mu_e = {i: Fraction(float(v)).limit_denominator(10 ** 4) for i, v in enumerate(mu) if abs(v) > 1e-10}
        dual_bound, _ = model.verify_rule(mu_e, F)
        hit, tot = share_with_forbidden(samples, F)
        closure = model.propagate_zero(F)
        sup = support(model, x)
        if ok:
            lab = {model.label(j): frac(v) for j, v in xe.items()}
            for e in sup:
                e["weight_exact"] = lab.get(e["label"])
        hit_w, tot_w = share_with_forbidden(wide, F)
        st = {
            "k_max": k_max, "forbidden_types": len(F), "allowed_types": len(model.types) - len(F),
            "zero_closure_types": sum(1 for j in closure if j < len(model.types)),
            "zero_closure_y": sum(1 for j in closure if j >= len(model.types)),
            "optimum": opt, "exact_point_ok": ok, "exact_charge": frac(exact) if exact is not None else None,
            "exact_dual_bound": frac(dual_bound),
            "optimum_certified": bool(ok and exact == dual_bound),
            "support": sup,
            "real_samples_with_forbidden_type": [hit, tot],
            "wide_samples_with_forbidden_type": [hit_w, tot_w],
            "wide_samples_avoiding_by_n": avoiding_by_n(wide, F),
        }
        res["stages"].append(st)
        print(f"[D={D}] F({k_max}): {len(F)} verbotene Typen, Optimum {opt:.6f}, exakt {st['exact_charge']} "
              f"(Punkt exakt zulässig: {ok}, duale Schranke {st['exact_dual_bound']}); "
              f"echte Stichproben mit verbotenem Typ: {hit}/{tot}")
    res["seconds"] = time.time() - t0
    return res


def main():
    rng = random.Random(SEED)
    out = {"seed": SEED, "k_max": list(K_MAX), "models": []}
    with mp.Pool(16) as pool:
        for D in (8, 9):
            out["models"].append(run_model(D, pool, rng))
    with open("../results/v5_results.json", "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print("geschrieben: results/v5_results.json")


if __name__ == "__main__":
    main()
