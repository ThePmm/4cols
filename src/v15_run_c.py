"""V15, Stufe c: Stern-Orakel auf dem Träger, mit dem Stern-LP auf einer Typmenge.

Ausgangspunkt je Ringschranke ist der Endzustand von Stufe b. Die Typmenge T
besteht aus den Typen im Träger der Lösung von Stufe b, auf Wunsch erweitert um
die Typen, die im LP von Stufe b reduzierte Kosten nahe 0 haben. Auf T wird das
Stern-Modell mit ausdrücklichen Sternen gelöst (v15_star.StarLP). Jeder Stern
des Trägers wird vom Stern-Orakel geprüft. Funde werden zu Schablonen, das
Pricing lässt verbotene Sterne aus, und das LP wird neu gelöst. Ende, wenn kein
Stern des Trägers verboten ist.

Der Wert ist das Optimum des Stern-Modells mit Stern-Orakel auf der Typmenge T.
Er ist eine untere Schranke für dasselbe Modell mit allen Typen. Der Wert von
Stufe b ist eine obere Schranke.

Aufruf:
    python3 v15_run_c.py VARIANTE [--wide EPS | --union] [K ...]

--union nimmt als Typmenge alle Typen, die im Träger einer Endlösung von V14,
V15a oder V15b derselben Quelle vorkommen (alle Ringschranken). --nob nimmt alle
erlaubten Typen ohne grossen Nachbarn.

Schreibt results/v15_c_<variante>_K<K>.json (mit --wide: v15_cw_..., mit --union:
v15_cu_..., mit --nob: v15_cn_...) und den Katalog results/v15_catalog_c_<variante>.json.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import shutil
import sys
import time

import numpy as np

import fastred
import v12_frag
import v14_run
import v15_star
from v12_run import Oracle, load_published
from v15_model import TOL, Model15
from v15_star import StarLP, StarOracle, make_template, scan_star


WORKERS = 8       # Worker des Orakels. Jeder bleibt unter 1 GB (Messung in notes/v15.md).
TIME_LIMIT = 1500  # Sekunden je Aufruf der Spaltenerzeugung
BIG_T = 150        # ab dieser Zahl von Typen läuft die Spaltenerzeugung in Abschnitten
STEP_LIMIT = 150   # Sekunden je Abschnitt
TOTAL_LIMIT = 600   # Sekunden je Ringschranke für grosse Typmengen


def wide_types(model, st, eps):
    """Typen des Trägers von Stufe b und Typen mit reduzierten Kosten über -eps im LP von Stufe b."""
    big = {D: st[f"big{D}"] & st[f"master_big{D}"] for D in model.big_degrees}
    sol = model.solve_flow(st["at"], st["ap"], big, mode="b", fine=st["fine"], flagged=set(st["flagged"].tolist()))
    lp = sol["lp"]
    rc = lp["c"][:lp["nx"]] - lp["A"][:, :lp["nx"]].T @ sol["dual"]
    T = set(np.flatnonzero(sol["x"] > TOL).tolist())
    T |= {int(lp["tcols"][j]) for j in np.flatnonzero(rc > -eps) if lp["ub"][j] > 0}
    return sorted(T)


def union_types(variant):
    """Alle Typen, die im Träger einer Endlösung von V14, V15a oder V15b dieser Quelle vorkommen."""
    T = set()
    for k in (9, 10, 11, 12, 14, 16):
        for name in (f"v14_{variant}_state_K{k}", f"v15_a_{variant}_state_K{k}", f"v15_b_{variant}_state_K{k}"):
            T |= set(np.flatnonzero(np.load(f"../results/{name}.npz")["x"] > TOL).tolist())
    return sorted(T)


def star_loop(lp, so, scanned, stats, pool, oracle, tag, log, time_limit=None):
    """Löst das Stern-LP, prüft die Sterne des Trägers und wiederholt, bis keiner verboten ist.
    Die Lösung am Ende ist zulässig, und alle ihre Sterne sind geprüft. Ihr Wert ist deshalb
    auch dann eine untere Schranke, wenn die Spaltenerzeugung an der Zeitgrenze abbricht.
    Rückgabe: (Lösung, Runden)."""
    model = lp.model
    rounds = []
    while True:
        sol = lp.solve(time_limit=time_limit or TIME_LIMIT)
        new = [key for key in sol["stars"] if key not in scanned]
        t0 = time.time()
        res = pool.map(timed_scan, new, chunksize=1)
        items = []
        for key, (cands, info, secs) in zip(new, res):
            scanned[key] = cands
            stats["stars_scanned"] += 1
            stats["sets"] += info["sets"]
            stats["candidates"] += info["candidates"]
            stats["max_seconds"] = max(stats["max_seconds"], secs)
            stats["max_small_vertices"] = max(stats["max_small_vertices"], info["small_vertices"])
            if info["complete_size"] < min(v15_star.S_MAX, info["small_vertices"]):
                c = info["complete_size"]
                stats["min_complete_size"] = c if stats["min_complete_size"] is None else min(c, stats["min_complete_size"])
            items += [(h, kk, len(lagen), ops) for lagen, h, kk, ops, tested in cands if tested]
        new_tests = oracle.resolve(items)
        new_tpl = 0
        for key in new:
            for lagen, h, kk, ops, tested in scanned[key]:
                if oracle.forbidden(h, tested):
                    src = "own" if (tested and oracle.known.get(h, {}).get("red")) else "published"
                    new_tpl += so.add(make_template(model, key[0], key[1], lagen, h, kk, src))
        hit = [key for key in sol["stars"] if so.forbidden(*key)]
        rounds.append({"optimum": sol["opt"], "support_stars": len(sol["stars"]), "new_stars_scanned": len(new),
                       "new_tests": new_tests, "new_templates": new_tpl, "support_stars_forbidden": len(hit),
                       "cg_rounds": sol["rounds"], "columns": sol["columns"], "converged": sol["converged"],
                       "open_searches": sol["open_searches"], "scan_seconds": round(time.time() - t0, 1)})
        log(f"[{tag}] Runde {len(rounds) - 1}: Wert {sol['opt']:.6f}, {len(sol['stars'])} Sterne im Träger, "
            f"{len(new)} neu geprüft ({time.time() - t0:.0f} s, {new_tests} neue Tests), {new_tpl} Schablonen neu, "
            f"{len(hit)} Sterne des Trägers verboten")
        if not hit:
            return sol, rounds


def new_stats():
    return {"stars_scanned": 0, "sets": 0, "candidates": 0, "max_seconds": 0.0, "min_complete_size": None,
            "max_small_vertices": 0}


def template_list(so):
    return [{"d": t["d"], "S": [list(q) for q in t["S"]], "cond": [[list(q), v] for q, v in sorted(t["cond"].items())],
             "key": t["key"], "ring": t["ring"], "source": t["source"],
             "origin_type": t["origin"][0], "origin_star": list(t["origin"][1]),
             "petals": sorted({q[1] for q in t["cond"] if q[0] == "v"})}
            for ts in so.templates.values() for t in ts]


def support_summary(model, sol):
    m = model.m
    sup_types = {}
    for (ti, _), v in sol["stars"].items():
        sup_types[ti] = sup_types.get(ti, 0.0) + v
    return {"small_types": [{"label": m.type_label(ti), "weight": v}
                            for ti, v in sorted(sup_types.items(), key=lambda e: -e[1])],
            "stars": [{"type": m.type_label(ti), "type_index": int(ti), "star": list(star), "weight": v}
                      for (ti, star), v in sorted(sol["stars"].items(), key=lambda e: -e[1])],
            "y": float(sol["y"].sum()),
            "big_types": [{"label": model.word_label(D, int(i)), "weight": float(sol["xb"][D][i])}
                          for D in model.big_degrees for i in np.flatnonzero(sol["xb"][D] > TOL)]}


def run(model, variant, k, pool, oracle, eps, log):
    st = np.load(f"../results/v15_b_{variant}_state_K{k}.npz")
    big = {D: st[f"big{D}"] for D in model.big_degrees}
    b_value = json.load(open(f"../results/v15_b_{variant}_K{k}.json"))["final_optimum"]
    t_start = time.time()
    if eps is None:
        T = np.flatnonzero(st["x"] > TOL).tolist()
    elif eps == "union":
        T = union_types(variant)
    elif eps == "nob":
        T = np.flatnonzero(model.no_big & st["at"]).tolist()
    else:
        T = wide_types(model, st, eps)
    so = StarOracle(model)
    lp = StarLP(model, st["at"], st["ap"], big, T, oracle=so, log=log)
    log(f"[{variant} K={k}] Typmenge mit {len(lp.T)} Typen, {lp.n_pair} Paarzeilen")
    # Startspalten je Pfeil nur für kleine Typmengen, sonst dauert die Suche zu lange.
    lp.seed(per_arrow=len(lp.T) <= 40)
    stats = new_stats()
    scanned = {}
    if len(lp.T) <= BIG_T:
        plain = StarLP(model, st["at"], st["ap"], big, T, log=log if len(lp.T) > 100 else None)
        plain.cols = dict(lp.cols)
        base = plain.solve(time_limit=TIME_LIMIT)
        lp.cols.update(plain.cols)
        log(f"[{variant} K={k}] {len(lp.T)} Typen, {lp.n_pair} Paarzeilen. Ohne Stern-Orakel: {base['opt']:.6f} "
            f"(Stufe b: {b_value:.6f})")
        sol, rounds = star_loop(lp, so, scanned, stats, pool, oracle, f"{variant} K={k}", log)
    else:
        # Grosse Typmenge: Die Spaltenerzeugung läuft in Abschnitten mit Zeitgrenze. Nach jedem
        # Abschnitt werden die Sterne des Trägers geprüft. Jede so geprüfte Lösung ist zulässig,
        # der grösste ihrer Werte ist eine untere Schranke. Die Sterne der Lösung von Stufe b
        # dienen als Startspalten.
        small = StarLP(model, st["at"], st["ap"], big, np.flatnonzero(st["x"] > TOL).tolist())
        small.seed()
        lp.cols.update(dict.fromkeys(small.solve()["stars"]))
        base = {"opt": None, "converged": False, "upper": None}
        rounds = []
        sol = None
        while True:
            cur, rr = star_loop(lp, so, scanned, stats, pool, oracle, f"{variant} K={k}", log, time_limit=STEP_LIMIT)
            rounds += rr
            if sol is None or cur["opt"] > sol["opt"] or cur["converged"]:
                sol = cur
            log(f"[{variant} K={k}] geprüfte Lösung mit Wert {cur['opt']:.6f}, bisher bester Wert {sol['opt']:.6f}, "
                f"{time.time() - t_start:.0f} s")
            if cur["converged"] or time.time() - t_start > TOTAL_LIMIT:
                break
    return {"variant": variant, "k_ring": k, "k_star": min(k, v15_star.K_STAR), "k_lookup": v15_star.K_LOOKUP,
            "s_max": v15_star.S_MAX, "cap": v15_star.CAP, "wide_eps": eps,
            "types": len(lp.T), "pair_rows": lp.n_pair, "stage_b": b_value, "without_star_oracle": base["opt"],
            "without_star_oracle_converged": bool(base["converged"]), "without_star_oracle_upper": base["upper"],
            "final_optimum": sol["opt"], "final_upper": sol["upper"],
            "converged": bool(sol["converged"] and not sol["open_searches"]),
            "rounds": rounds, "scan": stats, "templates": template_list(so),
            "confirmed_matches": so.confirmed, "rejected_matches": so.rejected,
            "support": support_summary(model, sol), "seconds": round(time.time() - t_start, 1)}


def timed_scan(key):
    t0 = time.time()
    cands, info = scan_star(key)
    return cands, info, time.time() - t0


def main():
    args = sys.argv[1:]
    variant = args.pop(0)
    eps = None
    if args and args[0] == "--wide":
        eps = float(args[1])
        args = args[2:]
    elif args and args[0] in ("--union", "--nob"):
        eps = args[0][2:]
        args = args[1:]
    # Reihenfolge wie angegeben. Ohne Angabe zuerst die Ringschranken 12 und 16.
    ks = [int(a) for a in args] or [12, 16, 9, 10, 11, 14]
    pub = load_published() if variant == "pub" else {}
    fastred.prepare(*range(4, 17))
    v12_frag.SHELLING = "fastred"
    model = Model15("b")
    v15_star.MODEL = model
    v15_star.EXCLUDE_PAIRS = False
    if variant == "pub":
        v15_star.K_LOOKUP = 16
        v15_star.PUB_SIG = v15_star.published_signatures()
    catalog = f"../results/v15_catalog_c_{variant}.json"
    if not os.path.exists(catalog):
        shutil.copyfile(f"../results/v15_catalog_b_{variant}.json", catalog)
    tag = {None: "c", "union": "cu", "nob": "cn"}.get(eps, "cw")
    for k in ks:
        # K_RING wird vor dem Fork gesetzt, deshalb ein Pool je Ringschranke.
        v15_star.K_RING = k
        with mp.get_context("fork").Pool(WORKERS) as pool:
            oracle = Oracle(pool, v12_frag.reducible_ops_fastred, catalog, pub)
            oracle.load()
            out = run(model, variant, k, pool, oracle, eps, lambda s: print(s, flush=True))
            oracle.save()
        with open(f"../results/v15_{tag}_{variant}_K{k}.json", "w") as f:
            json.dump(out, f, indent=1)
        print(f"[{variant} K={k}] fertig: {out['final_optimum']:.6f} (Stufe b: {out['stage_b']:.6f}), "
              f"{len(out['templates'])} Schablonen, {out['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
