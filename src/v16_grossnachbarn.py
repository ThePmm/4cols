"""V16: Untere Schranke für das Stern-Modell aus Lösungen mit grossen Nachbarn.

Das Skript beantwortet, ob das Modell aus V15 (Sterne für kleine Naben,
Paarmuster für Naben vom Grad 8 bis 11) den Wert 0 erreichen kann. Dazu
betrachtet es nur kleine Typen mit mindestens einem Nachbarn der Klasse 8+.
Jede zulässige Lösung auf einer Typmenge ist auch im Modell mit allen Typen
zulässig. Ihr Wert ist deshalb eine untere Schranke für Stufe c von V15.

Ablauf je Quelle und Ringschranke:

1. LP von Stufe b auf den Typen mit grossem Nachbarn, samt Orakel für
   Paarmuster und grosse Naben (v14_run.run_K mit Model15("b")). Sein Wert ist
   eine obere Schranke für Lösungen dieser Art.
2. Stern-LP mit Stern-Orakel auf einer Typmenge T (Träger von Schritt 1, auf
   Wunsch erweitert um Typen mit reduzierten Kosten nahe 0).
3. Die grossen Typen im Träger der Stern-Lösung prüft das Orakel für grosse
   Naben. Nach einem Fund wird Schritt 2 wiederholt.

Die Lösung am Ende enthält nur geprüfte Sterne und geprüfte grosse Typen.

Speicher: ein Elternprozess mit dem LP (gemessen rund 2 GB) und 8 Worker des
Orakels unter je 1 GB. Keine weiteren Pools.

Aufruf:
    python3 v16_grossnachbarn.py VARIANTE [--wide EPS] [K ...]

Schreibt results/v16_grossnachbarn_<variante>_K<K>.json. Der Katalog der
getesteten Scheiben ist eine eigene Kopie (results/v16_catalog_<variante>.json).
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import random
import shutil
import sys
import time
from fractions import Fraction

import numpy as np

import fastred
import v12_frag
import v14_run
import v15_star
from v12_run import Oracle, load_published
from v14_run import State, add_big_template, run_K, scan_big
from v15_model import TOL, Model15
from v15_run_c import WORKERS, new_stats, star_loop, support_summary, wide_types
from v15_star import StarLP, StarOracle

SEED = 1616
MAX_PASSES = 12        # Wiederholungen von Schritt 2 und 3
STAR_TIME = 300        # Sekunden je Aufruf der Spaltenerzeugung


def check_big(model, st, sol, pool, oracle, k, rng):
    """Prüft die grossen Typen im Träger und verbietet reduzierbare. Rückgabe: Anzahl entfernter Typen."""
    sup = [(D, int(ti)) for D in model.big_degrees for ti in np.flatnonzero(sol["xb"][D] > TOL)]
    if not sup:
        return 0, 0
    scans = pool.map(scan_big, [(D, tuple(int(c) for c in model.words[D][ti]), k) for D, ti in sup], chunksize=1)
    items = [(h, kk, len(S), ops) for sc in scans for S, h, kk, ops, tested in sc if tested]
    oracle.resolve(items)
    removed = 0
    for (D, ti), sc in zip(sup, scans):
        for S, h, kk, ops, tested in sc:
            if not oracle.forbidden(h, tested):
                continue
            its = tuple((v - 1, int(model.words[D][ti][v - 1])) for v in S if v != 0)
            src = "own" if (tested and oracle.known.get(h, {}).get("red")) else "published"
            removed += add_big_template(model, st, D, 0 in S, its,
                                        {"key": h, "ring": kk, "size": len(S), "source": src, "word": None}, rng)
    return removed, len(sup)


def run(model, variant, k, pool, oracle, eps, rng, log):
    m = model.m
    t_start = time.time()
    saved = np.load(f"../results/v15_b_{variant}_state_K{k}.npz")
    b_value = json.load(open(f"../results/v15_b_{variant}_K{k}.json"))["final_optimum"]
    st = State(model, True)
    for D in model.big_degrees:
        st.big[D] = saved[f"big{D}"].copy()
    model.reset()
    model.fine = saved["fine"].copy()
    model.flagged = set(saved["flagged"].tolist())
    for D in model.big_degrees:
        model.master_big[D] = saved[f"master_big{D}"].copy()
    # Nur Typen mit mindestens einem Nachbarn der Klasse 8+.
    st.at, st.ap = m.propagate(saved["at"] & ~model.no_big, saved["ap"].copy())
    log(f"[{variant} K={k}] Typen mit grossem Nachbarn: {int(st.at.sum())}, Paarmuster: {int(st.ap.sum())}")

    res, sol_b = run_K(model, st, oracle, pool, k, rng, log=log)
    upper = res["final_optimum"]
    state = {"at": st.at, "ap": st.ap, "fine": model.fine, "flagged": np.array(sorted(model.flagged), dtype=np.int64),
             "x": sol_b["x"]}
    for D in model.big_degrees:
        state[f"big{D}"] = st.big[D]
        state[f"master_big{D}"] = model.master_big[D]
    T = np.flatnonzero(sol_b["x"] > TOL).tolist() if eps is None else wide_types(model, state, eps)
    log(f"[{variant} K={k}] Stufe b auf diesen Typen: {upper:.6f}. Typmenge für das Stern-LP: {len(T)} Typen")

    so = StarOracle(model)
    scanned = {}
    stats = new_stats()
    cols = {}
    passes = []
    sol = None
    for p in range(MAX_PASSES):
        lp = StarLP(model, st.at, st.ap, st.big, T, oracle=so, log=None)
        lp.cols.update(cols)
        lp.seed(per_arrow=len(lp.T) <= 40)
        sol, rounds = star_loop(lp, so, scanned, stats, pool, oracle, f"{variant} K={k} Durchgang {p}", log,
                                time_limit=STAR_TIME)
        cols = dict(lp.cols)
        removed, checked = check_big(model, st, sol, pool, oracle, k, rng)
        passes.append({"optimum": sol["opt"], "converged": bool(sol["converged"]), "star_rounds": len(rounds),
                       "support_stars": len(sol["stars"]), "big_types_checked": checked, "big_types_removed": removed,
                       "templates": so.count()})
        log(f"[{variant} K={k}] Durchgang {p}: Wert {sol['opt']:.6f}, {len(sol['stars'])} Sterne, "
            f"{checked} grosse Typen geprüft, {removed} entfernt, konvergiert: {sol['converged']}")
        if not removed:
            break
    value = sol["opt"]
    return {"variant": variant, "k_ring": k, "wide_eps": eps, "types_with_big_neighbour": int(st.at.sum()),
            "stage_b_all_types": b_value, "stage_b_big_neighbours": upper,
            "stage_b_big_neighbours_fraction": str(Fraction(upper).limit_denominator(10 ** 5)),
            "star_lp_types": len(T), "lower_bound": value,
            "lower_bound_fraction": str(Fraction(value).limit_denominator(10 ** 5)),
            "lower_bound_checked": bool(passes and not passes[-1]["big_types_removed"]),
            "star_lp_converged": bool(sol["converged"] and not sol["open_searches"]),
            "star_lp_upper": sol["upper"], "passes": passes, "scan": stats, "templates": so.count(),
            "stage_b_support": res["support"], "support": support_summary(model, sol),
            "big_templates": len(st.big_templates), "seconds": round(time.time() - t_start, 1)}


def main():
    args = sys.argv[1:]
    variant = args.pop(0)
    eps = None
    if args and args[0] == "--wide":
        eps = float(args[1])
        args = args[2:]
    ks = [int(a) for a in args] or [16]
    pub = load_published() if variant == "pub" else {}
    v14_run.K_LOOKUP = 16 if variant == "pub" else 0
    fastred.prepare(*range(4, 17))
    v12_frag.SHELLING = "fastred"
    model = Model15("b")
    model.log = lambda s: None
    v15_star.MODEL = model
    v15_star.EXCLUDE_PAIRS = False
    if variant == "pub":
        v15_star.K_LOOKUP = 16
        v15_star.PUB_SIG = v15_star.published_signatures()
    catalog = f"../results/v16_catalog_{variant}.json"
    if not os.path.exists(catalog):
        shutil.copyfile(f"../results/v15_catalog_c_{variant}.json", catalog)
    rng = random.Random(SEED)
    tag = "grossnachbarn" if eps is None else "grossnachbarn_weit"
    for k in ks:
        # K_RING wird vor dem Fork gesetzt, deshalb ein Pool je Ringschranke.
        v15_star.K_RING = k
        with mp.get_context("fork").Pool(WORKERS) as pool:
            oracle = Oracle(pool, v12_frag.reducible_ops_fastred, catalog, pub)
            oracle.load()
            out = run(model, variant, k, pool, oracle, eps, rng, lambda s: print(s, flush=True))
            oracle.save()
        with open(f"../results/v16_{tag}_{variant}_K{k}.json", "w") as f:
            json.dump(out, f, indent=1)
        print(f"[{variant} K={k}] fertig: untere Schranke {out['lower_bound']:.6f} ({out['lower_bound_fraction']}), "
              f"Stufe b mit grossen Nachbarn {out['stage_b_big_neighbours']:.6f}, alle Typen {out['stage_b_all_types']:.6f}, "
              f"{out['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
