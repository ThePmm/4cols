"""V15, Stufe c mit allen Typen: obere Schranke über die Fluss-Form und tote Pfeile.

Das Stern-LP aus v15_run_c rechnet nur auf einer Typmenge und liefert eine untere
Schranke. Dieses Skript ergänzt eine obere Schranke für das Modell mit allen Typen.
Je Durchgang:

1. Das LP von Stufe b wird mit allen Typen gelöst (v14_run.run_K mit Model15("b"),
   also samt Orakel für Paarmuster und grosse Naben). Sein Wert U ist eine obere
   Schranke für Stufe c, weil nur Paarmuster entfernt wurden, die in keinem
   erlaubten Stern vorkommen.
2. Auf den Typen des Trägers wird das Stern-LP mit Stern-Orakel gelöst. Sein Wert L
   ist eine untere Schranke. Bei L = U ist der Wert von Stufe c bestimmt.
3. Für jeden Typ des Trägers werden die Pfeile gesucht, die in keinem erlaubten Stern
   vorkommen (Partner aus allen erlaubten Typen). Die zugehörigen Paarmuster werden
   verboten. Ohne solchen Fund endet die Schleife mit der Lücke U - L.

Aufruf:
    python3 v15_run_cg.py VARIANTE [--minutes M] [K ...]

Schreibt nach jedem Durchgang results/v15_cg_<variante>_K<K>.json und am Ende den
Zustand als .npz. Katalog: results/v15_catalog_c_<variante>.json.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import random
import shutil
import sys
import time

import numpy as np

import fastred
import v12_frag
import v14_run
import v15_star
from v12_run import Oracle, load_published
from v14_run import State, run_K
from v15_model import TOL, Model15
from v15_run_c import WORKERS, new_stats, star_loop, support_summary, template_list
from v15_star import StarLP, StarOracle

SEED = 1515


def run(model, variant, k, pool, oracle, minutes, rng, log):
    m = model.m
    saved = np.load(f"../results/v15_b_{variant}_state_K{k}.npz")
    b_value = json.load(open(f"../results/v15_b_{variant}_K{k}.json"))["final_optimum"]
    st = State(model, True)
    st.at, st.ap = saved["at"].copy(), saved["ap"].copy()
    for D in model.big_degrees:
        st.big[D] = saved[f"big{D}"].copy()
    model.reset()
    model.fine = saved["fine"].copy()
    model.flagged = set(saved["flagged"].tolist())
    for D in model.big_degrees:
        model.master_big[D] = saved[f"master_big{D}"].copy()
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(m.p_a, m.p_b)) if st.ap[i]}
    so = StarOracle(model)
    scanned = {}
    stats = new_stats()
    passes = []
    t_start = time.time()
    out_path = f"../results/v15_cg_{variant}_K{k}.json"
    status = "offen"
    while True:
        t0 = time.time()
        res, sol = run_K(model, st, oracle, pool, k, rng, log=log)
        upper = res["final_optimum"]
        T = np.flatnonzero(sol["x"] > TOL).tolist()
        lp = StarLP(model, st.at, st.ap, st.big, T, oracle=so, log=None)
        lp.seed(per_arrow=len(lp.T) <= 40)
        star_sol, rounds = star_loop(lp, so, scanned, stats, pool, oracle, f"{variant} K={k} Durchgang {len(passes)}", log)
        lower = star_sol["opt"]
        entry = {"upper": upper, "lower_on_support": lower, "support_types": len(T), "support_big_types": len(res["support"]["big_types"]),
                 "y_total": float(sol["y"].sum()), "lp_rounds": len(res["rounds"]), "star_rounds": len(rounds),
                 "templates": so.count(), "seconds_lp": round(time.time() - t0, 1)}
        dead = []
        open_searches = 0
        if lower < upper - 1e-9:
            t1 = time.time()
            glp = StarLP(model, st.at, st.ap, st.big, np.flatnonzero(st.at).tolist(), oracle=so, log=None)
            for ti in T:
                dd, op = glp.dead_arrows(ti)
                dead += dd
                open_searches += op
            idx = sorted({pidx[(min(a, b), max(a, b))] for a, b in dead})
            before = int(st.ap.sum())
            st.ap[idx] = False
            st.at, st.ap = m.propagate(st.at, st.ap)
            entry.update({"dead_arrows": len(dead), "pairs_removed": before - int(st.ap.sum()),
                          "open_searches": open_searches, "seconds_arrows": round(time.time() - t1, 1)})
            del glp
        passes.append(entry)
        log(f"[{variant} K={k}] Durchgang {len(passes) - 1}: obere Schranke {upper:.6f}, untere Schranke auf dem Träger "
            f"{lower:.6f}, {so.count()} Schablonen, {len(dead)} tote Pfeile, {entry.get('pairs_removed', 0)} Paarmuster entfernt, "
            f"{time.time() - t0:.0f} s")
        if lower >= upper - 1e-9:
            status = "bestimmt"
        elif not entry.get("pairs_removed"):
            status = "Lücke ohne weiteren Fund"
        elif time.time() - t_start > 60 * minutes:
            status = "Zeitgrenze"
        out = {"variant": variant, "k_ring": k, "k_star": min(k, v15_star.K_STAR), "k_lookup": v15_star.K_LOOKUP,
               "s_max": v15_star.S_MAX, "cap": v15_star.CAP, "stage_b": b_value, "status": status,
               "upper": upper, "lower_on_support": lower, "passes": passes, "scan": stats,
               "templates": template_list(so), "confirmed_matches": so.confirmed, "rejected_matches": so.rejected,
               "lp_support": res["support"], "star_support": support_summary(model, star_sol),
               "allowed": {"small_types": int(st.at.sum()), "pairs": int(st.ap.sum())},
               "seconds": round(time.time() - t_start, 1)}
        with open(out_path, "w") as f:
            json.dump(out, f, indent=1)
        if status != "offen":
            break
    arrays = {"at": st.at, "ap": st.ap, "x": sol["x"], "w": sol["w"], "y": sol["y"], "fine": model.fine,
              "flagged": np.array(sorted(model.flagged), dtype=np.int64)}
    for D in model.big_degrees:
        arrays[f"big{D}"] = st.big[D]
        arrays[f"xb{D}"] = sol["xb"][D]
        arrays[f"master_big{D}"] = model.master_big[D]
    np.savez_compressed(f"../results/v15_cg_{variant}_state_K{k}.npz", **arrays)
    return out


def main():
    args = sys.argv[1:]
    variant = args.pop(0)
    minutes = 15.0
    if args and args[0] == "--minutes":
        minutes = float(args[1])
        args = args[2:]
    ks = [int(a) for a in args] or [12, 16]
    pub = load_published() if variant == "pub" else {}
    v14_run.K_LOOKUP = 16 if variant == "pub" else 0
    fastred.prepare(*range(4, 17))
    v12_frag.SHELLING = "fastred"
    model = Model15("b")
    model.log = lambda s: print(s, flush=True)
    v15_star.MODEL = model
    v15_star.EXCLUDE_PAIRS = False
    if variant == "pub":
        v15_star.K_LOOKUP = 16
        v15_star.PUB_SIG = v15_star.published_signatures()
    catalog = f"../results/v15_catalog_c_{variant}.json"
    if not os.path.exists(catalog):
        shutil.copyfile(f"../results/v15_catalog_b_{variant}.json", catalog)
    rng = random.Random(SEED)
    for k in ks:
        v15_star.K_RING = k
        with mp.get_context("fork").Pool(WORKERS) as pool:
            oracle = Oracle(pool, v12_frag.reducible_ops_fastred, catalog, pub)
            oracle.load()
            out = run(model, variant, k, pool, oracle, minutes, rng, lambda s: print(s, flush=True))
            oracle.save()
        print(f"[{variant} K={k}] fertig: {out['status']}, untere Schranke {out['lower_on_support']:.6f}, obere Schranke "
              f"{out['upper']:.6f} (Stufe b: {out['stage_b']:.6f}), {out['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
