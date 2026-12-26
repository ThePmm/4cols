"""V15: Schnittebenenverfahren für Stufe a (Dreiecks-Gleichungen) und Stufe b (Sterne).

Das Orakel und die Schleife stammen aus v14_run (Typ-Orakel, grosse Naben vorab,
Paarmuster und grosse Typen des Trägers). Neu ist nur das LP (v15_model). Jede
Ringschranke startet mit den erlaubten Mengen des Endzustands von V14 für
dieselbe Variante. Diese Schnitte sind unabhängig vom LP gültig. Die Schnitte
kleinerer Ringschranken aus V15 bleiben erhalten.

Aufruf:
    python3 v15_run.py STUFE VARIANTE [K ...]

STUFE: a oder b. VARIANTE: own (eigenes Orakel) oder pub (zusätzlich die
veröffentlichten Listen). Schreibt results/v15_<stufe>_<variante>_K<K>.json,
den Endzustand als .npz und den Katalog results/v15_catalog_<stufe>_<variante>.json
(Kopie des Katalogs aus V14, ergänzt um neue Tests).
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import random
import shutil
import sys

import numpy as np

import fastred
import v12_frag
import v14_run
from v12_run import Oracle, load_published
from v14_run import State, run_K
from v15_model import Model15

SEED = 15


def main():
    stage, variant = sys.argv[1], sys.argv[2]
    ks = sorted(int(a) for a in sys.argv[3:]) or [9, 10, 11, 12, 14, 16]
    pub = load_published() if variant == "pub" else {}
    v14_run.K_LOOKUP = 16 if variant == "pub" else 0
    fastred.prepare(*range(4, max(ks) + 1))
    v12_frag.SHELLING = "fastred"
    model = Model15(stage)
    model.log = lambda s: print(s, flush=True)
    m = model.m
    rng = random.Random(SEED)
    st = State(model, True)
    catalog = f"../results/v15_catalog_{stage}_{variant}.json"
    if not os.path.exists(catalog):
        shutil.copyfile(f"../results/v14_catalog_{variant}.json", catalog)
    with mp.get_context("fork").Pool(16) as pool:
        oracle = Oracle(pool, v12_frag.reducible_ops_fastred, catalog, pub)
        oracle.load()
        for k in ks:
            v14 = np.load(f"../results/v14_{variant}_state_K{k}.npz")
            st.at &= v14["at"]
            st.ap &= v14["ap"]
            for D in model.big_degrees:
                st.big[D] &= v14[f"big{D}"]
            st.at, st.ap = m.propagate(st.at, st.ap)
            res, sol = run_K(model, st, oracle, pool, k, rng, log=lambda s: print(s, flush=True))
            res.update({"stage": stage, "variant": variant, "exact": bool(sol["exact"]),
                        "passes_last_solve": sol["passes"], "refined_types": sol["fine_types"],
                        "types_with_copies": sol["flagged_types"], "big_types_in_lp": sol["big_in_lp"],
                        "lp_rows": int(sol["lp"]["A"].shape[0]), "lp_columns": int(sol["lp"]["A"].shape[1]),
                        "v14_optimum": json.load(open(f"../results/v14_{variant}_K{k}.json"))["final_optimum"]})
            with open(f"../results/v15_{stage}_{variant}_K{k}.json", "w") as f:
                json.dump(res, f, indent=1)
            arrays = {"at": st.at, "ap": st.ap, "x": sol["x"], "w": sol["w"], "y": sol["y"], "fine": model.fine,
                      "flagged": np.array(sorted(model.flagged), dtype=np.int64)}
            for D in model.big_degrees:
                arrays[f"big{D}"] = st.big[D]
                arrays[f"xb{D}"] = sol["xb"][D]
                arrays[f"master_big{D}"] = model.master_big[D]
            np.savez_compressed(f"../results/v15_{stage}_{variant}_state_K{k}.npz", **arrays)
            oracle.save()
            print(f"[K={k}] fertig: Optimum {res['final_optimum']:.6f} (V14: {res['v14_optimum']:.6f}) nach "
                  f"{len(res['rounds'])} Runden, {res['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
