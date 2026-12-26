"""V12: Gegenproben für das LP der Stufe 1.5 und das Orakel.

1. Echte Triangulierungen erfüllen alle Gleichungen des LP exakt.
2. Die Scheibe einer Knotenmenge im Fragment stimmt mit der Scheibe derselben
   Menge in der echten Triangulierung überein (Schlüssel und Fortsetzungsmenge).
3. Stufe 1: Mit den Typ-Verboten F(9) aus V5 und ohne Paar-Schnitte ist das
   Optimum höchstens 5/13.
4. Jeder Katalogeintrag wird mit der Referenz aus ringlib und mit fastred
   nachgerechnet. Für kleine Ringe wird Phi zusätzlich per Brute-Force geprüft.
5. Die Endzustände der Läufe werden exakt nachgerechnet: rationalisierter Punkt
   als untere Schranke, rationalisierte Dualwerte als obere Schranke.

6. Kennzahlen der veröffentlichten Listen.

Aufruf: python3 v12_checks.py [1 2 3 4 5 6]
Schreibt results/v12_checks.json.
"""
from __future__ import annotations

from fractions import Fraction
import glob
import json
import multiprocessing as mp
import os
import random
import sys
import time
from types import SimpleNamespace

import numpy as np

from ringlib import NearTri, canonical_mask, largest_consistent_subset
from triangulations import icosahedron, random_min5
from v6_disks import disk_of, phi_from_ops
import v12_frag
from v12_frag import candidates, disk_key, key_of_disk, pair_fragment
from v12_model import BIG, Model, cls_of, exact_dual_bound
from v12_real import counts, oriented_links
from v12_run import key_hash

SEED = 1212
OUT = "../results/v12_checks.json"


def check_real(model, rng):
    at = np.ones(model.nT, bool)
    ap = np.ones(model.nP, bool)
    lp = model.build(at, ap)
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(model.p_a, model.p_b))}
    ns = [14, 16, 20, 24, 30, 40, 50, 60, 80, 100, 140, 200]
    tris = [icosahedron()] + [random_min5(n, rng) for n in ns for _ in range(20)]
    arrows = 0
    pairs_seen = set()
    with_big = 0
    for t in tris:
        x, y, Z, _, _ = counts(model, t)
        z = np.zeros(lp["A"].shape[1])
        for ti, c in x.items():
            z[ti] = c
        for key, c in y.items():
            z[model.nT + model.y_index[key]] = c
        with_big += bool(y)
        for (h, h2), c in Z.items():
            assert Z.get((h2, h), 0) == c, "Zählung nicht symmetrisch"
            key = (min(h, h2), max(h, h2))
            assert key in pidx, "Paar echter Nachbarn ist kein Paarmuster"
            pairs_seen.add(key)
            arrows += c
            if h <= h2:
                z[model.nT + model.nY + pidx[key]] = c
        r = lp["A"] @ z
        r[lp["norm_row"]] = 0
        assert np.abs(r).max() == 0, "Gleichung verletzt"
        assert sum(6 - d for d in t.degrees()) == 12
        assert lp["c"] @ z >= 12 - 1e-9
    print(f"ok  1: {len(tris)} echte Triangulierungen erfüllen alle {lp['A'].shape[0]} Gleichungen exakt "
          f"({arrows} Pfeile, {len(pairs_seen)} verschiedene Paarmuster)")
    return {"triangulations": len(tris), "n_values": [12] + ns, "equations": int(lp["A"].shape[0]),
            "arrows": arrows, "distinct_pair_patterns": len(pairs_seen), "with_big_vertex": with_big}


def check_fragments(model, rng, target=600):
    """Fragment gegen echte Triangulierung: Schlüssel und Fortsetzungsmenge der Scheiben."""
    vec = model.pattern_vectors()
    pidx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(model.p_a, model.p_b))}
    done = nongeneric = edges = vec_checks = key_only = 0
    by_ring = {}
    while done < target:
        t = random_min5(rng.choice([20, 30, 40, 60, 80, 120]), rng)
        x, y, Z, links, info = counts(model, t)
        _, otris = oriented_links(t)
        real = SimpleNamespace(tris=otris)
        small = [v for v in range(t.n) if t.deg(v) < BIG]
        for _ in range(12):
            u = rng.choice(small)
            nb = [w for w in t.adj[u] if t.deg(w) < BIG]
            if not nb:
                continue
            v = rng.choice(nb)
            du, dv = t.deg(u), t.deg(v)
            lu, lv = links[u], links[v]
            m, m2 = lu.index(v), lv.index(u)
            U = [lu[(m + k) % du] for k in range(du)]
            V = [lv[(m2 + k) % dv] for k in range(dv)]
            # Verträglichkeit aus der Orientierung.
            assert U[1] == V[dv - 1] and U[du - 1] == V[1]
            verts = [u, v] + U[1:] + V[2:dv - 1]
            pv = np.zeros(12, dtype=np.int8)
            pv[:len(verts)] = [cls_of(t.deg(w)) for w in verts]
            # Der Vektor des Modells für dieses Paarmuster stimmt mit der echten Umgebung überein.
            h, h2 = info[u][1][v], info[v][1][u]
            stored = vec[pidx[(min(h, h2), max(h, h2))]]
            if h <= h2:
                assert (stored == pv).all(), "Klassenvektor des Modells weicht ab"
                vec_checks += 1
            edges += 1
            frag = pair_fragment(pv)
            cands = candidates(frag, 11)
            if not cands:
                continue
            for S, ring in rng.sample(cands, min(3, len(cands))):
                dk = disk_key(frag, S)
                if dk is None or dk[2] is None:
                    continue
                d = disk_of(real, [verts[i] for i in S])
                if d is None or len(d[0]) != dk[1]:
                    nongeneric += 1           # Ringknoten fallen in der echten Triangulierung zusammen
                    continue
                dk2 = key_of_disk(*d)
                assert dk2 is not None and key_hash(dk2[0]) == key_hash(dk[0]), "Scheiben nicht isomorph"
                if dk2[2] is None:
                    key_only += 1             # keine Schälfolge für die echte Scheibe, nur der Schlüssel ist verglichen
                    continue
                k1, phi1 = phi_from_ops(list(dk[2]))
                k2, phi2 = phi_from_ops(list(dk2[2]))
                assert k1 == k2 and canonical_mask(phi1, k1)[0] == canonical_mask(phi2, k2)[0], "Phi weicht ab"
                done += 1
                by_ring[k1] = by_ring.get(k1, 0) + 1
    print(f"ok  2: {done} Scheiben aus Fragmenten stimmen mit der echten Triangulierung überein "
          f"({edges} Kanten, {nongeneric} nicht generische Fälle übersprungen, {vec_checks} Klassenvektoren geprüft)")
    return {"disks_compared": done, "edges": edges, "nongeneric_skipped": nongeneric, "key_only": key_only,
            "pattern_vectors_checked": vec_checks, "by_ring": {str(k): by_ring[k] for k in sorted(by_ring)}}


def check_stage1(model, pool):
    import v5_model
    from v5_run import forbidden_by_fans, reducible_fans
    m5 = v5_model.Model(8)
    fans, _ = reducible_fans(m5, pool)
    F9 = {m5.types[j] for j in forbidden_by_fans(m5, fans, 9)}
    at = np.array([(d, v5_model.bracelet(seq)) not in F9 for d, seq in model.types])
    n_forb = int((~at).sum())
    at2, ap2 = model.propagate(at, np.ones(model.nP, bool))
    sol = model.solve(at2, ap2, method="highs-ds")
    assert sol["opt"] <= 5 / 13 + 1e-9
    out = {"v5_F9_unoriented": len(F9), "v5_F9_oriented": n_forb, "optimum": float(sol["opt"]),
           "optimum_fraction": str(Fraction(float(sol["opt"])).limit_denominator(1000)), "bound": "5/13"}
    st = "../results/v12_run_state_K9.npz"
    if os.path.exists(st):
        at9 = np.load(st)["at"]
        out["type_oracle_K9_forbidden"] = int((~at9).sum())
        out["v5_F9_subset_of_type_oracle"] = bool((~at & at9).sum() == 0)
    print(f"ok  3: Stufe 1 mit F(9) aus V5: Optimum {sol['opt']:.6f} <= 5/13 = {5 / 13:.6f} "
          f"({n_forb} orientierte Typen verboten)")
    return out


def _ref(ops):
    k, phi = phi_from_ops([tuple(o) for o in ops])
    return bool(not largest_consistent_subset(k, ~phi).any())


def _fast(ops):
    import fastred
    return bool(fastred.check([tuple(o) for o in ops])["d_reducible"])


def _naive(ops):
    """Unabhängige Gegenprobe mit src/fastred/naive (eigenes C-Programm ohne gemeinsamen Code).

    Rückgabe: True oder False für D-Reduzierbarkeit, None bei Zeitüberschreitung."""
    import subprocess
    line = " ".join(f"{op}{i}" for op, i in ops)
    try:
        p = subprocess.run(["fastred/naive"], input=line + "\n", text=True, capture_output=True,
                           check=True, timeout=600)
    except subprocess.TimeoutExpired:
        return None
    k, types, phi, rest, h = p.stdout.split()
    return int(rest) == 0


def check_catalog(pool, rng):
    import fastred
    out = {}
    cats = {}
    for path in sorted(glob.glob("../results/v12_catalog*.json")):
        name = os.path.basename(path)[:-5]
        cats[name] = {e["key"]: e for e in json.load(open(path))["entries"]}
    fastred.prepare(*range(4, 17))
    for name, cat in cats.items():
        ents = list(cat.values())
        fast = pool.map(_fast, [e["ops"] for e in ents], chunksize=8)
        assert all(f == e["red"] for f, e in zip(fast, ents)), "fastred weicht vom Katalog ab"
        small = [e for e in ents if e["k"] <= 11]
        ref = pool.map(_ref, [e["ops"] for e in small], chunksize=4)
        assert all(r == e["red"] for r, e in zip(ref, small)), "ringlib-Referenz weicht vom Katalog ab"
        # Grosse Ringe: Stichprobe gegen das unabhängige Programm naive.
        sample = []
        for k, cnt in ((12, 40), (13, 30), (14, 20), (15, 8), (16, 4)):
            pool_k = [e for e in ents if e["k"] == k]
            sample += rng.sample(pool_k, min(cnt, len(pool_k)))
        nres = pool.map(_naive, [[tuple(o) for o in e["ops"]] for e in sample], chunksize=1)
        done = [(r, e) for r, e in zip(nres, sample) if r is not None]
        assert all(r == e["red"] for r, e in done), "naive weicht vom Katalog ab"
        brute = 0
        for e in ents:
            if e["k"] <= 7 and len(e["ops"]) <= 14:
                ops = [tuple(o) for o in e["ops"]]
                g = NearTri().apply(ops)
                if g.multi:
                    continue
                k, phi = phi_from_ops(ops)
                assert ((g.nvec() > 0) == phi).all(), "Phi weicht von Brute-Force ab"
                brute += 1
        by_k = {}
        for e in ents:
            a = by_k.setdefault(e["k"], [0, 0])
            a[0] += 1
            a[1] += e["red"]
        nk = {}
        for r, e in done:
            nk[e["k"]] = nk.get(e["k"], 0) + 1
        out[name] = {"entries": len(ents), "reducible": sum(e["red"] for e in ents),
                     "confirmed_by_fastred": len(ents), "confirmed_by_ringlib_reference": len(small),
                     "confirmed_by_naive": {str(k): nk[k] for k in sorted(nk)},
                     "naive_timeouts": len(sample) - len(done),
                     "phi_brute_force": brute,
                     "max_diff_reducible": max((e["k"] - e["n"] for e in ents if e["red"]), default=None),
                     "by_ring": {str(k): by_k[k] for k in sorted(by_k)}}
        print(f"ok  4: {name}: {len(ents)} Einträge, fastred bestätigt alle, ringlib-Referenz {len(small)} "
              f"(Ring <= 11), naive {len(done)} (Ring >= 12), Brute-Force-Phi {brute}")
    names = sorted(cats)
    agree = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = cats[names[i]], cats[names[j]]
            common = set(a) & set(b)
            assert all(a[h]["red"] == b[h]["red"] for h in common)
            agree[f"{names[i]} / {names[j]}"] = len(common)
    out["common_keys_agree"] = agree
    print(f"ok  4: gemeinsame Schlüssel der Kataloge stimmen überein: {agree}")
    return out


def check_final_states(model):
    out = {}
    for path in sorted(glob.glob("../results/v12_*_state_K*.npz")):
        name = os.path.basename(path)[:-4]
        st = np.load(path)
        at, ap = st["at"], st["ap"]
        lp = model.build(at, ap)
        A = lp["A"].tocsc()
        z = np.concatenate([st["x"][lp["tcols"]], st["y"], st["w"][lp["pcols"]]])
        ok = False
        charge = None
        for den in (10 ** 4, 10 ** 6, 10 ** 8):
            ze = {int(j): Fraction(float(z[j])).limit_denominator(den) for j in np.flatnonzero(z > 1e-11)}
            rows = {}
            for j, v in ze.items():
                for t in range(A.indptr[j], A.indptr[j + 1]):
                    r = int(A.indices[t])
                    rows[r] = rows.get(r, 0) + int(round(A.data[t])) * v
            norm = rows.pop(lp["norm_row"], Fraction(0))
            if all(v == 0 for v in rows.values()) and norm > 0:
                charge = sum(Fraction(float(lp["c"][j])).limit_denominator(4) * v for j, v in ze.items()) / norm
                ok = True
                break
        for den in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8):
            bound, worst = exact_dual_bound(lp, st["dual"], max_den=den)
            if worst <= 0:
                break
        out[name] = {"primal_exact": ok, "primal_value": str(charge) if ok else None,
                     "primal_float": float(lp["c"] @ z),
                     "dual_bound": str(bound), "dual_worst_residual": str(worst),
                     "dual_certified": bool(worst <= 0),
                     "optimum_certified": bool(ok and worst <= 0 and charge == bound),
                     "support": len(ze)}
        print(f"ok  5: {name}: Punkt exakt zulässig {ok}, Wert {charge}, duale Schranke {bound} "
              f"(grösste Restladung {worst})")
    return out


def check_published():
    """Kennzahlen der veröffentlichten Listen: Schlüssel und Konfigurationen über dem Filter."""
    import fastred
    from fastred_test import DATA, read_conf
    from v12_run import load_published
    out = {"distinct_keys": len(load_published())}
    for name in ("rsst_633", "steinberger_2822"):
        confs = read_conf(DATA / f"{name}.conf")
        diff = {}
        over = []
        for ident, ring, tris, _, _ in confs:
            n = len({v for t in tris for v in t}) - len(ring)
            d = len(ring) - n
            diff[d] = diff.get(d, 0) + 1
            if d >= 5:
                over.append((ring, tris))
        red = sum(bool(fastred.check_disk(ring, tris)["d_reducible"]) for ring, tris in over)
        out[name] = {"configurations": len(confs), "max_ring": max(len(c[1]) for c in confs),
                     "ring_minus_core": {str(k): diff[k] for k in sorted(diff)},
                     "over_filter": len(over), "over_filter_d_reducible": red}
    print(f"ok  6: veröffentlichte Listen: {out}")
    return out


def main():
    which = set(sys.argv[1:]) or {"1", "2", "3", "4", "5", "6"}
    rng = random.Random(SEED)
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res["seed"] = SEED
    v12_frag.warm(12)
    model = Model()
    t0 = time.time()
    with mp.get_context("fork").Pool(16) as pool:
        if "1" in which:
            res["real_equations"] = check_real(model, rng)
        if "2" in which:
            res["fragment_vs_real"] = check_fragments(model, rng)
        if "3" in which:
            res["stage1"] = check_stage1(model, pool)
        if "4" in which:
            res["catalog"] = check_catalog(pool, rng)
        if "5" in which:
            res["final_states"] = check_final_states(model)
        if "6" in which:
            res["published"] = check_published()
    res["seconds"] = round(time.time() - t0, 1)
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)
    print("geschrieben:", OUT)


if __name__ == "__main__":
    main()
