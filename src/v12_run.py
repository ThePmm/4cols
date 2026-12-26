"""V12: LP der Stufe 1.5 mit Reduzierbarkeits-Orakel als Schnittebenenverfahren.

Ablauf je Ringschranke K:
1. Typ-Orakel: Jeder Typ, dessen Fragment eine D-reduzierbare Scheibe mit Ring
   <= K enthält, wird verboten.
2. Schleife: LP lösen, die Paarmuster im Träger an das Orakel geben, jeden Fund
   zu einer Schablone verallgemeinern und alle passenden Paarmuster verbieten.
3. Ende, wenn kein Paarmuster im Träger mehr verboten wird oder das Optimum 0 ist.

Aufruf:
    python3 v12_run.py [--oracle python|fastred] [--shelling fastred] [--published] [--diff N] [K ...]

Das Python-Orakel (ringlib-Tabellen, Ring bis 11) schreibt
results/v12_run_K<K>.json und results/v12_catalog.json. Das Orakel fastred
(C-Bibliothek, Ring bis 18) schreibt results/v12_fast_K<K>.json und
results/v12_catalog_fast.json. Mit --published gelten zusätzlich die
veröffentlichten Konfigurationen aus src/fastred/data als verboten, die Dateien
heissen dann results/v12_pub_K<K>.json. Mit --diff N wird der Filter
Ring - |S| <= 4 durch Ring - |S| <= N ersetzt (Dateien mit Zusatz _diffN).
Mit --oracle python --shelling fastred rechnet die Python-Hülle auf den
Schälfolgen von fastred (Dateien v12_pyfs_K<K>.json).
"""
from __future__ import annotations

import hashlib
import json
import multiprocessing as mp
import os
import random
import sys
import time

import numpy as np

import v12_frag
from v12_frag import candidates, disk_key, pair_fragment, type_fragment
from v12_model import BIG, Model

TOL = 1e-9
MAX_ROUNDS = 400
SEED = 12
K_PUBLISHED = 16        # grösster Ring in den veröffentlichten Listen


def key_hash(key):
    return hashlib.sha1(repr(key).encode()).hexdigest()[:20]


class Oracle:
    """Zwischenspeicher für D-Reduzierbarkeit, nach kanonischem Scheibenschlüssel."""

    def __init__(self, pool, test, path, published=None):
        self.pool = pool
        self.test = test
        self.path = path
        self.known = {}       # hash -> {"red": bool, "k": int, "n": int, "ops": [...]}
        self.published = published or {}

    def load(self):
        if os.path.exists(self.path):
            for e in json.load(open(self.path))["entries"]:
                self.known[e["key"]] = {"red": e["red"], "k": e["k"], "n": e["n"],
                                        "ops": [tuple(o) for o in e["ops"]]}

    def save(self):
        ent = [{"key": h, "red": v["red"], "k": v["k"], "n": v["n"], "ops": [list(o) for o in v["ops"]]}
               for h, v in sorted(self.known.items())]
        with open(self.path, "w") as f:
            json.dump({"entries": ent}, f)

    def resolve(self, items):
        """items: Liste von (hash, k, n, ops). Testet alle unbekannten Schlüssel im Pool."""
        todo = {}
        for h, k, n, ops in items:
            if ops is not None and h not in self.known and h not in todo:
                todo[h] = (k, n, ops)
        if todo:
            hs = sorted(todo, key=lambda h: -todo[h][0])
            res = self.pool.map(self.test, [todo[h][2] for h in hs], chunksize=2)
            for h, r in zip(hs, res):
                k, n, ops = todo[h]
                self.known[h] = {"red": bool(r), "k": k, "n": n, "ops": list(ops)}
        return len(todo)

    def forbidden(self, h, tested):
        """Ist die Scheibe verboten? tested: Sie liegt im Bereich des eigenen Orakels."""
        if h in self.published:
            return True
        return tested and h in self.known and self.known[h]["red"]


def scan(frag, k_ring, exclude, k_lookup):
    """Alle Kandidaten eines Fragments mit Schlüssel.

    Bis Ring k_ring und Ring - |S| <= 4 liefert die Funktion Schlüssel samt
    Schälfolge für den eigenen Test. Darüber hinaus bis Ring k_lookup liefert sie
    nur Schlüssel (für den Abgleich mit den veröffentlichten Listen).
    Rückgabe: Liste (S, hash, k, ops, tested) und die Zahl der Scheiben ohne Schälfolge."""
    out = []
    bad = 0
    lim = max(k_ring, k_lookup)
    saved = v12_frag.K_DIFF_MAX
    if k_lookup:
        v12_frag.K_DIFF_MAX = 99
    try:
        cands = candidates(frag, lim, exclude_within=exclude)
    finally:
        v12_frag.K_DIFF_MAX = saved
    for S, ring in cands:
        tested = ring <= k_ring and ring - len(S) <= saved
        if tested:
            dk = disk_key(frag, S)
            if dk is None:
                continue
            key, k, ops = dk
            if ops is None:
                bad += 1
        else:
            d = v12_frag.disk_of(frag, S)
            if d is None:
                continue
            old = v12_frag.SHELLING
            v12_frag.SHELLING = "none"
            try:
                key, k, ops = v12_frag.key_of_disk(*d)
            finally:
                v12_frag.SHELLING = old
        out.append((S, key_hash(key), k, ops, tested))
    return out, bad


K_LOOKUP = 0


def scan_type(args):
    d, seq, k_ring = args
    return scan(type_fragment(d, seq), k_ring, (), K_LOOKUP)


def scan_pair(args):
    vec, k_ring = args
    frag = pair_fragment(vec)
    excl = ([0] + sorted(frag.adj[0]), [1] + sorted(frag.adj[1]))
    return scan(frag, k_ring, excl, K_LOOKUP)


# ---------------------------------------------------------------------------
# Schablonen
# ---------------------------------------------------------------------------

def template_of(vec, S):
    """Schablone eines Fundes: (du, dv, Paare (Kernnummer, Klasse), S).

    Festgelegt werden die Klassen aller Knoten in S. Ein gemeinsamer Nachbar w von
    u und v, der nicht in S liegt, aber dessen beide Randnachbarn in S liegen, wird
    mit seiner Klasse aufgenommen. Bei Klasse 5 fallen dort zwei frische Knoten
    zusammen, das ändert die Scheibe von S."""
    du, dv = int(vec[0]), int(vec[1])
    items = {0: du, 1: dv}
    for v in S:
        items[v] = int(vec[v])
    boundary = list(range(2, du + 1)) + list(range(du + 1, du + dv - 2))
    L = len(boundary)
    Sset = set(S)
    for w in (2, du):
        if w not in Sset:
            j = boundary.index(w)
            if boundary[j - 1] in Sset and boundary[(j + 1) % L] in Sset:
                items[w] = int(vec[w])
    return (du, dv, tuple(sorted(items.items())), tuple(sorted(S)))


def mirror_id(du, dv, i):
    """Spiegelbild: U_k -> U_{du-k}, V_k -> V_{dv-k}. Kernnummern: U_k = 1 + k, V_k = du - 1 + k."""
    if i < 2:
        return i
    if i <= du:
        return du + 2 - i
    k = i - du + 1
    return du - 1 + dv - k


def swap_id(du, dv, i):
    """Rollentausch von u und v: Das alte U_k ist das neue V_k und umgekehrt."""
    if i == 0:
        return 1
    if i == 1:
        return 0
    if i <= du:
        k = i - 1
        if k == 1:
            return dv              # V'_1 = U'_{dv-1}
        if k == du - 1:
            return 2               # V'_{du-1} = U'_1
        return dv - 1 + k
    k = i - du + 1
    return 1 + k


def mirror_template(t):
    du, dv, items, S = t
    return (du, dv, tuple(sorted((mirror_id(du, dv, i), c) for i, c in items)),
            tuple(sorted(mirror_id(du, dv, i) for i in S)))


def swap_template(t):
    du, dv, items, S = t
    return (dv, du, tuple(sorted((swap_id(du, dv, i), c) for i, c in items)),
            tuple(sorted(swap_id(du, dv, i) for i in S)))


def variants(t):
    m = mirror_template(t)
    return {t, m, swap_template(t), swap_template(m)}


def match(vec, t):
    """Maske aller Paarmuster, die auf die Schablone passen."""
    mask = np.ones(len(vec), dtype=bool)
    for i, c in t[2]:
        mask &= vec[:, i] == c
    return mask


# ---------------------------------------------------------------------------
# Hauptablauf
# ---------------------------------------------------------------------------

def type_oracle(model, oracle, k_ring, pool):
    """Verbotene Typen: Typfragment enthält eine verbotene Scheibe."""
    scans = pool.map(scan_type, [(d, seq, k_ring) for d, seq in model.types], chunksize=16)
    items = [(h, k, len(S), ops) for sc, _ in scans for S, h, k, ops, tested in sc if tested]
    new = oracle.resolve(items)
    allowed = np.ones(model.nT, dtype=bool)
    by_pub = 0
    for ti, (sc, _) in enumerate(scans):
        own = any(oracle.forbidden(h, tested) for _, h, _, _, tested in sc)
        if own:
            allowed[ti] = False
            if not any(tested and oracle.known.get(h, {}).get("red") for _, h, _, _, tested in sc):
                by_pub += 1
    bad = sum(b for _, b in scans)
    return allowed, {"candidates": len(items), "new_tests": new, "untestable": bad,
                     "types_forbidden_only_by_published": by_pub}


def run(model, vec, oracle, pool, k_ring, rng, log=print):
    t_start = time.time()
    at, tinfo = type_oracle(model, oracle, k_ring, pool)
    ap = np.ones(model.nP, dtype=bool)
    at, ap = model.propagate(at, ap)
    log(f"[K={k_ring}] Typ-Orakel: {int((~at).sum())} von {model.nT} Typen verboten, "
        f"{tinfo['candidates']} Kandidaten, {tinfo['new_tests']} neue Tests; "
        f"{int(ap.sum())} Paarmuster bleiben")
    rounds = []
    templates = set()
    sound_checks = 0
    untestable = tinfo["untestable"]
    sol = None
    for rnd in range(MAX_ROUNDS):
        t0 = time.time()
        sol = model.solve(at, ap, method="highs-ds")
        t_lp = time.time() - t0
        sup_t = np.flatnonzero(sol["x"] > TOL)
        sup_p = np.flatnonzero(sol["w"] > TOL)
        entry = {"round": rnd, "optimum": float(sol["opt"]), "support_types": int(len(sup_t)),
                 "support_pairs": int(len(sup_p)), "allowed_types": int(at.sum()),
                 "allowed_pairs": int(ap.sum()), "lp_seconds": round(t_lp, 2)}
        if sol["opt"] <= TOL:
            entry.update({"new_templates": 0, "pairs_removed": 0, "new_tests": 0, "support_pairs_hit": 0})
            rounds.append(entry)
            log(f"[K={k_ring}] Runde {rnd}: Optimum {sol['opt']:.3e}")
            break
        t0 = time.time()
        scans = pool.map(scan_pair, [(vec[pi], k_ring) for pi in sup_p], chunksize=2)
        items = [(h, k, len(S), ops) for sc, _ in scans for S, h, k, ops, tested in sc if tested]
        new_tests = oracle.resolve(items)
        untestable += sum(b for _, b in scans)
        before = int(ap.sum())
        new_templates = 0
        hit_pairs = 0
        for pi, (sc, _) in zip(sup_p, scans):
            hit = False
            for S, h, k, ops, tested in sc:
                if not oracle.forbidden(h, tested):
                    continue
                hit = True
                t = template_of(vec[pi], S)
                if t[:3] in templates:
                    continue
                for tv in variants(t):
                    if tv[:3] in templates:
                        continue
                    templates.add(tv[:3])
                    new_templates += 1
                    m = match(vec, tv)
                    # Stichprobe: Passende Muster müssen dieselbe Scheibe an derselben Stelle haben.
                    idx = np.flatnonzero(m)
                    for qi in rng.sample(list(idx), min(3, len(idx))):
                        d = v12_frag.disk_of(pair_fragment(vec[qi]), list(tv[3]))
                        assert d is not None, ("Schablone unsauber", tv, int(qi))
                        old = v12_frag.SHELLING
                        v12_frag.SHELLING = "none"
                        try:
                            dk = v12_frag.key_of_disk(*d)
                        finally:
                            v12_frag.SHELLING = old
                        assert dk is not None and key_hash(dk[0]) == h, ("Schablone unsauber", tv, int(qi))
                        sound_checks += 1
                    ap &= ~m
                assert not ap[pi], "Schablone trifft ihr eigenes Muster nicht"
            hit_pairs += hit
        at, ap = model.propagate(at, ap)
        removed = before - int(ap.sum())
        entry.update({"new_templates": new_templates, "pairs_removed": removed, "new_tests": new_tests,
                      "support_pairs_hit": hit_pairs, "oracle_seconds": round(time.time() - t0, 2)})
        rounds.append(entry)
        log(f"[K={k_ring}] Runde {rnd}: Optimum {sol['opt']:.6f}, Träger {len(sup_t)} Typen / {len(sup_p)} Paare, "
            f"{hit_pairs} getroffen, {new_templates} neue Schablonen, {removed} Paarmuster entfernt, "
            f"LP {t_lp:.1f} s, Orakel {time.time() - t0:.1f} s")
        if removed == 0:
            break
    return {"k_ring": k_ring, "type_oracle": tinfo, "forbidden_types": int(model.nT - at.sum()),
            "rounds": rounds, "templates": len(templates), "soundness_checks": sound_checks,
            "untestable": untestable, "seconds": round(time.time() - t_start, 1)}, at, ap, sol


def describe_support(model, vec, sol, oracle, k_ring, pool):
    """Beschreibt die Paarmuster im letzten Träger und warum das Orakel sie nicht verbietet.

    Für jedes Muster werden alle Kandidaten bis Ring 18 mit Ring - |S| <= 4
    gezählt: wie viele bis zur Ringschranke getestet und nicht reduzierbar sind,
    und wie viele wegen eines grösseren Rings nicht getestet werden."""
    sup_p = np.flatnonzero(sol["w"] > TOL)
    out = []
    for pi in sup_p:
        v = vec[pi]
        du, dv = int(v[0]), int(v[1])
        n_core = du + dv - 2
        frag = pair_fragment(v)
        excl = ([0] + sorted(frag.adj[0]), [1] + sorted(frag.adj[1]))
        rings = [ring for S, ring in candidates(frag, 18, exclude_within=excl)]
        out.append({
            "du": du, "dv": dv,
            "U": [int(x) for x in v[2:du + 1]], "V": [int(x) for x in v[du + 1:n_core]],
            "weight": float(sol["w"][pi]),
            "big_neighbours": int(sum(1 for x in v[2:n_core] if x == BIG)),
            "small_core": len(frag.small),
            "candidates_within_bound": sum(1 for r in rings if r <= k_ring),
            "candidates_beyond_bound": sum(1 for r in rings if r > k_ring),
            "smallest_ring_beyond_bound": min((r for r in rings if r > k_ring), default=None),
        })
    out.sort(key=lambda e: -e["weight"])
    return out


def load_published():
    """Kanonische Schlüssel der veröffentlichten reduzierbaren Konfigurationen."""
    from fastred_test import DATA, read_conf
    pub = {}
    for name in ("rsst_633", "steinberger_2822"):
        for ident, ring, tris, _, _ in read_conf(DATA / f"{name}.conf"):
            ring, tris = v12_frag.orient_disk(ring, tris)
            old = v12_frag.SHELLING
            v12_frag.SHELLING = "none"
            try:
                dk = v12_frag.key_of_disk(ring, tris)
            finally:
                v12_frag.SHELLING = old
            assert dk is not None, (name, ident)
            pub.setdefault(key_hash(dk[0]), []).append(f"{name}:{ident}")
    return pub


def main():
    global K_LOOKUP
    args = sys.argv[1:]
    mode = "python"
    published = False
    diff = None
    shelling = None
    ks = []
    i = 0
    while i < len(args):
        if args[i] == "--oracle":
            mode = args[i + 1]
            i += 2
        elif args[i] == "--published":
            published = True
            i += 1
        elif args[i] == "--shelling":
            shelling = args[i + 1]
            i += 2
        elif args[i] == "--diff":
            diff = int(args[i + 1])
            i += 2
        else:
            ks.append(int(args[i]))
            i += 1
    ks = ks or [9, 10, 11]
    if mode == "python":
        assert max(ks) <= 11, "das Python-Orakel reicht bis Ring 11"
        v12_frag.warm(12)
        test = v12_frag.reducible_ops
        cat, prefix = "../results/v12_catalog.json", "v12_run"
        if shelling == "fastred":
            # Python-Hülle mit den Schälfolgen von fastred: gleiche Scheiben wie das C-Orakel.
            v12_frag.SHELLING = "fastred"
            cat, prefix = "../results/v12_catalog_pyfs.json", "v12_pyfs"
    else:
        import fastred
        fastred.prepare(*range(4, max(ks) + 1))
        v12_frag.SHELLING = "fastred"
        test = v12_frag.reducible_ops_fastred
        cat, prefix = "../results/v12_catalog_fast.json", "v12_fast"
    if diff is not None:
        # Empfindlichkeitslauf: anderer Filter für Ring - |S|. Eigener Dateiname, gleicher Katalog.
        v12_frag.K_DIFF_MAX = diff
        prefix = f"{prefix}_diff{diff}"
    pub = {}
    if published:
        pub = load_published()
        K_LOOKUP = K_PUBLISHED
        prefix = "v12_pub"
        cat = "../results/v12_catalog_pub.json"
        print(f"veröffentlichte Konfigurationen: {len(pub)} verschiedene Schlüssel")
    model = Model()
    vec = model.pattern_vectors()
    rng = random.Random(SEED)
    with mp.get_context("fork").Pool(16) as pool:
        oracle = Oracle(pool, test, cat, pub)
        oracle.load()
        for k_ring in ks:
            res, at, ap, sol = run(model, vec, oracle, pool, k_ring, rng)
            res["oracle"] = mode
            res["published"] = published
            res["final_optimum"] = res["rounds"][-1]["optimum"]
            res["final_support_types"] = [
                {"label": model.type_label(ti), "weight": float(sol["x"][ti])}
                for ti in sorted(np.flatnonzero(sol["x"] > TOL), key=lambda t: -sol["x"][t])]
            res["final_support_y"] = float(sol["y"].sum())
            res["final_support_pairs"] = describe_support(model, vec, sol, oracle, k_ring, pool)
            np.savez_compressed(f"../results/{prefix}_state_K{k_ring}.npz", at=at, ap=ap, x=sol["x"],
                                w=sol["w"], y=sol["y"], dual=sol["dual"])
            with open(f"../results/{prefix}_K{k_ring}.json", "w") as f:
                json.dump(res, f, indent=1)
            oracle.save()
            print(f"[K={k_ring}] fertig: Optimum {res['final_optimum']:.6f} nach {len(res['rounds'])} Runden, "
                  f"{res['seconds']} s; Katalog {sum(1 for v in oracle.known.values() if v['red'])} reduzierbare "
                  f"von {len(oracle.known)} Scheiben")


if __name__ == "__main__":
    main()
