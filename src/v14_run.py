"""V14: Schnittebenenverfahren mit getypten grossen Naben.

Ablauf je Ringschranke K (aufsteigend, die Schnitte kleinerer K bleiben gültig
und werden übernommen):
1. Typ-Orakel für alle kleinen Typen.
2. Vorab-Orakel für grosse Naben: Nabe mit einer zusammenhängenden Folge kleiner
   Nachbarn, und Folgen ohne die Nabe. Funde werden als Teilwörter verboten.
3. Schleife: LP lösen, Paarmuster und grosse Typen des Trägers an das Orakel
   geben, Funde als Schablonen verallgemeinern, bis der Träger nichts
   Verbietbares mehr enthält. Das LP wird über Zwillingsklassen gelöst (siehe
   v14_model.Model14.build). Die zurückgeführte Lösung belegt alle Paarmuster
   zwischen den aktiven Zuständen zweier Klassen, der Träger ist deshalb grösser
   als bei einer Ecke des vollen LP.

Aufruf:
    python3 v14_run.py [--variant own|own4|pub|nobig] [K ...]

own:   eigenes Orakel (fastred). Filter Ring - |S| <= 4 bis Ring 11, <= 5 ab Ring 12.
own4:  wie own, aber Filter <= 4 für alle Ringe.
pub:   wie own, zusätzlich gelten die veröffentlichten Konfigurationen als verboten.
nobig: ohne getypte grosse Naben, Ladung -Y/4, Filter <= 4 (Modell aus V12).

Schreibt results/v14_<variant>_K<K>.json, den Endzustand als .npz, den Katalog
results/v14_catalog_<variant>.json und die Schablonen grosser Naben
results/v14_templates_<variant>.json.
"""
from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import random
import sys
import time

import numpy as np

import fastred
import v12_frag
from v12_frag import disk_key, disk_of, key_of_disk, pair_fragment, type_fragment
from v12_model import BIG
from v12_run import Oracle, key_hash, load_published, match, template_of, variants
from v14_model import Model14

TOL = 1e-9
MAX_ROUNDS = 200
SEED = 14
DIFF_SMALL_RING = 4       # Filter Ring - |S| für Ring <= 11
DIFF_BIG_RING = 5         # Filter für Ring >= 12
K_LOOKUP = 0              # > 0: Kandidaten bis zu diesem Ring für den Abgleich mit den Listen


def diff_ok(ring, size):
    return ring - size <= (DIFF_SMALL_RING if ring <= 11 else DIFF_BIG_RING)


def candidates14(frag, k_ring, exclude_within=()):
    """Zusammenhängende Mengen S exakter Knoten des Fragments.

    Rückgabe: Liste (S, Ring, tested). tested heisst: Ring <= k_ring und der
    Filter Ring - |S| ist erfüllt. Kandidaten ausserhalb davon erscheinen nur,
    wenn K_LOOKUP gesetzt ist, und dienen dem Abgleich mit den Listen."""
    ids = frag.small
    m = len(ids)
    nb = {v: sum(1 << u for u in frag.adj[v]) for v in ids}
    bit = {v: 1 << v for v in ids}
    excl = [sum(1 << v for v in e) for e in exclude_within]
    lim = max(k_ring, K_LOOKUP)
    out = []
    for mask in range(1, 1 << m):
        S = 0
        N = 0
        cnt = 0
        for j in range(m):
            if mask >> j & 1:
                v = ids[j]
                S |= bit[v]
                N |= nb[v]
                cnt += 1
        ring = (N & ~S).bit_count()
        if ring < 4 or ring > lim:
            continue
        tested = ring <= k_ring and diff_ok(ring, cnt)
        if not tested and not K_LOOKUP:
            continue
        if any(S & ~e == 0 for e in excl):
            continue
        seen = S & -S
        while True:
            new = seen
            x = seen
            while x:
                b = x & -x
                new |= nb[b.bit_length() - 1] & S
                x ^= b
            if new == seen:
                break
            seen = new
        if seen != S:
            continue
        out.append(([ids[j] for j in range(m) if mask >> j & 1], ring, tested))
    return out


def key_only(frag, S):
    d = disk_of(frag, S)
    if d is None:
        return None
    old = v12_frag.SHELLING
    v12_frag.SHELLING = "none"
    try:
        return key_of_disk(*d)
    finally:
        v12_frag.SHELLING = old


def scan(frag, k_ring, exclude=()):
    """Kandidaten eines Fragments mit Schlüssel. Rückgabe: Liste (S, hash, k, ops, tested)."""
    out = []
    for S, ring, tested in candidates14(frag, k_ring, exclude):
        dk = disk_key(frag, S) if tested else key_only(frag, S)
        if dk is None:
            continue
        key, k, ops = dk
        out.append((S, key_hash(key), k, ops, tested and ops is not None))
    return out


def big_fragment(D, word):
    """Fragment einer grossen Nabe: Die Nabe hat den exakten Grad D und darf in S liegen."""
    frag = type_fragment(D, tuple(int(c) for c in word))
    frag.small = [0] + frag.small
    return frag


def scan_type(args):
    d, seq, k_ring = args
    return scan(type_fragment(d, seq), k_ring)


def scan_pair(args):
    vec, k_ring = args
    frag = pair_fragment(vec)
    return scan(frag, k_ring, ([0] + sorted(frag.adj[0]), [1] + sorted(frag.adj[1])))


def scan_big(args):
    D, word, k_ring = args
    return scan(big_fragment(D, word), k_ring)


def scan_big_set(args):
    """Schlüssel einer einzelnen Menge S im Fragment einer grossen Nabe."""
    D, word, S = args
    dk = disk_key(big_fragment(D, word), list(S))
    if dk is None or dk[2] is None:
        return None
    return key_hash(dk[0]), dk[1], dk[2]


# ---------------------------------------------------------------------------
# Schablonen für grosse Naben
# ---------------------------------------------------------------------------

def canon_items(D, items):
    """Kanonische Form einer Menge (Position, Klasse) unter Drehung und Spiegelung."""
    best = None
    for mir in (1, -1):
        for r in range(D):
            t = tuple(sorted(((mir * o + r) % D, c) for o, c in items))
            if best is None or t < best:
                best = t
    return best


def match_big(words, D, items):
    """Maske der Wörter, die die Schablone an irgendeiner Drehung oder gespiegelt enthalten."""
    out = np.zeros(len(words), dtype=bool)
    for mir in (1, -1):
        for r in range(D):
            mm = np.ones(len(words), dtype=bool)
            for o, c in items:
                mm &= words[:, (mir * o + r) % D] == c
            out |= mm
    return out


def placement(word, D, items):
    """Eine Lage (Positionen) der Schablone im Wort, oder None."""
    for mir in (1, -1):
        for r in range(D):
            if all(word[(mir * o + r) % D] == c for o, c in items):
                return [(mir * o + r) % D for o, _ in items]
    return None


class State:
    def __init__(self, model, typed):
        m = model.m
        self.at = np.ones(m.nT, dtype=bool)
        self.ap = np.ones(m.nP, dtype=bool)
        self.typed = typed
        self.big = {D: np.ones(len(model.reps[D]), dtype=bool) for D in model.big_degrees} if typed else None
        self.pair_templates = set()
        self.big_templates = {}        # (D, hub_in, items) -> dict
        self.sound_pairs = 0
        self.sound_big = 0

    def big_allowed_count(self):
        return {str(D): int(v.sum()) for D, v in self.big.items()} if self.typed else {}


def add_big_template(model, st, D, hub_in, items, info, rng):
    """Trägt eine Schablone ein und entfernt alle passenden grossen Typen.

    Stichprobe: In zufälligen passenden Typen hat die Scheibe an der Lage der
    Schablone denselben kanonischen Schlüssel."""
    items = canon_items(D, items)
    key = (D, hub_in, items)
    if key in st.big_templates:
        return 0
    st.big_templates[key] = info
    words = model.words[D]
    idx = np.flatnonzero(st.big[D])
    mask = match_big(words[idx], D, items)
    hit = idx[mask]
    for ti in rng.sample(list(hit), min(2, len(hit))):
        word = words[ti]
        pos = placement(word, D, items)
        S = ([0] if hub_in else []) + [1 + p for p in pos]
        dk = key_only(big_fragment(D, word), S)
        assert dk is not None and key_hash(dk[0]) == info["key"], ("Schablone unsauber", key, int(ti))
        st.sound_big += 1
    st.big[D][hit] = False
    return len(hit)


def run_words(D, m, wheel):
    """Wörter über {5, 6, 7} der Länge m bis auf Spiegelung (und Drehung beim vollen Rad)."""
    seen = set()
    for w in itertools.product((5, 6, 7), repeat=m):
        if wheel:
            c = min(min(w[r:] + w[:r] for r in range(m)), min(w[::-1][r:] + w[::-1][:r] for r in range(m)))
        else:
            c = min(w, w[::-1])
        if c not in seen:
            seen.add(c)
            yield c


def contains_run(word, sub, cyclic):
    """Enthält word die Folge sub (oder ihr Spiegelbild) als zusammenhängendes Teilwort?"""
    n, k = len(word), len(sub)
    if k > n:
        return False
    ext = word + word[:k - 1] if cyclic else word
    for s in (sub, sub[::-1]):
        for i in range(len(ext) - k + 1):
            if ext[i:i + k] == s:
                return True
    return False


def big_upfront(model, st, oracle, pool, k_ring, rng):
    """Vorab-Orakel für grosse Naben: Nabe mit einer zusammenhängenden Folge kleiner
    Nachbarn (hub_in) und Folgen ohne die Nabe. Funde werden als Teilwörter verboten."""
    info = {"candidates": 0, "new_tests": 0, "new_templates": 0, "types_removed": 0}
    for D in model.big_degrees:
        for hub_in in (True, False):
            known_words = [tuple(info_["word"]) for (d, h, _), info_ in st.big_templates.items()
                           if d == D and h == hub_in and info_.get("word")]
            m_max = D if hub_in else D - 2
            for m in range(1, m_max + 1):
                wheel = hub_in and m == D
                jobs = []
                for w in run_words(D, m, wheel):
                    extra = sum(c - 5 for c in w)
                    if hub_in:
                        ring = D + extra if wheel else D + 1 + extra
                        size = m + 1
                    else:
                        ring = 4 + m + extra
                        size = m
                    if ring > k_ring or ring < 4 or not diff_ok(ring, size):
                        continue
                    if any(contains_run(w, kw, wheel) for kw in known_words):
                        continue
                    word = w + (BIG,) * (D - m)
                    S = ([0] if hub_in else []) + list(range(1, m + 1))
                    jobs.append((w, word, S, ring))
                if not jobs:
                    continue
                info["candidates"] += len(jobs)
                res = pool.map(scan_big_set, [(D, word, tuple(S)) for _, word, S, _ in jobs], chunksize=4)
                items = [(r[0], r[1], len(S), r[2]) for r, (_, _, S, _) in zip(res, jobs) if r is not None]
                info["new_tests"] += oracle.resolve(items)
                for r, (w, word, S, ring) in zip(res, jobs):
                    if r is None:
                        continue
                    assert r[1] == ring, ("Ringformel", D, w, hub_in, r[1], ring)
                    if oracle.forbidden(r[0], True):
                        its = tuple((o, c) for o, c in enumerate(w))
                        src = "own" if oracle.known[r[0]]["red"] else "published"
                        removed = add_big_template(model, st, D, hub_in, its,
                                                   {"key": r[0], "ring": ring, "size": len(S), "source": src,
                                                    "word": list(w)}, rng)
                        info["new_templates"] += 1
                        info["types_removed"] += removed
                        known_words.append(w)
    return info


def type_oracle(model, st, oracle, pool, k_ring):
    m = model.m
    idx = np.flatnonzero(st.at)
    scans = pool.map(scan_type, [(m.types[ti][0], m.types[ti][1], k_ring) for ti in idx], chunksize=16)
    items = [(h, k, len(S), ops) for sc in scans for S, h, k, ops, tested in sc if tested]
    new = oracle.resolve(items)
    removed = 0
    for ti, sc in zip(idx, scans):
        if any(oracle.forbidden(h, tested) for _, h, _, _, tested in sc):
            st.at[ti] = False
            removed += 1
    return {"candidates": len(items), "new_tests": new, "types_removed": removed}


def support_summary(model, st, sol, k_ring):
    global K_LOOKUP
    m = model.m
    out = {"small_types": [{"label": m.type_label(ti), "weight": float(sol["x"][ti])}
                           for ti in sorted(np.flatnonzero(sol["x"] > TOL), key=lambda t: -sol["x"][t])],
           "y": {f"{b}|{p},{q}": float(sol["y"][i]) for i, (b, p, q) in enumerate(m.ycols) if sol["y"][i] > TOL},
           "pairs": int((sol["w"] > TOL).sum()), "big_types": []}
    if st.typed:
        for D in model.big_degrees:
            for ti in np.flatnonzero(sol["xb"][D] > TOL):
                word = model.words[D][ti]
                frag = big_fragment(D, word)
                saved = K_LOOKUP
                K_LOOKUP = 18
                try:
                    cands = candidates14(frag, k_ring)
                finally:
                    K_LOOKUP = saved
                beyond = [r for S, r, t in cands if r > k_ring and diff_ok(r, len(S))]
                out["big_types"].append({
                    "label": model.word_label(D, ti), "D": D, "word": [int(c) for c in word],
                    "weight": float(sol["xb"][D][ti]),
                    "candidates_tested": sum(1 for _, _, t in cands if t),
                    "candidates_beyond_ring": len(beyond),
                    "smallest_ring_beyond": min(beyond, default=None)})
        out["big_types"].sort(key=lambda e: -e["weight"])
    return out


def run_K(model, st, oracle, pool, k_ring, rng, log=print):
    m = model.m
    vec = model.vec
    t_start = time.time()
    tinfo = type_oracle(model, st, oracle, pool, k_ring)
    binfo = big_upfront(model, st, oracle, pool, k_ring, rng) if st.typed else {}
    st.at, st.ap = m.propagate(st.at, st.ap)
    log(f"[K={k_ring}] Typ-Orakel: {tinfo}; grosse Naben vorab: {binfo}; erlaubt: {int(st.at.sum())} kleine Typen, "
        f"{int(st.ap.sum())} Paarmuster, grosse Typen {st.big_allowed_count()}")
    rounds = []
    sol = None
    y_charge = -0.5 if st.typed else -0.25
    for rnd in range(MAX_ROUNDS):
        t0 = time.time()
        # Die Variante ohne getypte grosse Naben ist das Modell aus V12, das die
        # Symmetriezeilen für Kanten zwischen grossen Knoten nicht kennt.
        sol = model.solve(st.at, st.ap, st.big, y_charge=y_charge, bb_sym=st.typed)
        t_lp = time.time() - t0
        sup_p = np.flatnonzero(sol["w"] > TOL)
        sup_b = [(D, int(ti)) for D in (model.big_degrees if st.typed else ()) for ti in np.flatnonzero(sol["xb"][D] > TOL)]
        entry = {"round": rnd, "optimum": float(sol["opt"]), "support_small_types": int((sol["x"] > TOL).sum()),
                 "support_pairs": int(len(sup_p)), "support_big_types": len(sup_b),
                 "y_total": float(sol["y"].sum()), "lp_seconds": round(t_lp, 1),
                 "twin_classes": sol["agg_classes"], "aggregated_pair_columns": sol["agg_pairs"]}
        if sol["opt"] <= TOL:
            rounds.append(entry)
            log(f"[K={k_ring}] Runde {rnd}: Optimum {sol['opt']:.3e}")
            break
        t0 = time.time()
        # Paarmuster des Trägers.
        scans = pool.map(scan_pair, [(vec[pi], k_ring) for pi in sup_p], chunksize=2)
        items = [(h, k, len(S), ops) for sc in scans for S, h, k, ops, tested in sc if tested]
        new_tests = oracle.resolve(items)
        before_p = int(st.ap.sum())
        new_pt = 0
        for pi, sc in zip(sup_p, scans):
            for S, h, k, ops, tested in sc:
                if not oracle.forbidden(h, tested):
                    continue
                t = template_of(vec[pi], S)
                if t[:3] in st.pair_templates:
                    continue
                for tv in variants(t):
                    if tv[:3] in st.pair_templates:
                        continue
                    st.pair_templates.add(tv[:3])
                    new_pt += 1
                    mk = match(vec, tv)
                    idx = np.flatnonzero(mk)
                    for qi in rng.sample(list(idx), min(2, len(idx))):
                        dk = key_only(pair_fragment(vec[qi]), list(tv[3]))
                        assert dk is not None and key_hash(dk[0]) == h, ("Schablone unsauber", tv, int(qi))
                        st.sound_pairs += 1
                    st.ap &= ~mk
                assert not st.ap[pi]
        # Grosse Typen des Trägers.
        new_bt = 0
        removed_b = 0
        if sup_b:
            bscans = pool.map(scan_big, [(D, tuple(int(c) for c in model.words[D][ti]), k_ring) for D, ti in sup_b],
                              chunksize=1)
            items = [(h, k, len(S), ops) for sc in bscans for S, h, k, ops, tested in sc if tested]
            new_tests += oracle.resolve(items)
            for (D, ti), sc in zip(sup_b, bscans):
                for S, h, k, ops, tested in sc:
                    if not oracle.forbidden(h, tested):
                        continue
                    hub_in = 0 in S
                    its = tuple((v - 1, int(model.words[D][ti][v - 1])) for v in S if v != 0)
                    src = "own" if (tested and oracle.known.get(h, {}).get("red")) else "published"
                    n0 = len(st.big_templates)
                    removed_b += add_big_template(model, st, D, hub_in, its,
                                                  {"key": h, "ring": k, "size": len(S), "source": src,
                                                   "word": None}, rng)
                    new_bt += len(st.big_templates) - n0
        before_t = int(st.at.sum())
        st.at, st.ap = m.propagate(st.at, st.ap)
        removed_p = before_p - int(st.ap.sum())
        removed_t = before_t - int(st.at.sum())
        entry.update({"new_pair_templates": new_pt, "pairs_removed": removed_p, "new_big_templates": new_bt,
                      "big_types_removed": removed_b, "small_types_removed": removed_t, "new_tests": new_tests,
                      "oracle_seconds": round(time.time() - t0, 1)})
        rounds.append(entry)
        log(f"[K={k_ring}] Runde {rnd}: Optimum {sol['opt']:.6f}, Träger {entry['support_small_types']} kleine Typen / "
            f"{len(sup_p)} Paare / {len(sup_b)} grosse Typen, y {entry['y_total']:.3f}; entfernt {removed_p} Paare, "
            f"{removed_b} grosse Typen; LP {t_lp:.0f} s ({sol['agg_classes']} Klassen, {sol['agg_pairs']} Paarspalten), "
            f"Orakel {time.time() - t0:.0f} s")
        if removed_p + removed_b + removed_t == 0:
            break
    res = {"k_ring": k_ring, "type_oracle": tinfo, "big_upfront": binfo, "rounds": rounds,
           "final_optimum": rounds[-1]["optimum"],
           "allowed": {"small_types": int(st.at.sum()), "pairs": int(st.ap.sum()), "big_types": st.big_allowed_count()},
           "pair_templates": len(st.pair_templates), "big_templates": len(st.big_templates),
           "soundness_checks_pairs": st.sound_pairs, "soundness_checks_big": st.sound_big,
           "support": support_summary(model, st, sol, k_ring),
           "seconds": round(time.time() - t_start, 1)}
    return res, sol


def main():
    global DIFF_BIG_RING, K_LOOKUP
    args = sys.argv[1:]
    variant = "own"
    ks = []
    i = 0
    while i < len(args):
        if args[i] == "--variant":
            variant = args[i + 1]
            i += 2
        else:
            ks.append(int(args[i]))
            i += 1
    ks = sorted(ks or [9, 10, 11, 12, 14, 16])
    typed = variant != "nobig"
    if variant in ("own4", "nobig"):
        DIFF_BIG_RING = 4
    pub = {}
    if variant == "pub":
        pub = load_published()
        K_LOOKUP = 16
    fastred.prepare(*range(4, max(ks) + 1))
    v12_frag.SHELLING = "fastred"
    model = Model14()
    rng = random.Random(SEED)
    st = State(model, typed)
    with mp.get_context("fork").Pool(16) as pool:
        oracle = Oracle(pool, v12_frag.reducible_ops_fastred, f"../results/v14_catalog_{variant}.json", pub)
        oracle.load()
        for k_ring in ks:
            res, sol = run_K(model, st, oracle, pool, k_ring, rng)
            res["variant"] = variant
            with open(f"../results/v14_{variant}_K{k_ring}.json", "w") as f:
                json.dump(res, f, indent=1)
            arrays = {"at": st.at, "ap": st.ap, "x": sol["x"], "w": sol["w"], "y": sol["y"], "dual": sol["dual"]}
            if typed:
                for D in model.big_degrees:
                    arrays[f"big{D}"] = st.big[D]
                    arrays[f"xb{D}"] = sol["xb"][D]
            np.savez_compressed(f"../results/v14_{variant}_state_K{k_ring}.npz", **arrays)
            oracle.save()
            with open(f"../results/v14_templates_{variant}.json", "w") as f:
                json.dump([{"D": D, "hub_in": h, "items": [list(x) for x in it], **info}
                           for (D, h, it), info in st.big_templates.items()], f)
            print(f"[K={k_ring}] fertig: Optimum {res['final_optimum']:.6f} nach {len(res['rounds'])} Runden, "
                  f"{res['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
