"""Stichprobe für V7: c(T), F(T, v) und gamma_virt auf zufälligen Triangulierungen
mit Minimalgrad 5. Schreibt results/v7_sample.json."""
import json
import multiprocessing as mp
import time

from triangulations import icosahedron
from v7_count import count_c
from v7_lib import canonical_code, gammas, ring5, ring6, sample, separating

SIZES = list(range(14, 25)) + list(range(26, 61, 2)) + [70, 80]
N_C = 400        # Stichproben für c(T), n <= 60
N_C_BIG = 150    # Stichproben für c(T), n > 60
N_F = 150        # davon mit Ringmessung, nur n <= 60


def job(a):
    n, i = a
    t = icosahedron() if n == 12 else sample(n, i)
    c = count_c(t)
    deg = t.degrees()
    assert min(deg) == 5 and c > 0
    r5, r6 = [], []
    if n <= 60 and i < N_F:
        for v in range(n):
            if deg[v] == 5:
                x, y = ring5(t, v)
                g = gammas(x, y)
                assert len(set(g)) == 1, "Birkhoff-Lewis-Relation verletzt"
                assert sum(y) == c
                r5.append([v, x, y])
            elif deg[v] == 6:
                good, tot, c6 = ring6(t, v)
                assert c6 == c
                r6.append([v, good, tot])
    s3, s4 = separating(t)
    return {"n": n, "i": i, "c": c, "code": hash_code(t) if n <= 60 else None,
            "s3": s3, "s4": s4, "n5": deg.count(5), "maxdeg": max(deg), "r5": r5, "r6": r6}


def hash_code(t):
    import hashlib
    return hashlib.sha1(repr(canonical_code(t)).encode()).hexdigest()[:16]


def main():
    t0 = time.time()
    jobs = [(12, 0)] + [(n, i) for n in SIZES for i in range(N_C if n <= 60 else N_C_BIG)]
    jobs.sort(key=lambda a: (-a[0], a[1]))
    with mp.Pool(18) as pool:
        res = pool.map(job, jobs, chunksize=4)
    res.sort(key=lambda r: (r["n"], r["i"]))
    with open("../results/v7_sample.json", "w") as fh:
        json.dump({"sekunden": round(time.time() - t0), "daten": res}, fh, separators=(",", ":"))
    print(len(res), "Triangulierungen,", sum(len(r["r5"]) for r in res), "Knoten Grad 5,",
          sum(len(r["r6"]) for r in res), "Knoten Grad 6,", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
