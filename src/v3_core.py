"""V3: Zustandsraum der Fortsetzungsmengen unter den Schäl-Operatoren.

Ein Zustand ist (k, Phi). Phi ist eine Menge von Ringtypen des Rings C_k. Die
Übergänge sind E_i (k -> k+1, nur für k < K) und C_i (k -> k-1, nur für
k >= 4). Dieses Modul stellt bereit:

- Stapelverarbeitung von Mengen als Bitmatrizen (eine Zeile je Menge),
- kanonische Vertreter unter der Diedergruppe,
- die volle Erreichbarkeitssuche `full_reach`,
- das Antichain-Verfahren `antichain_reach` für die inklusionsminimalen Mengen,
- die Rekonstruktion eines Zeugen (Graph) aus den Elternzeigern.

Semantik der Übergänge: C_i wird auf jede Menge angewendet, auch wenn die
Sehne (v_{i-1}, v_{i+1}) im Graphen schon existiert. Der Zustand gehört dann zu
einem ebenen Graphen mit dem Ring als Aussenkreis, dessen innere Flächen nicht
alle Dreiecke sind. Die Variante `strict=True` lässt C_i nur zu, wenn Phi einen
Typ mit c(i-1) = c(i+1) enthält. Für realisierbare Mengen ist das nach dem
Vierfarbensatz gleichwertig dazu, dass die Sehne noch fehlt.
"""
from __future__ import annotations

import heapq
import time

import numpy as np

from ringlib import (C_table, E_table, NearTri, dihedral_perms, n_types, ring_types)

FULL = np.uint64(0xFFFFFFFFFFFFFFFF)


# ---------------------------------------------------------------------------
# Bitmatrizen
# ---------------------------------------------------------------------------

def n_words(k):
    return (n_types(k) + 63) // 64


def pack(arr):
    """(n, T) bool -> (n, W) uint64. Bit t liegt in Wort t // 64."""
    n, T = arr.shape
    W = (T + 63) // 64
    pb = np.packbits(arr, axis=1, bitorder='little')
    pad = W * 8 - pb.shape[1]
    if pad:
        pb = np.concatenate([pb, np.zeros((n, pad), np.uint8)], axis=1)
    return np.ascontiguousarray(pb).view('<u8')


def unpack(words, T):
    pb = np.ascontiguousarray(words).view(np.uint8).reshape(words.shape[0], -1)
    return np.unpackbits(pb, axis=1, bitorder='little')[:, :T].astype(bool)


def words_to_int(row):
    return int.from_bytes(np.ascontiguousarray(row).tobytes(), 'little')


def int_to_words(x, W):
    return np.frombuffer(x.to_bytes(8 * W, 'little'), dtype='<u8').copy()


def int_to_bool(x, k):
    return unpack(int_to_words(x, n_words(k))[None, :], n_types(k))[0]


def type_multiplicity(k):
    """Anzahl konkreter Ringfärbungen je Typ: 4!/(4-c)! bei c benutzten Farben."""
    return np.array([{2: 12, 3: 24, 4: 24}[max(t) + 1] for t in ring_types(k)], np.int64)


def psi(key, k):
    """Anzahl der konkreten Ringfärbungen in einer Menge von Typen."""
    return int(type_multiplicity(k)[int_to_bool(key, k)].sum())


def all_images(arr, k):
    """Alle Diederbilder: Rückgabe (G, n, W) uint64."""
    out = []
    for (_, _, perm) in dihedral_perms(k):
        img = np.empty_like(arr)
        img[:, perm] = arr
        out.append(pack(img))
    return np.stack(out)


def canon_batch(arr, k):
    """Kanonischer Vertreter je Zeile: das Diederbild mit dem kleinsten
    Ganzzahlwert, bei Gleichstand das erste Gruppenelement. Stimmt mit
    ringlib.canonical_mask überein. Rückgabe: (n, W) Wörter und (n,) Index."""
    im = all_images(arr, k)
    G, n, W = im.shape
    cand = np.ones((G, n), bool)
    for w in range(W - 1, -1, -1):
        vals = np.where(cand, im[:, :, w], FULL)
        cand &= vals == vals.min(axis=0)
    g = cand.argmax(axis=0)
    return im[g, np.arange(n)], g


def keys_of(words):
    if words.shape[1] == 1:
        return words[:, 0].tolist()
    return [words_to_int(r) for r in words]


# ---------------------------------------------------------------------------
# Operatoren auf Stapeln
# ---------------------------------------------------------------------------

def E_batch(arr, k, i):
    e = E_table(k, i)
    out = np.zeros((arr.shape[0], len(e)), bool)
    m = e >= 0
    out[:, m] = arr[:, e[m]]
    return out


def C_batch(arr, k, i):
    a, b = C_table(k, i)
    return arr[:, a] | arr[:, b]


def eq_mask(k, i):
    """Typen mit c(i-1) = c(i+1)."""
    return np.array([t[(i - 1) % k] == t[(i + 1) % k] for t in ring_types(k)], bool)


def successors(arr, k, K, strict=False):
    """Alle Nachfolger eines Stapels. Liefert Tupel (k_neu, op, i, Zeilenindex, Mengen)."""
    n = arr.shape[0]
    idx = np.arange(n)
    if k < K:
        for i in range(k):
            yield k + 1, 'E', i, idx, E_batch(arr, k, i)
    if k >= 4:
        for i in range(k):
            if strict:
                ok = arr[:, eq_mask(k, i)].any(axis=1)
                if not ok.any():
                    continue
                yield k - 1, 'C', i, idx[ok], C_batch(arr[ok], k, i)
            else:
                yield k - 1, 'C', i, idx, C_batch(arr, k, i)


# ---------------------------------------------------------------------------
# Volle Erreichbarkeit
# ---------------------------------------------------------------------------

def full_reach(K, strict=False, max_states=None, time_limit=None, verbose=False):
    """Alle erreichbaren Zustände mit Ring <= K bis auf Diedersymmetrie.

    Rückgabe: dict k -> Menge kanonischer Schlüssel (int), dazu ein Statusdict."""
    t0 = time.time()
    seen = {k: set() for k in range(3, K + 1)}
    seen[3].add(1)
    frontier = {3: np.ones((1, 1), bool)}
    status = {"complete": True, "empty_reached": False, "rounds": 0}
    while frontier:
        status["rounds"] += 1
        new = {}
        for k, arr in frontier.items():
            for k2, _, _, _, out in successors(arr, k, K, strict):
                if not out.any(axis=1).all():
                    status["empty_reached"] = True
                can, _ = canon_batch(out, k2)
                can = np.unique(can, axis=0)
                keys = keys_of(can)
                fresh = [j for j, key in enumerate(keys) if key not in seen[k2]]
                if fresh:
                    for j in fresh:
                        seen[k2].add(keys[j])
                    new.setdefault(k2, []).append(can[fresh])
        frontier = {k: unpack(np.concatenate(v), n_types(k)) for k, v in new.items()}
        total = sum(len(s) for s in seen.values())
        if verbose:
            print(f"  Runde {status['rounds']}: {total} Zustände, "
                  f"Front {sum(a.shape[0] for a in frontier.values())}, "
                  f"{time.time() - t0:.1f}s", flush=True)
        if (max_states and total > max_states) or (time_limit and time.time() - t0 > time_limit):
            status["complete"] = False
            break
    status["seconds"] = time.time() - t0
    return seen, status


# ---------------------------------------------------------------------------
# Antichain der minimalen Mengen
# ---------------------------------------------------------------------------

class Antichain:
    """Minimale Mengen zu festem k, gespeichert mit allen Diederbildern.

    Weil alle Bilder jedes Elements gespeichert sind, genügt für den Test
    «ein Bild von a liegt in s» ein Vergleich von s mit jeder Zeile."""

    def __init__(self, k):
        self.k = k
        self.W = n_words(k)
        self.G = 2 * k
        self.rows = np.zeros((1024, self.W), np.uint64)
        self.owner = np.zeros(1024, np.int64)
        self.alive = np.zeros(1024, bool)
        self.n_rows = 0
        self.elems = {}     # id -> kanonischer Schlüssel
        self.key_to_id = {}
        self.next_id = 0

    def _grow(self, need):
        cap = self.rows.shape[0]
        if self.n_rows + need <= cap:
            return
        if (~self.alive[:self.n_rows]).sum() > cap // 2:
            keep = np.flatnonzero(self.alive[:self.n_rows])
            m = len(keep)
            self.rows[:m] = self.rows[keep]
            self.owner[:m] = self.owner[keep]
            self.alive[:m] = True
            self.alive[m:] = False
            self.n_rows = m
            if self.n_rows + need <= cap:
                return
        new_cap = max(2 * cap, self.n_rows + need)
        for name in ("rows", "owner", "alive"):
            old = getattr(self, name)
            new = np.zeros((new_cap,) + old.shape[1:], old.dtype)
            new[:cap] = old
            setattr(self, name, new)

    def has_subset_of(self, s):
        """Gibt es ein Element, von dem ein Diederbild in s liegt?"""
        # Wortweise filtern: nach dem ersten Wort bleiben meist nur wenige Zeilen.
        r = self.rows[:self.n_rows]
        ns = ~s
        idx = np.flatnonzero(((r[:, 0] & ns[0]) == 0) & self.alive[:self.n_rows])
        for w in range(1, self.W):
            if len(idx) == 0:
                return False
            idx = idx[(r[idx, w] & ns[w]) == 0]
        return len(idx) > 0

    def remove_supersets_of(self, s):
        r = self.rows[:self.n_rows]
        idx = np.flatnonzero(((s[0] & ~r[:, 0]) == 0) & self.alive[:self.n_rows])
        for w in range(1, self.W):
            if len(idx) == 0:
                break
            idx = idx[(s[w] & ~r[idx, w]) == 0]
        gone = set(self.owner[idx].tolist())
        if gone:
            dead = np.isin(self.owner[:self.n_rows], list(gone))
            self.alive[:self.n_rows][dead] = False
            for e in gone:
                del self.key_to_id[self.elems.pop(e)]
        return gone

    def add(self, key, image_rows):
        """image_rows: (G, W) alle Diederbilder des neuen Elements."""
        uniq = np.unique(image_rows, axis=0)
        self._grow(len(uniq))
        e = self.next_id
        self.next_id += 1
        a, b = self.n_rows, self.n_rows + len(uniq)
        self.rows[a:b] = uniq
        self.owner[a:b] = e
        self.alive[a:b] = True
        self.n_rows = b
        self.elems[e] = key
        self.key_to_id[key] = e
        return e

    def keys(self):
        return sorted(self.elems.values())

    def image_matrix(self):
        return self.rows[:self.n_rows][self.alive[:self.n_rows]]


def antichain_reach(K, max_pops=None, time_limit=None, verbose=False):
    """Inklusionsminimale erreichbare Mengen je k für Ringschranke K.

    Korrektheit: E_i und C_i sind monoton bezüglich Inklusion und vertauschen
    mit der Diedergruppe (bis auf Umbenennung von i). Behauptung: Am Ende gibt
    es zu jeder erreichbaren Menge r ein Element a der Antichain, von dem ein
    Diederbild in r liegt. Beweis durch Induktion über die Länge der Herleitung
    von r = op(r'). Zu r' gibt es nach Induktionsannahme ein a' in der
    End-Antichain. Jedes Element der End-Antichain wurde expandiert, also wurde
    op(a') erzeugt, und ein Bild davon liegt in r. Beim Einfügen wurde op(a')
    entweder aufgenommen oder verworfen, weil schon ein kleineres Element da
    war. Elemente verschwinden nur, wenn ein kleineres aufgenommen wird. Also
    liegt am Ende ein Element unter op(a') und damit unter r. Die Antichain
    besteht aus erreichbaren Mengen und ist deshalb genau die Menge der
    minimalen Elemente der vollen erreichbaren Familie.

    Rückgabe: dict k -> Antichain, Elternzeiger, Statusdict."""
    t0 = time.time()
    chains = {k: Antichain(k) for k in range(3, K + 1)}
    parent = {}          # (k, key) -> (k_eltern, key_eltern, op, i, g) oder None
    start = np.ones((1, 1), bool)
    chains[3].add(1, pack(start))
    parent[(3, 1)] = None
    heap = [(1, 3, 1)]   # (Anzahl Typen, k, Schlüssel): kleine Mengen zuerst
    status = {"complete": True, "empty_reached": False, "pops": 0, "inserted": 1,
              "discarded": 0, "removed": 0}
    while heap:
        _, k, key = heapq.heappop(heap)
        if key not in chains[k].key_to_id:
            continue     # inzwischen von einer kleineren Menge verdrängt
        status["pops"] += 1
        arr = int_to_bool(key, k)[None, :]
        for k2, op, i, _, out in successors(arr, k, K):
            if not out.any():
                status["empty_reached"] = True
            im = all_images(out, k2)[:, 0, :]          # (G, W)
            ints = keys_of(im)
            g = min(range(len(ints)), key=lambda j: ints[j])
            key2 = ints[g]
            ch = chains[k2]
            if key2 in ch.key_to_id:
                continue
            s = im[g]
            if ch.has_subset_of(s):
                status["discarded"] += 1
                continue
            status["removed"] += len(ch.remove_supersets_of(s))
            ch.add(key2, im)
            parent[(k2, key2)] = (k, key, op, i, g)
            status["inserted"] += 1
            heapq.heappush(heap, (int(out.sum()), k2, key2))
        if verbose and status["pops"] % 2000 == 0:
            print(f"  {status['pops']} expandiert, Grössen "
                  f"{ {k: len(c.elems) for k, c in chains.items()} }, Halde {len(heap)}, "
                  f"{time.time() - t0:.1f}s", flush=True)
        if (max_pops and status["pops"] >= max_pops) or (time_limit and time.time() - t0 > time_limit):
            status["complete"] = False
            break
    status["seconds"] = time.time() - t0
    return chains, parent, status


# ---------------------------------------------------------------------------
# Zeugen
# ---------------------------------------------------------------------------

def witness(parent, k, key):
    """Baut den Graphen zu einem Zustand aus den Elternzeigern.

    Der Ring des Ergebnisses steht im kanonischen Rahmen des Zustands, sodass
    `nvec() > 0` genau die gespeicherte Menge ergibt."""
    chain = []
    cur = (k, key)
    while parent[cur] is not None:
        pk, pkey, op, i, g = parent[cur]
        chain.append((cur[0], op, i, g))
        cur = (pk, pkey)
    g_obj = NearTri()
    steps = []
    for (k2, op, i, g) in reversed(chain):
        (g_obj.E if op == 'E' else g_obj.C)(i)
        f, r, _ = dihedral_perms(k2)[g]
        g_obj.transform_ring(f, r)
        steps.append((op, i, f, r))
    return g_obj, steps
