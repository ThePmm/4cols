/* Prüfer für D-Reduzierbarkeit von Fast-Triangulierungen.
 *
 * Die Bibliothek berechnet zu einer Schälfolge die Menge Phi der fortsetzbaren
 * Ringtypen und danach die grösste Kempe-konsistente Teilmenge ihres
 * Komplements. Die Begriffe und die Referenz stehen in ../ringlib.py.
 *
 * Darstellung einer Ringfärbung: zwei Bitebenen a und b, Farbe = a + 2b.
 * Die Farbpermutationen sind dann genau die affinen Abbildungen von F_2^2.
 * Das Kanonisieren braucht deshalb nur wenige Wortoperationen.
 *
 * Darstellung der Kempe-Struktur: Eine Farbpaarung und eine Färbung ergeben ein
 * Klassenwort mit 2m Läufen und ein Bit pro Lauf. Innerhalb eines Laufs
 * wechseln die Farben ab, das Bit legt den ganzen Lauf fest. Ein Blocktausch
 * kippt die Bits aller Läufe des Blocks. Alle geraden oder alle ungeraden
 * Läufe zu kippen ist eine Farbpermutation. Die Bits der Läufe 0 und 1 werden
 * deshalb auf 0 normiert, und es bleiben 4^(m-1) Bitvektoren pro Wort. Die
 * Bahnen einer Kettenstruktur sind die Nebenklassen eines Unterraums der
 * Dimension m-1.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint8_t u8;
typedef uint32_t u32;
typedef uint64_t u64;

#define KMAX 18
#define MMAX (KMAX / 2)
#define NONE UINT32_MAX

enum { FR_OK = 0, FR_ERR_ARG = -1, FR_ERR_MEM = -2, FR_ERR_INTERNAL = -3 };

typedef struct {
    int64_t k, types, phi, rest, peak_ring, peak_states, words_processed;
    double seconds_phi, seconds_kempe;
} fr_result;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* ------------------------------------------------------------------------ */
/* Färbungen                                                                */
/* ------------------------------------------------------------------------ */

typedef struct { u32 a, b; } col;

static inline u32 low_mask(int n) { return (u32)((1u << n) - 1u); }

/* Benennt die Farben nach erstem Auftreten um. Die Färbung muss eigentlich
 * sein, weil Position 1 eine andere Farbe als Position 0 tragen muss. */
static inline col canon(col c, u32 mask) {
    u32 a = c.a ^ ((0u - (c.a & 1u)) & mask);
    u32 b = c.b ^ ((0u - (c.b & 1u)) & mask);
    if (b & 2u) {
        if (a & 2u) b ^= a;                     /* Farbe 3 -> 1 */
        else { u32 t = a; a = b; b = t; }       /* Farbe 2 -> 1 */
    }
    if (a & b & (0u - b)) a ^= b;               /* erste neue Farbe wird 2 */
    return (col){a, b};
}

static inline u32 bit_remove(u32 x, int i) {
    return (x & low_mask(i)) | ((x >> (i + 1)) << i);
}

static inline u32 bit_insert(u32 x, int p, u32 v) {
    return (x & low_mask(p)) | (v << p) | ((x >> p) << (p + 1));
}

/* pow3sum[x] = Summe von 3^i über die gesetzten Bits i von x. */
static u32 *pow3sum;
static u32 pow3[KMAX + 1];

/* Injektive Nummer einer kanonischen Färbung in [0, 3^(k-2)). Die Differenzen
 * benachbarter Farben liegen in {1, 2, 3} und bilden die Ziffern zur Basis 3.
 * Die erste Differenz ist in kanonischer Form immer 1, die Differenz der
 * Schlusskante folgt aus den übrigen. */
static inline u32 slot_of(col c, int k) {
    u32 m = low_mask(k - 2);
    u32 da = ((c.a ^ (c.a >> 1)) >> 1) & m;
    u32 db = ((c.b ^ (c.b >> 1)) >> 1) & m;
    return pow3sum[da] + 2u * pow3sum[db] - (pow3[k - 2] - 1u) / 2u;
}

/* Lexikografische Nummer wie in ringlib.ring_types. completions[k][p][mx][z]
 * zählt die Fortsetzungen ab Position p, wenn die grösste Farbe mx ist und die
 * letzte Farbe 0 ist (z = 1) oder nicht (z = 0). */
static u32 completions[KMAX + 1][KMAX + 1][4][2];
static u32 rank_add[KMAX + 1][KMAX][4][4][4];

static void init_rank(int k) {
    for (int mx = 0; mx < 4; mx++) {
        completions[k][k][mx][0] = 1;
        completions[k][k][mx][1] = 0;
    }
    for (int p = k - 1; p >= 1; p--)
        for (int mx = 0; mx < 4; mx++)
            for (int last = 0; last < 4; last++) {
                u32 s = 0;
                for (int x = 0; x < 4; x++) {
                    rank_add[k][p][mx][last][x] = s;
                    if (x != last && x <= mx + 1)
                        s += completions[k][p + 1][x > mx ? x : mx][x == 0];
                }
                if (last <= mx) completions[k][p][mx][last == 0] = s;
            }
}

static inline u32 n_types(int k) { return completions[k][1][0][1]; }

static inline u32 rank_of(col c, int k) {
    u32 r = 0;
    int mx = 0, last = 0;
    for (int p = 1; p < k; p++) {
        int x = (int)((c.a >> p) & 1u) + 2 * (int)((c.b >> p) & 1u);
        r += rank_add[k][p][mx][last][x];
        if (x > mx) mx = x;
        last = x;
    }
    return r;
}

/* ------------------------------------------------------------------------ */
/* Nichtkreuzende Partitionen                                               */
/* ------------------------------------------------------------------------ */

/* nc_gen[m] enthält pro Kettenstruktur m-1 Bitvektoren über den Läufen
 * 2..2m-1. Sie erzeugen den Unterraum der Blocktausche. Die Blöcke der Läufe 0
 * und 1 fehlen, weil ihr Tausch nach der Normierung die Summe der übrigen
 * Blöcke derselben Klasse ist. */
static u32 *nc_gen[MMAX + 1];
static int nc_count[MMAX + 1];

static int crosses(u32 x, u32 y) {
    /* Zwei disjunkte Blöcke kreuzen sich, wenn y nicht vollständig in einer
     * Lücke zwischen zyklisch benachbarten Elementen von x liegt. */
    if (!(x & (x - 1)) || !(y & (y - 1))) return 0;
    int gap = 0, first = -1;
    for (int i = 0; i < 2 * MMAX; i++) {
        if (x >> i & 1u) gap++;
        if (y >> i & 1u) {
            int g = gap;
            if (first < 0) first = g;
            else if (g != first && !(first == 0 && g == __builtin_popcount(x))) return 1;
        }
    }
    return 0;
}

static int emit_structure(int m, const u32 *blocks, int nb, u32 *out) {
    /* Kreweras-Komplement: Die ungeraden Läufe i und j (zwischen den geraden
     * i, i+1 bzw. j, j+1) hängen zusammen, wenn kein Block Elemente auf beiden
     * Seiten der Sehne hat. */
    int comp[MMAX], n = 0;
    for (int i = 0; i < m; i++) comp[i] = -1;
    u32 even[MMAX], odd[MMAX];
    int no = 0;
    for (int i = 0; i < m; i++) {
        if (comp[i] >= 0) continue;
        comp[i] = no;
        odd[no] = 1u << (2 * i + 1);
        for (int j = i + 1; j < m; j++) {
            u32 arc = low_mask(j + 1) & ~low_mask(i + 1);
            int sep = 0;
            for (int q = 0; q < nb; q++)
                if ((blocks[q] & arc) && (blocks[q] & ~arc)) sep = 1;
            if (!sep) {
                comp[j] = no;
                odd[no] |= 1u << (2 * j + 1);
            }
        }
        no++;
    }
    if (nb + no != m + 1) return -1;
    for (int q = 0; q < nb; q++) {
        even[q] = 0;
        for (int i = 0; i < m; i++)
            if (blocks[q] >> i & 1u) even[q] |= 1u << (2 * i);
        if (!(even[q] & 1u)) out[n++] = even[q] >> 2;
    }
    for (int q = 0; q < no; q++)
        if (!(odd[q] & 2u)) out[n++] = odd[q] >> 2;
    return n == m - 1 ? 0 : -1;
}

static int rec_partitions(int m, int i, u32 *blocks, int nb, u32 *out, int *cnt) {
    if (i == m) {
        for (int x = 0; x < nb; x++)
            for (int y = x + 1; y < nb; y++)
                if (crosses(blocks[x], blocks[y])) return 0;
        if (out && emit_structure(m, blocks, nb, out + (size_t)*cnt * (size_t)(m - 1))) return -1;
        ++*cnt;
        return 0;
    }
    for (int q = 0; q <= nb; q++) {
        u32 save = q < nb ? blocks[q] : 0;
        blocks[q] = save | 1u << i;
        int e = rec_partitions(m, i + 1, blocks, q < nb ? nb : nb + 1, out, cnt);
        blocks[q] = save;
        if (e) return e;
    }
    return 0;
}

static int init_nc(int m) {
    if (nc_gen[m]) return FR_OK;
    u32 blocks[MMAX + 1] = {0};
    int cnt = 0;
    rec_partitions(m, 0, blocks, 0, NULL, &cnt);
    u32 *g = malloc(sizeof(u32) * (size_t)cnt * (size_t)(m > 1 ? m - 1 : 1));
    if (!g) return FR_ERR_MEM;
    int c2 = 0;
    if (rec_partitions(m, 0, blocks, 0, g, &c2) || c2 != cnt) { free(g); return FR_ERR_INTERNAL; }
    nc_count[m] = cnt;
    nc_gen[m] = g;
    return FR_OK;
}

/* ------------------------------------------------------------------------ */
/* Tabellen pro Ringgrösse                                                  */
/* ------------------------------------------------------------------------ */

/* Nach dem Aufbau sind die Tabellen unveränderlich. Kindprozesse teilen sie
 * nach einem fork ohne Kopie. Jedes Bit der Bitmenge gehört zu einem Paar
 * (Klassenwort, normierte Laufbits), also zu einem Typ und einer Farbpaarung. */
typedef struct {
    int n_words;
    u32 n_u64;          /* Länge der Bitmenge in 64-Bit-Worten */
    u32 *base;          /* Klassenwort -> erstes 64-Bit-Wort */
    u8 *m_of;           /* Klassenwort -> m */
    u32 *word_of;       /* 64-Bit-Wort -> Klassenwort */
    u32 *type_at;       /* Bitposition -> Typ */
    u32 *pos;           /* 3 Bitpositionen pro Typ, NONE bei höchstens 2 Läufen */
} table;

static table *tables[KMAX + 1];

static inline int u64s_for(int m) { return m <= 4 ? 1 : 1 << (2 * (m - 1) - 6); }

static u32 locate(const table *T, int k, col c, int th) {
    /* Klasse und Klassenbit der drei Paarungen {01|23}, {02|13}, {03|12}.
     * Position 0 trägt Farbe 0 und liegt deshalb immer in Klasse 0. */
    u32 cls = th == 0 ? c.b : th == 1 ? c.a : c.a ^ c.b;
    u32 bit = th == 0 ? c.a : c.b;
    u32 word = cls >> 1;
    if (!word || T->m_of[word] < 2) return NONE;
    u32 starts = (cls ^ (cls << 1 | cls >> (k - 1))) & low_mask(k);
    u32 bits = 0;
    int r = 0;
    for (u32 s = starts; s; s &= s - 1, r++)
        bits |= (bit >> __builtin_ctz(s) & 1u) << r;
    if (bits & 1u) bits ^= 0x55555555u & low_mask(r);
    if (bits & 2u) bits ^= 0xAAAAAAAAu & low_mask(r);
    return T->base[word] * 64u + (bits >> 2);
}

typedef struct { table *T; int k; u32 next; int err; } fill_ctx;

static void fill_types(fill_ctx *f, int p, col c, int mx, int last) {
    if (p == f->k) {
        if (last == 0) return;
        u32 id = f->next++;
        for (int th = 0; th < 3; th++) {
            u32 q = locate(f->T, f->k, c, th);
            f->T->pos[3 * (size_t)id + (size_t)th] = q;
            if (q != NONE) {
                /* Nur der Typ 0101... trifft dieselbe Position zweimal: Die
                 * unbenutzten Farben 2 und 3 zu tauschen vertauscht seine
                 * Paarungen 1 und 2. */
                if (f->T->type_at[q] != NONE && f->T->type_at[q] != id) f->err = 1;
                f->T->type_at[q] = id;
            }
        }
        return;
    }
    for (int x = 0; x <= (mx < 3 ? mx + 1 : 3); x++)
        if (x != last)
            fill_types(f, p + 1, (col){c.a | (u32)(x & 1) << p, c.b | (u32)(x >> 1) << p},
                       x > mx ? x : mx, x);
}

static void free_table(table *T) {
    if (!T) return;
    free(T->base); free(T->m_of); free(T->word_of); free(T->type_at); free(T->pos);
    free(T);
}

static int init_base(void) {
    if (pow3sum) return FR_OK;
    pow3[0] = 1;
    for (int i = 1; i <= KMAX; i++) pow3[i] = 3u * pow3[i - 1];
    for (int k = 3; k <= KMAX; k++) init_rank(k);
    u32 n = 1u << (KMAX - 2);
    u32 *t = malloc(sizeof(u32) * n);
    if (!t) return FR_ERR_MEM;
    t[0] = 0;
    for (u32 x = 1; x < n; x++) t[x] = t[x & (x - 1)] + pow3[__builtin_ctz(x)];
    pow3sum = t;
    return FR_OK;
}

/* Baut die Tabellen für Ring k. Nicht thread-sicher, die Python-Anbindung
 * serialisiert den Aufruf. */
int fr_prepare(int k) {
    if (k < 3 || k > KMAX) return FR_ERR_ARG;
    int e = init_base();
    if (e || tables[k]) return e;
    for (int m = 1; m <= k / 2; m++)
        if ((e = init_nc(m))) return e;
    table *T = calloc(1, sizeof *T);
    if (!T) return FR_ERR_MEM;
    T->n_words = 1 << (k - 1);
    T->base = calloc((size_t)T->n_words, sizeof(u32));
    T->m_of = calloc((size_t)T->n_words, 1);
    T->pos = malloc(sizeof(u32) * 3 * (size_t)n_types(k));
    if (!T->base || !T->m_of || !T->pos) goto mem;
    for (int w = 1; w < T->n_words; w++) {
        u32 cls = (u32)w << 1;
        int m = __builtin_popcount((cls ^ (cls << 1 | cls >> (k - 1))) & low_mask(k)) / 2;
        T->m_of[w] = (u8)m;
        if (m < 2) continue;
        T->base[w] = T->n_u64;
        T->n_u64 += (u32)u64s_for(m);
    }
    T->word_of = malloc(sizeof(u32) * ((size_t)T->n_u64 + 1));
    T->type_at = malloc(sizeof(u32) * 64 * ((size_t)T->n_u64 + 1));
    if (!T->word_of || !T->type_at) goto mem;
    memset(T->type_at, 0xFF, sizeof(u32) * 64 * ((size_t)T->n_u64 + 1));
    size_t expected = 0, found = 0;
    for (int w = 1; w < T->n_words; w++) {
        int m = T->m_of[w];
        if (m < 2) continue;
        expected += (size_t)1 << (2 * (m - 1));
        for (int i = 0; i < u64s_for(m); i++) T->word_of[T->base[w] + (u32)i] = (u32)w;
    }
    fill_ctx f = {T, k, 0, 0};
    fill_types(&f, 1, (col){0, 0}, 0, 0);
    /* Jede zulässige Bitposition muss genau zu einem Typ gehören. */
    for (size_t i = 0; i < 64 * (size_t)T->n_u64; i++) found += T->type_at[i] != NONE;
    if (f.err || f.next != n_types(k) || found != expected) {
        free_table(T);
        return FR_ERR_INTERNAL;
    }
    tables[k] = T;
    return FR_OK;
mem:
    free_table(T);
    return FR_ERR_MEM;
}

int64_t fr_ntypes(int k) {
    if (k < 3 || k > KMAX || init_base()) return -1;
    return n_types(k);
}

int fr_kmax(void) { return KMAX; }

/* ------------------------------------------------------------------------ */
/* Phi                                                                      */
/* ------------------------------------------------------------------------ */

typedef struct { col *v; size_t n, cap; } list;

static int reserve(list *l, size_t cap) {
    if (cap <= l->cap) return FR_OK;
    free(l->v);
    l->cap = 0;
    l->v = malloc(sizeof(col) * cap);
    if (!l->v) return FR_ERR_MEM;
    l->cap = cap;
    return FR_OK;
}

static int compute_phi(const u8 *op, const u8 *idx, int nops, list *cur, fr_result *res) {
    list nxt = {0};
    u64 *seen = NULL;
    size_t seen_cap = 0;
    int k = 3, e = reserve(cur, 1);
    if (e) return e;
    cur->v[0] = (col){2u, 4u};                  /* Färbung 0, 1, 2 */
    cur->n = 1;
    res->peak_ring = 3;
    res->peak_states = 1;
    for (int s = 0; s < nops; s++) {
        int i = idx[s];
        if (i >= k) { e = FR_ERR_ARG; break; }
        if (op[s] == 'E') {
            if (k >= KMAX) { e = FR_ERR_ARG; break; }
            if ((e = reserve(&nxt, 2 * cur->n))) break;
            u32 mask = low_mask(k + 1);
            int j = (i + 1) % k;
            size_t n = 0;
            for (size_t q = 0; q < cur->n; q++) {
                col c = cur->v[q];
                u32 x = (c.a >> i & 1u) | (c.b >> i & 1u) << 1;
                u32 y = (c.a >> j & 1u) | (c.b >> j & 1u) << 1;
                /* Nutzt der Ring nur zwei Farben, sind die beiden neuen Farben
                 * gleichwertig. Sonst sind alle erzeugten Typen verschieden,
                 * und das Entfernen von Duplikaten entfällt. */
                int limit = c.b ? 2 : 1;
                for (u32 z = 0; z < 4 && limit; z++) {
                    if (z == x || z == y) continue;
                    limit--;
                    nxt.v[n++] = canon((col){bit_insert(c.a, i + 1, z & 1u),
                                             bit_insert(c.b, i + 1, z >> 1)}, mask);
                }
            }
            nxt.n = n;
            k++;
        } else if (op[s] == 'C') {
            if (k < 4) { e = FR_ERR_ARG; break; }
            if ((e = reserve(&nxt, cur->n))) break;
            size_t need = (size_t)pow3[k - 3] / 64 + 1;
            if (need > seen_cap) {
                free(seen);
                seen = malloc(sizeof(u64) * need);
                seen_cap = need;
                if (!seen) { e = FR_ERR_MEM; break; }
            }
            memset(seen, 0, sizeof(u64) * need);
            int l = (i + k - 1) % k, r = (i + 1) % k;
            u32 mask = low_mask(k - 1);
            size_t n = 0;
            for (size_t q = 0; q < cur->n; q++) {
                col c = cur->v[q];
                if (!(((c.a >> l ^ c.a >> r) | (c.b >> l ^ c.b >> r)) & 1u)) continue;
                col d = canon((col){bit_remove(c.a, i), bit_remove(c.b, i)}, mask);
                u32 h = slot_of(d, k - 1);
                u64 bit = (u64)1 << (h & 63);
                if (seen[h >> 6] & bit) continue;
                seen[h >> 6] |= bit;
                nxt.v[n++] = d;
            }
            nxt.n = n;
            k--;
        } else {
            e = FR_ERR_ARG;
            break;
        }
        list t = *cur;
        *cur = nxt;
        nxt = t;
        if (k > res->peak_ring) res->peak_ring = k;
        if ((int64_t)cur->n > res->peak_states) res->peak_states = (int64_t)cur->n;
    }
    free(nxt.v);
    free(seen);
    res->k = k;
    return e;
}

/* ------------------------------------------------------------------------ */
/* Kempe-Hülle                                                              */
/* ------------------------------------------------------------------------ */

static const u64 swap_mask[6] = {
    0x5555555555555555ull, 0x3333333333333333ull, 0x0F0F0F0F0F0F0F0Full,
    0x00FF00FF00FF00FFull, 0x0000FFFF0000FFFFull, 0x00000000FFFFFFFFull};

/* Vereinigung aller Bahnen, die ganz in f liegen, über alle Kettenstrukturen.
 * f ist eine Teilmenge von F_2^(2m-2) als Bitmenge. Für einen Unterraum mit
 * Basis v_1..v_d liefert die Folge g(x) := g(x) & g(x ^ v_i) genau die Punkte,
 * deren ganze Nebenklasse in f liegt. */
static void live_orbits(const u64 *restrict f, u64 *restrict out, int m) {
    enum { NW = 1 << (2 * (MMAX - 1) - 6) };
    u64 g[NW], t[NW];
    int nw = u64s_for(m), d = m - 1;
    const u32 *gen = nc_gen[m];
    memset(out, 0, sizeof(u64) * (size_t)nw);
    for (int p = 0; p < nc_count[m]; p++, gen += d) {
        memcpy(g, f, sizeof(u64) * (size_t)nw);
        for (int i = 0; i < d; i++) {
            u32 lo = gen[i] & 63u, hi = gen[i] >> 6;
            for (int j = 0; j < nw; j++) t[j] = g[(u32)j ^ hi];
            for (; lo; lo &= lo - 1) {
                int b = __builtin_ctz(lo), s = 1 << b;
                u64 M = swap_mask[b];
                for (int j = 0; j < nw; j++) t[j] = (t[j] >> s & M) | (t[j] & M) << s;
            }
            for (int j = 0; j < nw; j++) g[j] &= t[j];
        }
        u64 missing = 0;
        for (int j = 0; j < nw; j++) {
            out[j] |= g[j];
            missing |= f[j] & ~out[j];
        }
        if (!missing) return;
    }
}

/* Reduziert alive (ein Byte pro Typ) auf die grösste konsistente Teilmenge.
 *
 * Ein Klassenwort wird nur neu gerechnet, wenn seit der letzten Rechnung ein
 * Typ aus seiner Bitmenge gefallen ist. Die Reihenfolge ist frei, weil die
 * Hülle der grösste Fixpunkt eines monotonen Operators ist. Alle drei
 * Paarungen laufen über dieselben Wörter, weil eine Farbpermutation jede
 * Paarung auf {01|23} abbildet. Eine Schleife über die Paarungen entfällt. */
static int kempe_closure(int k, u8 *alive, int64_t *processed) {
    const table *T = tables[k];
    enum { NW = 1 << (2 * (MMAX - 1) - 6) };
    u64 out[NW], dead[NW];
    u32 nt = n_types(k), cap = (u32)T->n_words;
    u64 *W = calloc((size_t)T->n_u64 + 1, sizeof(u64));
    u32 *queue = malloc(sizeof(u32) * cap);
    u8 *queued = calloc(cap, 1);
    int64_t done = 0;
    if (!W || !queue || !queued) { free(W); free(queue); free(queued); return FR_ERR_MEM; }
    for (u32 t = 0; t < nt; t++)
        if (alive[t])
            for (int th = 0; th < 3; th++) {
                u32 q = T->pos[3 * (size_t)t + (size_t)th];
                if (q != NONE) W[q >> 6] |= (u64)1 << (q & 63);
            }
    u32 head = 0, count = 0;
    for (u32 w = 1; w < cap; w++)
        if (T->m_of[w] >= 2) { queue[count++] = w; queued[w] = 1; }
    while (count) {
        u32 w = queue[head];
        head = head + 1 == cap ? 0 : head + 1;
        count--;
        queued[w] = 0;
        int m = T->m_of[w], nw = u64s_for(m);
        u64 *f = W + T->base[w];
        done++;
        live_orbits(f, out, m);
        for (int j = 0; j < nw; j++) { dead[j] = f[j] & ~out[j]; f[j] = out[j]; }
        for (int j = 0; j < nw; j++)
            for (u64 x = dead[j]; x; x &= x - 1) {
                u32 t = T->type_at[(T->base[w] + (u32)j) * 64u + (u32)__builtin_ctzll(x)];
                if (!alive[t]) continue;
                alive[t] = 0;
                for (int th = 0; th < 3; th++) {
                    u32 q = T->pos[3 * (size_t)t + (size_t)th];
                    if (q == NONE || !(W[q >> 6] >> (q & 63) & 1u)) continue;
                    W[q >> 6] &= ~((u64)1 << (q & 63));
                    u32 w2 = T->word_of[q >> 6];
                    if (!queued[w2]) {
                        u32 tail = head + count;
                        queue[tail >= cap ? tail - cap : tail] = w2;
                        count++;
                        queued[w2] = 1;
                    }
                }
            }
    }
    free(W); free(queue); free(queued);
    if (processed) *processed = done;
    return FR_OK;
}

/* ------------------------------------------------------------------------ */
/* Öffentliche Funktionen                                                   */
/* ------------------------------------------------------------------------ */

/* Grösste konsistente Teilmenge einer beliebigen Typmenge, in place. */
int fr_closure(int k, u8 *mask) {
    if (k < 3 || k > KMAX || !tables[k]) return FR_ERR_ARG;
    return kempe_closure(k, mask, NULL);
}

/* Prüft eine Schälfolge. Die Ringpositionen werden am Ende umbenannt: neue
 * Position j <- alte Position (flip*j + rot) mod k mit flip = 1 oder -1.
 * phi_out und rest_out sind NULL oder haben ein Byte pro Typ in der
 * lexikografischen Reihenfolge von ringlib.ring_types. */
int fr_check(const u8 *op, const u8 *idx, int nops, int flip, int rot,
             fr_result *res, u8 *phi_out, u8 *rest_out) {
    memset(res, 0, sizeof *res);
    if (init_base()) return FR_ERR_MEM;
    double t0 = now();
    list phi = {0};
    int e = compute_phi(op, idx, nops, &phi, res);
    int k = (int)res->k;
    u8 *alive = NULL;
    if (!e && !tables[k]) e = FR_ERR_ARG;
    if (e) goto end;
    u32 nt = n_types(k);
    alive = malloc(nt);
    if (!alive) { e = FR_ERR_MEM; goto end; }
    memset(alive, 1, nt);
    if (phi_out) memset(phi_out, 0, nt);
    for (size_t q = 0; q < phi.n; q++) {
        col c = phi.v[q];
        if (flip != 1 || rot != 0) {
            col d = {0, 0};
            for (int j = 0; j < k; j++) {
                int o = ((flip * j + rot) % k + k) % k;
                d.a |= (c.a >> o & 1u) << j;
                d.b |= (c.b >> o & 1u) << j;
            }
            c = canon(d, low_mask(k));
        }
        u32 r = rank_of(c, k);
        /* Doppelte Einträge würden |Phi| verfälschen. */
        if (r >= nt || !alive[r]) { e = FR_ERR_INTERNAL; goto end; }
        alive[r] = 0;
        if (phi_out) phi_out[r] = 1;
    }
    res->types = nt;
    res->phi = (int64_t)phi.n;
    double t1 = now();
    res->seconds_phi = t1 - t0;
    if ((e = kempe_closure(k, alive, &res->words_processed))) goto end;
    for (u32 t = 0; t < nt; t++) res->rest += alive[t];
    if (rest_out) memcpy(rest_out, alive, nt);
    res->seconds_kempe = now() - t1;
end:
    free(phi.v);
    free(alive);
    return e;
}
