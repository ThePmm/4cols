/* Unabhängige Gegenprobe zu fastred.c ohne Bitmengen und ohne Normierung.
 *
 * Das Programm überträgt die Definitionen aus ../ringlib.py direkt: Färbungen
 * als Byte-Arrays, Typen in einer Hashtabelle, pro Typ eine Schleife über alle
 * Paarungen, Kettenstrukturen und Teilmengen der Blöcke. Es teilt keinen Code
 * mit fastred.c. Es dient als Referenz für Ringe, die für die Python-Fassung
 * zu gross sind.
 *
 * Eingabe: pro Zeile eine Schälfolge der Form "E0 E1 C3 ...".
 * Ausgabe: pro Zeile "k Typen |Phi| Rest FNV-Hash-der-Restmenge".
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
#define K 18

typedef struct { u64 *key; int *val; size_t cap; int n; } map;

static size_t slot(const map *h, u64 x) {
    size_t i = (size_t)(x * 0x9E3779B97F4A7C15ull >> 20) & (h->cap - 1);
    while (h->val[i] >= 0 && h->key[i] != x) i = (i + 1) & (h->cap - 1);
    return i;
}
static void map_init(map *h, size_t want) {
    h->cap = 64;
    while (h->cap < 3 * want) h->cap *= 2;
    h->key = malloc(h->cap * sizeof(u64));
    h->val = malloc(h->cap * sizeof(int));
    if (!h->key || !h->val) exit(2);
    memset(h->val, 0xFF, h->cap * sizeof(int));
    h->n = 0;
}
static void map_free(map *h) { free(h->key); free(h->val); }
static int map_get(const map *h, u64 x) { return h->val[slot(h, x)]; }
static int map_put(map *h, u64 x) {
    size_t i = slot(h, x);
    if (h->val[i] >= 0) return 0;
    h->key[i] = x;
    h->val[i] = h->n++;
    return 1;
}

static u64 code(const int *c, int k) {
    int name[4] = {-1, -1, -1, -1}, n = 0;
    u64 x = 0;
    for (int i = 0; i < k; i++) {
        if (name[c[i]] < 0) name[c[i]] = n++;
        x = x * 4 + (u64)name[c[i]];
    }
    return x;
}
static void decode(u64 x, int *c, int k) {
    for (int i = k - 1; i >= 0; i--) { c[i] = (int)(x & 3); x >>= 2; }
}

static u64 *types;
static int nt, ct;
static void gen(int *c, int p, int k, int mx) {
    if (p == k) {
        if (c[k - 1] == c[0]) return;
        if (nt == ct) { ct = ct ? 2 * ct : 1024; types = realloc(types, (size_t)ct * 8); }
        types[nt++] = code(c, k);
        return;
    }
    for (int x = 0; x < 4 && x <= mx + 1; x++)
        if (x != c[p - 1]) { c[p] = x; gen(c, p + 1, k, x > mx ? x : mx); }
}

/* Strukturen als Blocknummer pro Lauf. Eine Zuordnung ist zulässig, wenn der
 * Zusammenhang der geraden Läufe nichtkreuzend ist. Die ungeraden Läufe werden
 * über Union-Find verbunden. */
typedef struct { int nb; int blk[K]; } structure;
static structure *str[K / 2 + 1];
static int ns[K / 2 + 1];

static void add_structure(const int *lab, int m) {
    for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++)
        for (int c = b + 1; c < m; c++) for (int d = c + 1; d < m; d++)
            if (lab[a] == lab[c] && lab[b] == lab[d] && lab[a] != lab[b]) return;
    int par[K];
    for (int i = 0; i < m; i++) par[i] = i;
    for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) {
        int sep = 0;
        for (int x = i + 1; x <= j; x++) for (int y = 0; y < m; y++)
            if ((y <= i || y > j) && lab[x] == lab[y]) sep = 1;
        if (!sep) { int o = par[j], n = par[i]; for (int q = 0; q < m; q++) if (par[q] == o) par[q] = n; }
    }
    structure s;
    s.nb = 0;
    for (int i = 0; i < m; i++) if (lab[i] >= s.nb) s.nb = lab[i] + 1;
    int id[K];
    for (int i = 0; i < m; i++) id[i] = -1;
    for (int i = 0; i < m; i++) {
        if (id[par[i]] < 0) id[par[i]] = s.nb++;
        s.blk[2 * i] = lab[i];
        s.blk[2 * i + 1] = id[par[i]];
    }
    str[m] = realloc(str[m], (size_t)(ns[m] + 1) * sizeof s);
    str[m][ns[m]++] = s;
}
static void gen_lab(int *lab, int i, int m, int nb) {
    if (i == m) { add_structure(lab, m); return; }
    for (int x = 0; x <= nb; x++) { lab[i] = x; gen_lab(lab, i + 1, m, x == nb ? nb + 1 : nb); }
}

static const int CLS[3][4] = {{0, 0, 1, 1}, {0, 1, 0, 1}, {0, 1, 1, 0}};
static const int PAR[3][4] = {{1, 0, 3, 2}, {2, 3, 0, 1}, {3, 2, 1, 0}};

static int has_live_orbit(const map *h, const char *alive, const int *c, int k, int th) {
    int s = -1, run[K], r = -1;
    for (int j = 0; j < k && s < 0; j++)
        if (CLS[th][c[j]] != CLS[th][c[(j + k - 1) % k]]) s = j;
    if (s < 0) return 1;
    for (int d = 0; d < k; d++) {
        int j = (s + d) % k;
        if (CLS[th][c[j]] != CLS[th][c[(j + k - 1) % k]]) r++;
        run[j] = r;
    }
    int m = (r + 1) / 2;
    for (int q = 0; q < ns[m]; q++) {
        const structure *S = &str[m][q];
        int fixed = 1 << S->blk[0] | 1 << S->blk[1], ok = 1;
        for (int sub = 0; sub < 1 << S->nb && ok; sub++) {
            if (sub & fixed) continue;
            int d[K];
            for (int j = 0; j < k; j++) d[j] = sub >> S->blk[run[j]] & 1 ? PAR[th][c[j]] : c[j];
            ok = alive[map_get(h, code(d, k))];
        }
        if (ok) return 1;
    }
    return 0;
}

int main(void) {
    static char line[1 << 16];
    for (int m = 1; m <= K / 2 - 1; m++) { int lab[K]; gen_lab(lab, 0, m, 0); }
    while (fgets(line, sizeof line, stdin)) {
        int k = 3, c[K + 1] = {0, 1, 2};
        map cur;
        map_init(&cur, 4);
        map_put(&cur, code(c, 3));
        for (char *t = strtok(line, " \n"); t; t = strtok(NULL, " \n")) {
            int i = atoi(t + 1);
            map nx;
            map_init(&nx, 2 * (size_t)cur.n);
            for (size_t q = 0; q < cur.cap; q++) {
                if (cur.val[q] < 0) continue;
                decode(cur.key[q], c, k);
                int d[K + 1];
                if (*t == 'E') {
                    for (int j = 0; j < k; j++) d[j <= i ? j : j + 1] = c[j];
                    for (int x = 0; x < 4; x++)
                        if (x != c[i] && x != c[(i + 1) % k]) { d[i + 1] = x; map_put(&nx, code(d, k + 1)); }
                } else if (c[(i + k - 1) % k] != c[(i + 1) % k]) {
                    for (int j = 0, n = 0; j < k; j++) if (j != i) d[n++] = c[j];
                    map_put(&nx, code(d, k - 1));
                }
            }
            k += *t == 'E' ? 1 : -1;
            map_free(&cur);
            cur = nx;
        }
        nt = 0;
        c[0] = 0;
        gen(c, 1, k, 0);
        map h;
        map_init(&h, (size_t)nt);
        for (int t = 0; t < nt; t++) map_put(&h, types[t]);
        char *alive = malloc((size_t)nt);
        for (int t = 0; t < nt; t++) alive[t] = map_get(&cur, types[t]) < 0;
        for (int changed = 1; changed;) {
            changed = 0;
            for (int t = 0; t < nt; t++) {
                if (!alive[t]) continue;
                decode(types[t], c, k);
                for (int th = 0; th < 3; th++)
                    if (!has_live_orbit(&h, alive, c, k, th)) { alive[t] = 0; changed = 1; break; }
            }
        }
        int rest = 0;
        u64 fnv = 1469598103934665603ull;
        for (int t = 0; t < nt; t++) {
            rest += alive[t];
            fnv = (fnv ^ (u64)alive[t]) * 1099511628211ull;
        }
        printf("%d %d %d %d %016llx\n", k, nt, cur.n, rest, (unsigned long long)fnv);
        fflush(stdout);
        free(alive);
        map_free(&h);
        map_free(&cur);
    }
    return 0;
}
