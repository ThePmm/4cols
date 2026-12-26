/* v17_core.c
 *
 * Rechenkern des Prüfers V17: Reduzierbarkeit eines Axle, Schranken für die
 * Ladung über Outlets, Hubcap-Suche und Symmetrie. Die Verfahren Reduce,
 * SubConf und CheckBound folgen dem Manuskript «Discharging cartwheels»
 * (arXiv 1401.6485) und dem Programm data/steinberger_discharge.c in der
 * Reihenfolge der Schritte. Das ist Absicht: ein Fall, den dieser Kern
 * schliesst, soll auch vom Referenzprogramm bestätigt werden. Die festen
 * Grenzen des Referenzprogramms (MAXASTACK, MAXELIST) gelten deshalb auch
 * hier, und ein Überlauf zählt als «nicht reduzierbar».
 *
 * Die Suche nach der Fallunterscheidung liegt in v17_search.py. Outlets und
 * Konfigurationen werden von Python übergeben (v17_base.py).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXVAL 12
#define NPOS (5 * MAXVAL + 2)
#define INFTY 12
#ifdef V17_TRACE
#define MAXOUT 1600           /* Trace-Läufe der Bilder-Extraktion (V23) */
#else
#define MAXOUT 400
#endif
#define MAXLINES 25
#define VERTS 40
#define CDEG 13
#define MAXELIST 134
#define MAXASTACK 5
#define BIG 100000

typedef struct {
   int low[NPOS], upp[NPOS];
} axle_t;

typedef struct {
   int number, value, n;
   int pos[MAXLINES], low[MAXLINES], upp[MAXLINES];
} outlet_t;

typedef struct {
   int u, v, z, xi;
} query_t;

typedef struct {
   int n, r;
   int adj[VERTS][CDEG];     /* adj[i][0] = Grad, adj[i][1..] Nachbarn im Uhrzeigersinn */
   query_t q[VERTS];
   uint64_t sig;             /* Anzahl der Knoten je Grad 5..11, ein Byte je Grad */
} conf_t;

static int g_deg = 0;
static int g_nouts = 0;
static outlet_t g_out[MAXOUT];
static int g_rpos[MAXVAL + 1][MAXOUT][MAXLINES];
static int g_nconf = 0;
static conf_t *g_conf = NULL;
static unsigned char *g_conf_off = NULL;   /* 1 = Konfiguration abgeschaltet */
static int g_out_off[MAXOUT];              /* 1 = Outlet abgeschaltet */

/* Zähler */
static long c_reduce = 0, c_semi = 0, c_cb = 0, c_isofail = 0, c_stackov = 0, c_elistov = 0;
static long c_cachehit = 0, c_minv = 0, c_abort = 0;
static long g_cb_budget = 2000000;   /* Knoten je CheckBound-Aufruf */
static long g_cb_nodes = 0;
static int g_last_conf = -1;         /* zuletzt gefundene Konfiguration */
static unsigned char *g_conf_used = NULL;
static int g_track_used = 0;

/* ------------------------------------------------------------------ */
/* Optionaler Trace                                                    */
/* ------------------------------------------------------------------ */
/* Ohne -DV17_TRACE wird nichts davon übersetzt, der Kern verhält sich
 * dann unverändert. Mit dem Flag protokolliert reduce zu jeder gefundenen
 * Konfiguration das Bild im Axle. Ausgewertet wird das in
 * src/v23_bilder.py; die Bilder sind Kandidaten, geprüft werden sie von
 * beweis/lokal.py. */
#ifdef V17_TRACE
static FILE *g_trace = NULL;

int v17_trace_open(const char *path)
{
   if (g_trace)
      fclose(g_trace);
   g_trace = fopen(path, "w");
   return g_trace != NULL;
}

int v17_trace_close(void)
{
   int ok;
   if (!g_trace)
      return 0;
   ok = fclose(g_trace) == 0;
   g_trace = NULL;
   return ok;
}

/* Eine Zeile je Konfiguration: Grad, Listenindex, dann je Kernknoten die
 * Bildposition, bei Fächern mit dem Grad der Speiche nach dem Doppelpunkt. */
static void trace_conf(int h, const int *image, const axle_t *B)
{
   int p, a;
   if (!g_trace)
      return;
   fprintf(g_trace, "%d %d", g_deg, h);
   for (p = g_conf[h].r + 1; p <= g_conf[h].n; p++) {
      a = image[p];
      fprintf(g_trace, " %d", a);
      if (a > 2 * g_deg)
         fprintf(g_trace, ":%d", B->low[1 + (a - 1) % g_deg]);
   }
   fprintf(g_trace, "\n");
}
#endif

/* ------------------------------------------------------------------ */
/* Einrichten                                                          */

static int rotpos(int p, int x, int deg)
{                               /* x = Drehung 0..deg-1 */
   return x + (p - 1) % deg < deg ? p + x : p + x - deg;
}

int v17_set_outlets(int deg, int n, const int *number, const int *value,
                    const int *nlines, const int *pos, const int *low, const int *upp)
{
   int i, k, x;
   if (deg < 5 || deg > MAXVAL || n > MAXOUT)
      return -1;
   g_deg = deg;
   g_nouts = n;
   for (i = 0; i < n; i++) {
      outlet_t *T = &g_out[i];
      if (nlines[i] > MAXLINES)
         return -2;
      T->number = number[i];
      T->value = value[i];
      T->n = nlines[i];
      for (k = 0; k < T->n; k++) {
         T->pos[k] = pos[i * MAXLINES + k];
         T->low[k] = low[i * MAXLINES + k];
         T->upp[k] = upp[i * MAXLINES + k];
      }
      for (x = 1; x <= deg; x++)
         for (k = 0; k < T->n; k++)
            g_rpos[x][i][k] = rotpos(T->pos[k], x - 1, deg);
      g_out_off[i] = 0;
   }
   return 0;
}

static void get_question(conf_t *C);

/* adj: n_conf * VERTS * CDEG Einträge, adj[c][i][0] = Grad von i */
int v17_set_confs(int nconf, const int *nverts, const int *ring, const int *adj)
{
   int c, i, j;
   free(g_conf);
   free(g_conf_off);
   free(g_conf_used);
   g_conf = (conf_t *) calloc(nconf > 0 ? nconf : 1, sizeof(conf_t));
   g_conf_off = (unsigned char *) calloc(nconf > 0 ? nconf : 1, 1);
   g_conf_used = (unsigned char *) calloc(nconf > 0 ? nconf : 1, 1);
   if (!g_conf || !g_conf_off || !g_conf_used)
      return -1;
   g_nconf = nconf;
   for (c = 0; c < nconf; c++) {
      conf_t *C = &g_conf[c];
      C->n = nverts[c];
      C->r = ring[c];
      if (C->n >= VERTS)
         return -2;
      for (i = 1; i <= C->n; i++)
         for (j = 0; j < CDEG; j++)
            C->adj[i][j] = adj[(c * VERTS + i) * CDEG + j];
      get_question(C);
      C->sig = 0;
      for (i = C->r + 1; i <= C->n; i++) {
         int dg = C->adj[i][0];
         if (dg < 5 || dg > 11)
            return -3;
         C->sig += (uint64_t) 1 << (8 * (dg - 5));
      }
   }
   return 0;
}

static int fill_conf(conf_t *C, int nverts, int ring, const int *adj)
{
   int i, j;
   C->n = nverts;
   C->r = ring;
   if (C->n >= VERTS)
      return -2;
   for (i = 1; i <= C->n; i++)
      for (j = 0; j < CDEG; j++)
         C->adj[i][j] = adj[i * CDEG + j];
   get_question(C);
   C->sig = 0;
   for (i = C->r + 1; i <= C->n; i++) {
      int dg = C->adj[i][0];
      if (dg < 5 || dg > 11)
         return -3;
      C->sig += (uint64_t) 1 << (8 * (dg - 5));
   }
   return 0;
}

void v17_cache(int on);

/* Hängt eine Konfiguration an die Liste an (für das Orakel in M4).
 * adj hat VERTS * CDEG Einträge. Liefert ihren Index oder einen Fehler. */
int v17_add_conf(int nverts, int ring, const int *adj)
{
   conf_t *nc = (conf_t *) realloc(g_conf, (g_nconf + 1) * sizeof(conf_t));
   unsigned char *no, *nu;
   int rc;
   if (!nc)
      return -1;
   g_conf = nc;
   no = (unsigned char *) realloc(g_conf_off, g_nconf + 1);
   if (!no)
      return -1;
   g_conf_off = no;
   nu = (unsigned char *) realloc(g_conf_used, g_nconf + 1);
   if (!nu)
      return -1;
   g_conf_used = nu;
   memset(&g_conf[g_nconf], 0, sizeof(conf_t));
   rc = fill_conf(&g_conf[g_nconf], nverts, ring, adj);
   if (rc)
      return rc;
   g_conf_off[g_nconf] = 0;
   g_conf_used[g_nconf] = 0;
   g_nconf++;
   /* Frühere Antworten «nicht reduzierbar» können jetzt falsch sein. */
   v17_cache(1);
   return g_nconf - 1;
}

void v17_conf_off(int c, int off) { if (c >= 0 && c < g_nconf) g_conf_off[c] = (unsigned char) off; }
void v17_outlet_off(int i, int off) { if (i >= 0 && i < g_nouts) g_out_off[i] = off; }
void v17_set_budget(long b) { g_cb_budget = b; }
void v17_track_used(int on) { g_track_used = on; }
int v17_get_used(unsigned char *dst) { memcpy(dst, g_conf_used, g_nconf); return g_nconf; }
void v17_clear_used(void) { memset(g_conf_used, 0, g_nconf); }

void v17_counters(long *dst)
{
   dst[0] = c_reduce; dst[1] = c_semi; dst[2] = c_cb; dst[3] = c_isofail;
   dst[4] = c_stackov; dst[5] = c_elistov; dst[6] = c_cachehit; dst[7] = c_minv;
   dst[8] = c_abort;
}

/* ------------------------------------------------------------------ */
/* Frage zu einer Konfiguration (GetQuestion)                          */

static void get_question(conf_t *C)
{
   int nverts = C->n, ring = C->r, found[VERTS];
   int d, g, h, i, j, r, t, u, v, w, best = 0, secondbest = 0, nfound, search, max;
   query_t *Q = C->q;

   for (v = 0; v <= nverts; v++)
      found[v] = 0;
   for (max = 0, v = ring + 1; v <= nverts; v++)
      if (C->adj[v][0] > max) {
         max = C->adj[v][0];
         best = v;
      }
   Q[0].z = best;
   Q[0].xi = C->adj[best][0];
   Q[0].u = Q[0].v = 0;
   found[best] = 1;
   for (max = 0, i = 1; i <= C->adj[best][0]; i++) {
      v = C->adj[best][i];
      if (v <= ring)
         continue;
      if (C->adj[v][0] > max) {
         max = C->adj[v][0];
         secondbest = v;
      }
   }
   Q[1].z = secondbest;
   Q[1].xi = C->adj[secondbest][0];
   Q[1].u = Q[1].v = 0;
   found[secondbest] = 1;
   nfound = 2;
   for (search = 0; search < nfound; search++) {
      v = Q[search].z;
      if (v <= ring)
         continue;
      d = C->adj[v][0];
      for (i = 1; !found[C->adj[v][i]]; i++);
      u = 0;
      for (h = (i == 1) ? d : i - 1; h != i; h = (h == 1) ? d : h - 1) {
         u = C->adj[v][h];
         if (u <= ring)
            break;
         if (found[u])
            continue;
         Q[nfound].z = u;
         Q[nfound].xi = u > ring ? C->adj[u][0] : 0;
         Q[nfound].u = C->adj[v][(h == d) ? 1 : h + 1];
         Q[nfound].v = v;
         nfound++;
         found[u] = 1;
      }
      if (h == i)
         continue;
      for (j = (i == d) ? 1 : i + 1;; j = (j == d) ? 1 : j + 1) {
         w = C->adj[v][j];
         if (w <= ring)
            break;
         if (found[w])
            continue;
         Q[nfound].z = w;
         Q[nfound].xi = w > ring ? C->adj[w][0] : 0;
         Q[nfound].u = v;
         Q[nfound].v = C->adj[v][(j == 1) ? d : j - 1];
         nfound++;
         found[w] = 1;
      }
      r = (h >= j) ? h - j : h - j + d;
      if (r <= 2)
         continue;
      Q[nfound].z = u;
      Q[nfound].xi = u > ring ? C->adj[u][0] : 0;
      Q[nfound].u = C->adj[v][(h == d) ? 1 : h + 1];
      Q[nfound].v = v;
      nfound++;
      for (g = (h == 1) ? d : h - 1; g != j; g = (g == 1) ? d : g - 1) {
         t = C->adj[v][g];
         if (t <= ring || found[t]) {
            fprintf(stderr, "v17_core: Fehler in get_question\n");
            exit(1);
         }
         Q[nfound].z = t;
         Q[nfound].xi = t > ring ? C->adj[t][0] : 0;
         Q[nfound].u = Q[nfound - 1].z;
         Q[nfound].v = v;
         nfound++;
         found[t] = 1;
      }
   }
   Q[nfound].u = -1;
}

/* ------------------------------------------------------------------ */
/* Skelett eines Axle                                                  */

typedef int adjmat_t[NPOS][NPOS];
typedef int edgelist_t[12][9][MAXELIST];

static void do_fan(int deg, int i, int k, adjmat_t adjmat)
{
   int a, b, c, d, e;
   a = i == 1 ? 2 * deg : deg + i - 1;
   b = deg + i;
   if (k == 5) {
      adjmat[i][a] = b; adjmat[a][b] = i; adjmat[b][i] = a;
      return;
   }
   c = 2 * deg + i;
   adjmat[i][a] = c; adjmat[a][c] = i; adjmat[c][i] = a;
   if (k == 6) {
      adjmat[i][c] = b; adjmat[c][b] = i; adjmat[b][i] = c;
      return;
   }
   d = 3 * deg + i;
   adjmat[i][c] = d; adjmat[c][d] = i; adjmat[d][i] = c;
   if (k == 7) {
      adjmat[i][d] = b; adjmat[d][b] = i; adjmat[b][i] = d;
      return;
   }
   e = 4 * deg + i;
   adjmat[i][d] = e; adjmat[d][e] = i; adjmat[e][i] = d;
   adjmat[i][e] = b; adjmat[e][b] = i; adjmat[b][i] = e;
}

static void get_adjmat(const axle_t *A, adjmat_t adjmat)
{
   int deg = A->low[0], a, h, i, n = 5 * deg + 1;
   for (a = 0; a < n; a++)
      memset(adjmat[a], 0xff, n * sizeof(int));
   for (i = 1; i <= deg; i++) {
      h = (i == 1) ? deg : i - 1;
      adjmat[0][h] = i; adjmat[i][0] = h; adjmat[h][i] = 0;
      a = deg + h;
      adjmat[i][h] = a; adjmat[a][i] = h; adjmat[h][a] = i;
      if (A->upp[i] < 9)
         do_fan(deg, i, A->upp[i], adjmat);
   }
}

static int add_to_list(edgelist_t edgelist, int u, int v, const int *degree)
{
   int a = degree[u], b = degree[v], *e;
   if ((a >= b) && (b <= 8) && (a <= 11) && ((a <= 8) || (u == 0))) {
      e = edgelist[a][b];
      if (e[0] + 2 >= MAXELIST)
         return 0;
      e[++e[0]] = u;
      e[++e[0]] = v;
   }
   if ((b >= a) && (a <= 8) && (b <= 11) && ((b <= 8) || (v == 0))) {
      e = edgelist[b][a];
      if (e[0] + 2 >= MAXELIST)
         return 0;
      e[++e[0]] = v;
      e[++e[0]] = u;
   }
   return 1;
}

#define ADD(u, v) if (!add_to_list(edgelist, u, v, A->upp)) return 0;

static int get_edgelist(const axle_t *A, edgelist_t edgelist)
{
   int a, b, c, d, e, h, i, deg = A->upp[0];
   for (a = 5; a <= 11; a++)
      for (b = 5; b <= 8 && b <= a; b++)
         edgelist[a][b][0] = 0;
   for (i = 1; i <= deg; i++) {
      ADD(0, i);
      h = (i == 1) ? deg : i - 1;
      ADD(i, h);
      a = deg + h;
      b = deg + i;
      ADD(i, a);
      ADD(i, b);
      if (A->low[i] != A->upp[i])
         continue;
      if (A->upp[i] == 5) {
         ADD(a, b);
         continue;
      }
      c = 2 * deg + i;
      ADD(a, c);
      ADD(i, c);
      if (A->upp[i] == 6) {
         ADD(b, c);
         continue;
      }
      d = 3 * deg + i;
      ADD(c, d);
      ADD(i, d);
      if (A->upp[i] == 7) {
         ADD(b, d);
         continue;
      }
      if (A->upp[i] != 8)
         return 0;
      e = 4 * deg + i;
      ADD(d, e);
      ADD(i, e);
      ADD(b, e);
   }
   return 1;
}

/* ------------------------------------------------------------------ */
/* Erscheinen einer Konfiguration im Skelett (SubConf, CheckIso)       */

static int rooted_subconf(const int *degree, adjmat_t adjmat, const query_t *question,
                          int *image, int x, int y, int clockwise)
{
   static int used[NPOS];
   int deg = degree[0], j, w, ok = 1;
   int placed[VERTS + 2], np = 0;
   const query_t *Q;

   image[0] = clockwise;
   image[question[0].z] = x;
   image[question[1].z] = y;
   used[x] = 1; placed[np++] = x;
   used[y] = 1; placed[np++] = y;
   for (Q = question + 2; Q->u >= 0; Q++) {
      if (clockwise)
         w = adjmat[image[Q->u]][image[Q->v]];
      else
         w = adjmat[image[Q->v]][image[Q->u]];
      if (w == -1 || (Q->xi && Q->xi != degree[w]) || used[w]) {
         ok = 0;
         break;
      }
      image[Q->z] = w;
      used[w] = 1; placed[np++] = w;
   }
   if (ok)
      for (j = 1; j <= deg; j++)
         if (!used[j] && used[deg + j] && used[(j == 1) ? 2 * deg : deg + j - 1]) {
            ok = 0;
            break;
         }
   for (j = 0; j < np; j++)
      used[placed[j]] = 0;
   return ok;
}

static int subconf(adjmat_t adjmat, const int *degree, const conf_t *C, edgelist_t edgelist, int *image)
{
   int i, x, y, *pedge, k;
   pedge = edgelist[C->q[0].xi][C->q[1].xi];
   for (i = 1; i <= pedge[0]; i++) {
      x = pedge[i++];
      y = pedge[i];
      for (k = 1; k >= 0; k--) {
         int v;
         for (v = 0; v <= C->n; v++)
            image[v] = -1;
         if (rooted_subconf(degree, adjmat, C->q, image, x, y, k))
            return 1;
      }
   }
   return 0;
}

/* Prüft wie CheckIso, dass image die Konfiguration auf eine induzierte,
 * gut liegende Teilkonfiguration des Skeletts abbildet. */
static int check_iso(const conf_t *L, const axle_t *A, const int *image)
{
   static int used[NPOS];
   static adjmat_t X, adjmat;
   int deg = A->low[0], verts = L->n, ring = L->r;
   int i, u, v, w, x, y, fu, worried, d, h, a, b, c, e, n = 5 * deg + 1;

   get_adjmat(A, adjmat);
   for (u = 0; u < n; u++)
      memset(X[u], 0, n * sizeof(int));
   memset(used, 0, sizeof(used));
   for (u = ring + 1; u <= verts; u++) {
      fu = image[u];
      if (fu < 0 || fu > 5 * deg || used[fu])
         return 0;
      used[fu] = 1;
      if (L->adj[u][0] != A->upp[fu])
         return 0;
      if (fu > 2 * deg) {
         i = (fu - 1) % deg + 1;
         if (A->low[i] != A->upp[i] || A->low[i] < (fu - 1) / deg + 4)
            return 0;
      }
   }
   for (i = 1; i <= deg; i++)
      if (!used[i] && used[deg + i] && used[(i == 1) ? 2 * deg : deg + i - 1])
         return 0;
   for (u = ring + 1; u <= verts; u++) {
      d = L->adj[u][0];
      worried = L->adj[u][d] > ring ? 0 : 1;
      for (i = 1; i <= d; i++) {
         v = L->adj[u][i];
         if (v <= ring) {
            worried = 1;
            continue;
         }
         if (image[0]) {
            x = image[u];
            y = image[v];
         } else {
            x = image[v];
            y = image[u];
         }
         X[x][y] = 1;
         w = L->adj[u][i < d ? i + 1 : 1];
         if (w <= ring) {
            if (worried)
               return 0;
            continue;
         }
         worried = 0;
         if (adjmat[x][y] != image[w])
            return 0;
      }
   }
#define INDUCHECK(aa, bb, cc) if (aa && bb && cc != 1) return 0;
   for (i = 1; i <= deg; i++) {
      INDUCHECK(used[0], used[i], X[0][i]);
      h = i == 1 ? deg : i - 1;
      INDUCHECK(used[h], used[i], X[h][i]);
      a = h + deg;
      INDUCHECK(used[h], used[a], X[h][a]);
      INDUCHECK(used[i], used[a], X[i][a]);
      if (A->low[i] != A->upp[i])
         continue;
      b = deg + i;
      if (A->low[i] == 5) {
         INDUCHECK(used[a], used[b], X[a][b]);
         continue;
      }
      c = 2 * deg + i;
      INDUCHECK(used[a], used[c], X[a][c]);
      INDUCHECK(used[c], used[i], X[c][i]);
      if (A->low[i] == 6) {
         INDUCHECK(used[c], used[b], X[c][b]);
         continue;
      }
      d = 3 * deg + i;
      INDUCHECK(used[c], used[d], X[c][d]);
      INDUCHECK(used[d], used[i], X[d][i]);
      if (A->low[i] == 7) {
         INDUCHECK(used[d], used[b], X[d][b]);
         continue;
      }
      e = 4 * deg + i;
      if (A->low[i] != 8)
         return 0;
      INDUCHECK(used[e], used[d], X[e][d]);
      INDUCHECK(used[e], used[i], X[e][i]);
      INDUCHECK(used[e], used[b], X[e][b]);
   }
   return 1;
}

/* ------------------------------------------------------------------ */
/* Reduzierbarkeit eines Axle (Reduce) mit Zwischenspeicher            */

#define RC_BITS 18
#define RC_SIZE (1 << RC_BITS)
#define RC_KEY (2 * (5 * MAXVAL + 1))
typedef struct {
   unsigned char key[RC_KEY];
   unsigned char len, val;       /* val: 0 leer, 1 nein, 2 ja */
} rc_entry;
static rc_entry *g_rc = NULL;
static int g_rc_on = 1;

void v17_cache(int on)
{
   g_rc_on = on;
   if (g_rc)
      memset(g_rc, 0, RC_SIZE * sizeof(rc_entry));
}

static uint64_t axle_key(const axle_t *A, unsigned char *key, int *len)
{
   int n = 5 * A->low[0] + 1, i;
   uint64_t h = 1469598103934665603ULL;
   for (i = 0; i < n; i++) {
      key[2 * i] = (unsigned char) A->low[i];
      key[2 * i + 1] = (unsigned char) A->upp[i];
   }
   *len = 2 * n;
   for (i = 0; i < 2 * n; i++) {
      h ^= key[i];
      h *= 1099511628211ULL;
   }
   return h;
}

/* Semi-Reduzierbarkeit: sucht die erste Konfiguration der Liste, die gut
 * liegend im Skelett von B erscheint. Liefert ihren Index oder -1, und -2
 * bei einem Überlauf, den das Referenzprogramm nicht übersteht. */
static int semi(const axle_t *B, int *image)
{
   static edgelist_t edgelist;
   static adjmat_t adjmat;
   int h, i, n = 5 * B->low[0] + 1;
   uint64_t skel = 0;
   const uint64_t HI = 0x0080808080808080ULL;

   c_semi++;
   get_adjmat(B, adjmat);
   if (!get_edgelist(B, edgelist)) {
      c_elistov++;
      return -2;
   }
   for (i = 0; i < n; i++) {
      int dg = B->upp[i];
      if (dg >= 5 && dg <= 11)
         skel += (uint64_t) 1 << (8 * (dg - 5));
   }
   for (h = 0; h < g_nconf; ++h) {
      const conf_t *C = &g_conf[h];
      if (g_conf_off[h])
         continue;
      /* Vorfilter: die Konfiguration braucht je Grad höchstens so viele
       * Knoten, wie das Skelett mit dieser oberen Grenze hat. */
      if ((((skel | HI) - C->sig) & HI) != HI)
         continue;
      if (subconf(adjmat, B->upp, C, edgelist, image))
         return h;
   }
   return -1;
}

static int reduce_raw(const axle_t *A)
{
   static axle_t stack[MAXASTACK], B;
   int image[VERTS + 1];
   int naxles, h, i, v;

   stack[0] = *A;
   for (naxles = 1; naxles > 0;) {
      B = stack[--naxles];
      h = semi(&B, image);
      if (h < 0)
         return 0;
      if (!check_iso(&g_conf[h], &B, image)) {
         c_isofail++;
         return 0;
      }
      g_last_conf = h;
#ifdef V17_TRACE
      trace_conf(h, image, &B);
#endif
      if (g_track_used)
         g_conf_used[h] = 1;
      for (i = g_conf[h].r + 1; i <= g_conf[h].n; i++) {
         v = image[i];
         if (B.low[v] == B.upp[v])
            continue;
         if (naxles >= MAXASTACK) {
            c_stackov++;
            return 0;
         }
         stack[naxles] = B;
         stack[naxles].upp[v] = B.upp[v] - 1;
         naxles++;
      }
   }
   return 1;
}

static int reduce(const axle_t *A)
{
   unsigned char key[RC_KEY];
   int len, r;
   uint64_t h;
   rc_entry *e;

   c_reduce++;
   /* Mit eingeschalteter Buchführung über benutzte Konfigurationen muss
    * jede Prüfung wirklich laufen, sonst fehlen Einträge. */
   if (!g_rc_on || g_track_used)
      return reduce_raw(A);
   if (!g_rc) {
      g_rc = (rc_entry *) calloc(RC_SIZE, sizeof(rc_entry));
      if (!g_rc)
         return reduce_raw(A);
   }
   h = axle_key(A, key, &len);
   e = &g_rc[h & (RC_SIZE - 1)];
   if (e->val && e->len == len && memcmp(e->key, key, len) == 0) {
      c_cachehit++;
      return e->val - 1;
   }
   r = reduce_raw(A);
   memcpy(e->key, key, len);
   e->len = (unsigned char) len;
   e->val = (unsigned char) (r + 1);
   return r;
}

static void load_axle(axle_t *A, const int *low, const int *upp)
{
   int n = 5 * g_deg + 1;
   memcpy(A->low, low, n * sizeof(int));
   memcpy(A->upp, upp, n * sizeof(int));
}

int v17_reduce(const int *low, const int *upp)
{
   axle_t A;
   load_axle(&A, low, upp);
   return reduce(&A);
}

/* Wie v17_reduce, schreibt aber die Zeugen heraus: je geprüftem Teil-Axle
 * den Index der Konfiguration. Für Tests und für die Liste U'. */
int v17_semi(const int *low, const int *upp, int *image)
{
   axle_t A;
   int h;
   load_axle(&A, low, upp);
   h = semi(&A, image);
   if (h >= 0 && !check_iso(&g_conf[h], &A, image))
      return -3;
   return h;
}

/* ------------------------------------------------------------------ */
/* Outlets                                                             */

static inline int out_forced(const axle_t *A, int t, int x)
{
   const outlet_t *T = &g_out[t];
   const int *rp = g_rpos[x][t];
   int i, p;
   for (i = 0; i < T->n; ++i) {
      p = rp[i];
      if (T->low[i] > A->low[p] || T->upp[i] < A->upp[p])
         return 0;
   }
   return 1;
}

static inline int out_permitted(const axle_t *A, int t, int x)
{
   const outlet_t *T = &g_out[t];
   const int *rp = g_rpos[x][t];
   int i, p;
   for (i = 0; i < T->n; ++i) {
      p = rp[i];
      if (T->low[i] > A->upp[p] || T->upp[i] < A->low[p])
         return 0;
   }
   return 1;
}

/* Erzwungene Ladung f[x] und zusätzlich zulässige positive Ladung a[x] je
 * Speiche x = 1..deg (Index x-1). */
int v17_forced(const int *low, const int *upp, int *f, int *a)
{
   axle_t A;
   int x, t;
   load_axle(&A, low, upp);
   for (x = 1; x <= g_deg; x++) {
      f[x - 1] = a[x - 1] = 0;
      for (t = 0; t < g_nouts; t++) {
         if (g_out_off[t])
            continue;
         if (out_forced(&A, t, x))
            f[x - 1] += g_out[t].value;
         else if (g_out[t].value > 0 && out_permitted(&A, t, x))
            a[x - 1] += g_out[t].value;
      }
   }
   return 0;
}

/* ------------------------------------------------------------------ */
/* CheckBound                                                          */

typedef struct {
   int t, x;
} posout_t;

static int g_fail_forced;       /* erzwungene Ladung im Blatt, an dem der Lauf scheitert */

/* Liefert 1, wenn die Schranke maxch bestätigt ist, 0 wenn nicht, und -1,
 * wenn das Knotenbudget erschöpft ist. */
static int check_bound(const axle_t *A, const posout_t *po, int npo, signed char *s,
                       int maxch, int pos)
{
   int i, p, x, good, forcedch = 0, allowedch = 0, r;
   signed char sprime[2 * MAXOUT];
   axle_t AA;

   c_cb++;
   if (++g_cb_nodes > g_cb_budget)
      return -1;
   for (i = 0; i < npo; i++) {
      const outlet_t *T = &g_out[po[i].t];
      if (s[i] > 0)
         forcedch += T->value;
      if (s[i])
         continue;
      if (out_forced(A, po[i].t, po[i].x)) {
         s[i] = 1;
         forcedch += T->value;
      } else if (!out_permitted(A, po[i].t, po[i].x))
         s[i] = -1;
      else if (T->value > 0)
         allowedch += T->value;
   }
   if (forcedch + allowedch <= maxch)
      return 1;
   if (forcedch > maxch) {
      if (reduce(A))
         return 1;
      g_fail_forced = forcedch;
      return 0;
   }
   for (; pos < npo; pos++) {
      const outlet_t *T = &g_out[po[pos].t];
      if (s[pos] || T->value < 0)
         continue;
      x = po[pos].x;
      AA = *A;
      for (i = 0; i < T->n; ++i) {
         p = g_rpos[x][po[pos].t][i];
         if (T->low[i] > AA.low[p])
            AA.low[p] = T->low[i];
         if (T->upp[i] < AA.upp[p])
            AA.upp[p] = T->upp[i];
         if (AA.low[p] > AA.upp[p])
            return 0;
      }
      good = 1;
      for (i = 0; i < pos; i++)
         if (s[i] == -1 && out_forced(&AA, po[i].t, po[i].x)) {
            good = 0;
            break;
         }
      if (good) {
         memcpy(sprime, s, npo);
         sprime[pos] = 1;
         r = check_bound(&AA, po, npo, sprime, maxch, pos + 1);
         if (r != 1)
            return r;
      }
      s[pos] = -1;
      allowedch -= T->value;
      if (allowedch + forcedch <= maxch)
         return 1;
   }
   return 0;
}

static int make_posout(posout_t *po, int x, int y)
{
   int n = 0, t;
   for (t = 0; t < g_nouts; t++)
      if (!g_out_off[t]) {
         po[n].t = t;
         po[n].x = x;
         n++;
      }
   if (x != y)
      for (t = 0; t < g_nouts; t++)
         if (!g_out_off[t]) {
            po[n].t = t;
            po[n].x = y;
            n++;
         }
   return n;
}

/* Prüft das Hubcap-Glied (x, y, v) wie das Referenzprogramm. */
static int bound_ok(const axle_t *A, int x, int y, int v)
{
   posout_t po[2 * MAXOUT];
   signed char s[2 * MAXOUT];
   int npo = make_posout(po, x, y);
   memset(s, 0, npo);
   g_cb_nodes = 0;
   return check_bound(A, po, npo, s, v, 0);
}

int v17_bound_ok(const int *low, const int *upp, int x, int y, int v)
{
   axle_t A;
   load_axle(&A, low, upp);
   return bound_ok(&A, x, y, v);
}

/* Kleinstes v zwischen vmin und vmax, für das (x, y, v) bestätigt wird.
 * Liefert vmax + 1, wenn es keines gibt, und BIG bei erschöpftem Budget.
 * Scheitert ein Lauf an einem nicht reduzierbaren Blatt mit erzwungener
 * Ladung F, so scheitert jeder Lauf mit v < F ebenfalls. Der nächste Versuch
 * beginnt deshalb bei F. */
static int min_bound(const axle_t *A, int x, int y, int vmin, int vmax)
{
   int v = vmin, r;
   c_minv++;
   while (v <= vmax) {
      g_fail_forced = v + 1;
      r = bound_ok(A, x, y, v);
      if (r == 1)
         return v;
      if (r < 0) {
         c_abort++;
         return BIG;
      }
      v = g_fail_forced > v ? g_fail_forced : v + 1;
   }
   return vmax + 1;
}

int v17_min_bound(const int *low, const int *upp, int x, int y, int vmin, int vmax)
{
   axle_t A;
   load_axle(&A, low, upp);
   return min_bound(&A, x, y, vmin, vmax);
}

/* ------------------------------------------------------------------ */
/* Hubcap-Suche                                                        */

/* Zuordnungsproblem über Teilmengen: Zeile i erhält Spalte perm[i]. Ein
 * Fixpunkt steht für das Glied (x, x), ein Zweierzyklus für ein doppelt
 * gezähltes Paar, längere Zyklen für einfach gezählte Paare. */
static int assign(int d, int w[MAXVAL][MAXVAL], int *perm)
{
   static int dp[1 << MAXVAL];
   static signed char ch[1 << MAXVAL];
   int full = (1 << d) - 1, mask, j, i, best;
   dp[0] = 0;
   for (mask = 1; mask <= full; mask++) {
      i = __builtin_popcount(mask) - 1;
      best = 4 * BIG;
      ch[mask] = -1;
      for (j = 0; j < d; j++)
         if (mask & (1 << j)) {
            int c = dp[mask ^ (1 << j)] + w[i][j];
            if (c < best) {
               best = c;
               ch[mask] = (signed char) j;
            }
         }
      dp[mask] = best;
   }
   for (mask = full, i = d - 1; i >= 0; i--) {
      perm[i] = ch[mask];
      mask ^= 1 << perm[i];
   }
   return dp[full];
}

/* Sucht ein Hubcap für den Axle.
 *   maxdist  grösster Abstand der Speichen eines Paares (0: nur einzelne)
 *   maxpairs Obergrenze für die Zahl berechneter Paarschranken
 *   slack    Paare werden nur gesucht, wenn die Kosten mit einzelnen Gliedern
 *            die Schwelle um höchstens slack überschreiten. Die einzelnen
 *            Schranken werden nur so weit berechnet, wie dieses Budget reicht.
 * Rückgabe: 1 gefunden (mem enthält nmem Tripel x, y, v), 0 nicht gefunden.
 * info[0] = 2 * Summe der erzwungenen Ladung, info[1] = Kosten mit einzelnen
 * Gliedern (BIG, wenn nicht oder nicht vollständig berechnet), info[2] = beste
 * Kosten, info[3] = Zahl der berechneten Paare, info[4] = Schwelle.
 * Das Budget begrenzt nur den Suchaufwand. Jedes gemeldete Glied ist mit
 * check_bound bestätigt. */
int v17_hubcap(const int *low, const int *upp, int maxdist, int maxpairs, int slack,
               int *mem, int *nmem, int *info)
{
   axle_t A;
   int d = g_deg, lim = 20 * (g_deg - 6) + 1;
   int f[MAXVAL], a[MAXVAL], v1[MAXVAL];
   int w[MAXVAL][MAXVAL], known[MAXVAL][MAXVAL], perm[MAXVAL];
   int x, y, t, sumf = 0, sum1 = 0, cost, npairs = 0, n = 0, any, lbsum, cap;

   load_axle(&A, low, upp);
   *nmem = 0;
   info[1] = info[2] = BIG;
   info[3] = 0;
   info[4] = lim;
   for (x = 1; x <= d; x++) {
      f[x - 1] = a[x - 1] = 0;
      for (t = 0; t < g_nouts; t++) {
         if (g_out_off[t])
            continue;
         if (out_forced(&A, t, x))
            f[x - 1] += g_out[t].value;
         else if (g_out[t].value > 0 && out_permitted(&A, t, x))
            a[x - 1] += g_out[t].value;
      }
      sumf += f[x - 1];
   }
   info[0] = 2 * sumf;
   /* Jedes gültige Glied (x, y, v) hat v >= f[x] + f[y], solange der Axle
    * nicht reduzierbar ist. Jede Speiche kommt zweimal vor. */
   if (2 * sumf > lim)
      return 0;
   lbsum = sumf;
   for (x = 1; x <= d; x++) {
      /* Die Summe der einzelnen Schranken darf (lim + slack) / 2 nicht
       * überschreiten. Für die übrigen Speichen zählt die bisher beste
       * untere Schranke. */
      cap = (lim + slack) / 2 - (lbsum - f[x - 1]);
      if (cap > f[x - 1] + a[x - 1])
         cap = f[x - 1] + a[x - 1];
      v1[x - 1] = cap < f[x - 1] ? BIG : min_bound(&A, x, x, f[x - 1], cap);
      if (v1[x - 1] > cap)
         return 0;
      lbsum += v1[x - 1] - f[x - 1];
      sum1 += v1[x - 1];
   }
   info[1] = info[2] = 2 * sum1;
   if (2 * sum1 <= lim) {
      for (x = 1; x <= d; x++) {
         mem[3 * n] = x; mem[3 * n + 1] = x; mem[3 * n + 2] = v1[x - 1];
         n++;
      }
      *nmem = n;
      return 1;
   }
   if (maxdist <= 0)
      return 0;
   for (x = 0; x < d; x++)
      for (y = 0; y < d; y++) {
         int dist = (x - y + d) % d;
         if (dist > d - dist)
            dist = d - dist;
         if (x == y) {
            w[x][y] = 2 * v1[x];
            known[x][y] = 1;
         } else if (dist > maxdist) {
            w[x][y] = BIG;
            known[x][y] = 1;
         } else {
            w[x][y] = f[x] + f[y];
            known[x][y] = 0;
         }
      }
   for (;;) {
      cost = assign(d, w, perm);
      if (cost > lim) {
         info[2] = cost;
         info[3] = npairs;
         return 0;
      }
      any = 0;
      for (x = 0; x < d; x++) {
         y = perm[x];
         if (known[x][y])
            continue;
         if (npairs >= maxpairs) {
            info[3] = npairs;
            return 0;
         }
         {
            int lo = x < y ? x : y, hi = x < y ? y : x;
            int ub = v1[lo] + v1[hi] - 1;
            int v = min_bound(&A, lo + 1, hi + 1, f[lo] + f[hi], ub);
            if (v > ub)
               v = BIG;         /* kein Gewinn gegenüber zwei einzelnen Gliedern */
            w[lo][hi] = w[hi][lo] = v;
            known[lo][hi] = known[hi][lo] = 1;
            npairs++;
            any = 1;
         }
      }
      if (!any)
         break;
   }
   info[2] = cost;
   info[3] = npairs;
   for (x = 0; x < d; x++) {
      y = perm[x];
      if (y == x) {
         mem[3 * n] = x + 1; mem[3 * n + 1] = x + 1; mem[3 * n + 2] = v1[x];
         n++;
      } else if (perm[y] == x) {
         if (x < y) {
            mem[3 * n] = x + 1; mem[3 * n + 1] = y + 1; mem[3 * n + 2] = w[x][y];
            n++;
         }
      } else {
         mem[3 * n] = (x < y ? x : y) + 1;
         mem[3 * n + 1] = (x < y ? y : x) + 1;
         mem[3 * n + 2] = w[x][y];
         n++;
      }
   }
   *nmem = n;
   return 1;
}

/* ------------------------------------------------------------------ */
/* Symmetrie                                                           */

/* Prüft, ob jedes mit dem Axle verträgliche Cartwheel mit dem um k Speichen
 * gedrehten (eps = 0) oder gespiegelten und gedrehten (eps = 1) Axle M
 * verträglich ist. M ist durch n Tripel (pos, low, upp) gegeben und hat nur
 * Bedingungen an Speichen und Hüten. */
static int sym_forced(const axle_t *A, int n, const int *spos, const int *slow, const int *supp, int k)
{
   int deg = A->low[0], i, p;
   for (i = 0; i < n; ++i) {
      p = rotpos(spos[i], k, deg);
      if (slow[i] > A->low[p] || supp[i] < A->upp[p])
         return 0;
   }
   return 1;
}

static int sym_refl(const axle_t *A, int n, const int *spos, const int *slow, const int *supp, int k)
{
   int deg = A->low[0], i, p, q;
   for (i = 0; i < n; ++i) {
      p = rotpos(spos[i], k, deg);
      if (p < 1 || p > 2 * deg)
         return 0;
      else if (p <= deg)
         q = deg - p + 1;
      else if (p < 2 * deg)
         q = 3 * deg - p;
      else
         q = 2 * deg;
      if (slow[i] > A->low[q] || supp[i] < A->upp[q])
         return 0;
   }
   return 1;
}

/* Liefert 2*k + eps für die erste passende Symmetrie oder -1. */
int v17_sym(const int *low, const int *upp, int n, const int *spos, const int *slow, const int *supp)
{
   axle_t A;
   int k;
   load_axle(&A, low, upp);
   for (k = 0; k < g_deg; k++) {
      if (sym_forced(&A, n, spos, slow, supp, k))
         return 2 * k;
      if (sym_refl(&A, n, spos, slow, supp, k))
         return 2 * k + 1;
   }
   return -1;
}

/* ------------------------------------------------------------------ */
/* Bewertung möglicher Schnitte für die Verzweigung                    */

/* score[p*4 + (t-6)] sammelt für den Schnitt «Grad(p) < t gegen >= t» das
 * Gewicht der Outlets, die zulässig, aber nicht erzwungen sind und deren
 * Bedingung an p genau an dieser Stelle schneidet. Ein Outlet mit u offenen
 * Bedingungen zählt 1/u je Bedingung. */
int v17_cuts(const int *low, const int *upp, double *score)
{
   axle_t A;
   int x, t, i, p, n = 5 * g_deg + 1;
   load_axle(&A, low, upp);
   for (i = 0; i < 4 * n; i++)
      score[i] = 0;
   for (x = 1; x <= g_deg; x++)
      for (t = 0; t < g_nouts; t++) {
         const outlet_t *T = &g_out[t];
         int open = 0;
         if (g_out_off[t])
            continue;
         if (out_forced(&A, t, x) || !out_permitted(&A, t, x))
            continue;
         for (i = 0; i < T->n; i++) {
            p = g_rpos[x][t][i];
            if (T->low[i] > A.low[p] || T->upp[i] < A.upp[p])
               open++;
         }
         for (i = 0; i < T->n; i++) {
            p = g_rpos[x][t][i];
            if (T->low[i] > A.low[p])
               score[4 * p + T->low[i] - 6] += 1.0 / open;
            if (T->upp[i] < A.upp[p])
               score[4 * p + T->upp[i] + 1 - 6] += 1.0 / open;
         }
      }
   return 0;
}
