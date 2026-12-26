/* v17_enum.c
 *
 * Zählt zusammenhängende Knotenmengen eines kleinen Graphen auf (höchstens
 * 64 Knoten, Mengen als Bitmasken). Das Orakel für M4 benutzt die Funktion,
 * um im Skelett eines Axle Kandidaten für reduzierbare Konfigurationen zu
 * finden.
 *
 * Ausgegeben werden nur Mengen S, in denen jeder Knoten v höchstens drei
 * Nachbarn ausserhalb von S hat (gamma[v] - Grad in S <= 3) und deren
 * Ringgrösse nach einer unteren Schranke höchstens ring_max ist. Die erste
 * Bedingung gilt für jede minimale D-reduzierbare Konfiguration (Tutte und
 * Whitney, zitiert bei Steinberger, Abschnitt 3). Sie dient auch zum
 * Abschneiden. Ein Knoten in S, dem selbst mit allen noch erlaubten Nachbarn
 * mehr als drei fehlen, kann die Bedingung nicht mehr erfüllen.
 */
#include <stdint.h>

typedef struct {
   int n, size_min, size_max, ring_max, cap, count;
   long nodes, node_cap;
   const uint64_t *adj;
   const int *gamma;
   uint64_t *out;
} ctx_t;

static int ring_size(const ctx_t *c, uint64_t S)
{
   int r = 0;
   uint64_t m = S;
   while (m) {
      int v = __builtin_ctzll(m);
      int miss = c->gamma[v] - __builtin_popcountll(c->adj[v] & S);
      m &= m - 1;
      if (miss > 3)
         return -1;
      /* Untere Schranke für den Beitrag zum Ring. Ein Knoten mit zwei
       * fehlenden Nachbarn kann zwei Lücken mit je einem Ringknoten haben
       * (Schnittknoten oder Ringknoten, der beide Seiten berührt) und trägt
       * dann nichts bei. Die genaue Ringgrösse bestimmt build_conf. */
      if (miss == 3)
         r += 2;
   }
   return r;
}

static void rec(ctx_t *c, uint64_t S, uint64_t frontier, uint64_t forbid, int size)
{
   uint64_t cand, bit, m;
   int v, r;

   if (++c->nodes > c->node_cap || c->count >= c->cap)
      return;
   if (size >= c->size_min) {
      r = ring_size(c, S);
      if (r >= 0 && r <= c->ring_max)
         c->out[c->count++] = S;
   }
   cand = frontier & ~forbid;
   if (!cand || size >= c->size_max)
      return;
   v = __builtin_ctzll(cand);
   bit = (uint64_t) 1 << v;
   /* mit v */
   rec(c, S | bit, (frontier | c->adj[v]) & ~(S | bit), forbid, size + 1);
   /* ohne v: Nachbarn von v in S verlieren eine Möglichkeit */
   forbid |= bit;
   m = c->adj[v] & S;
   while (m) {
      int u = __builtin_ctzll(m);
      m &= m - 1;
      if (c->gamma[u] - __builtin_popcountll(c->adj[u] & ~forbid) > 3)
         return;
   }
   rec(c, S, frontier, forbid, size);
}

/* must >= 0: nur Mengen, die diesen Knoten enthalten. must < 0: alle Mengen,
 * jede genau einmal (mit ihrem kleinsten Knoten als Wurzel).
 * Rückgabe: Zahl der Mengen in out. Ist sie gleich cap oder wurde node_cap
 * erreicht (dann *complete = 0), ist die Aufzählung unvollständig. */
int v17_enum(int n, const uint64_t *adj, const int *gamma, int must, int size_min,
             int size_max, int ring_max, uint64_t *out, int cap, long node_cap, int *complete)
{
   ctx_t c;
   int root;
   c.n = n; c.size_min = size_min; c.size_max = size_max; c.ring_max = ring_max;
   c.cap = cap; c.count = 0; c.nodes = 0; c.node_cap = node_cap;
   c.adj = adj; c.gamma = gamma; c.out = out;
   if (must >= 0) {
      uint64_t bit = (uint64_t) 1 << must;
      rec(&c, bit, adj[must], 0, 1);
   } else {
      uint64_t forbid = 0;
      for (root = 0; root < n; root++) {
         uint64_t bit = (uint64_t) 1 << root;
         rec(&c, bit, adj[root] & ~forbid, forbid, 1);
         forbid |= bit;
      }
   }
   *complete = (c.nodes <= c.node_cap && c.count < c.cap) ? 1 : 0;
   return c.count;
}
