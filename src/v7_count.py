"""Exakter Zähler für 4-Färbungen von Triangulierungen und Fast-Triangulierungen.

Gezählt wird mit dynamischer Programmierung über eine Knotenreihenfolge. Der
Zustand ist das Farbmuster der Frontier, also der Knoten, die noch ungefärbte
Nachbarn haben. Farben werden nach ihrem ersten Auftreten umbenannt.

Der Wert L(s) eines Musters s ist die Anzahl der Färbungen (geteilt durch 24)
des bereits verarbeiteten Teilgraphen, deren Frontier das Muster s trägt. Ein
neuer Knoten mit einer Farbe, die in der Frontier nicht vorkommt, erhält deshalb
den Faktor 4 - m, wobei m die Anzahl der Farben in der Frontier ist. Beim
Vergessen eines Knotens werden die Werte addiert.

Der innere Schritt läuft in C mit 64-Bit-Ganzzahlen und wird beim ersten Aufruf
mit clang übersetzt. Vor jedem Schritt wird geprüft, dass die Summe aller Werte
unter 2^62 liegt. Sonst rechnet der Zähler modulo mehrerer Primzahlen, und das
Ergebnis wird mit dem chinesischen Restsatz zu einer Python-Ganzzahl
zusammengesetzt. Die Anzahl der Primzahlen folgt aus einer beweisbaren oberen
Schranke.
"""
from __future__ import annotations

import ctypes
import hashlib
import os
import subprocess
import tempfile

import numpy as np

from ringlib import canon

C_SOURCE = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
typedef uint64_t u64;
typedef unsigned __int128 u128;
#define EMPTY (~(u64)0)
#define SHB 8
#define SH (1<<SHB)

static inline u64 hsh(u64 x){ x^=x>>31; x*=0x9E3779B97F4A7C15ULL; x^=x>>29; x*=0xBF58476D1CE4E5B9ULL; x^=x>>32; return x; }

typedef struct { u64 *k, *v; u64 cap, n; } Tab;
static void tinit(Tab*t,u64 cap){ t->cap=cap; t->n=0; t->k=malloc(cap*8); t->v=malloc(cap*8); memset(t->k,0xff,cap*8); }
static void tadd(Tab*t,u64 key,u64 val,u64 p);
static void tgrow(Tab*t,u64 p){
  Tab o=*t; tinit(t,o.cap*2);
  for(u64 i=0;i<o.cap;i++) if(o.k[i]!=EMPTY) tadd(t,o.k[i],o.v[i],p);
  free(o.k); free(o.v);
}
static void tadd(Tab*t,u64 key,u64 val,u64 p){
  if(t->n*10>=t->cap*6) tgrow(t,p);
  u64 m=t->cap-1, i=hsh(key)&m;
  while(t->k[i]!=EMPTY && t->k[i]!=key) i=(i+1)&m;
  if(t->k[i]==EMPTY){ t->k[i]=key; t->v[i]=val; t->n++; }
  else { u64 s=t->v[i]+val; if(p && s>=p) s-=p; t->v[i]=s; }
}
static u64 tpack(Tab*t){ u64 j=0; for(u64 i=0;i<t->cap;i++) if(t->k[i]!=EMPTY){ t->k[j]=t->k[i]; t->v[j]=t->v[i]; j++; }
  t->k=realloc(t->k,j*8+8); t->v=realloc(t->v,j*8+8); return j; }

/* Erzeugt die Nachfolger eines Zustands. Rueckgabe: Anzahl (hoechstens 4). */
static inline int succ(u64 key,u64 val,int w,u64 nbm,const int32_t*keep,int nk,u64 p,u64*ok,u64*ov){
  unsigned used=0,seen=0;
  for(int j=0;j<w;j++){ unsigned c=(key>>(2*j))&3; seen|=1u<<c; if(nbm>>j&1) used|=1u<<c; }
  int m=__builtin_popcount(seen), top=m<4?m+1:4, r=0;
  for(int c=0;c<top;c++){
    if(used>>c&1) continue;
    u64 v=val;
    if(c==m){ if(p) v=(u64)((u128)val*(4-m)%p); else v=val*(4-m); }
    u64 full=key|((u64)c<<(2*w)), nkx=0; int mp[4]={-1,-1,-1,-1}, nx=0;
    for(int j=0;j<nk;j++){ int d=(full>>(2*keep[j]))&3; if(mp[d]<0) mp[d]=nx++; nkx|=(u64)mp[d]<<(2*j); }
    ok[r]=nkx; ov[r]=v; r++;
  }
  return r;
}

typedef struct { u64 *k,*v; u64 n,cap; } Buf;
typedef struct { const u64*k,*v; u64 lo,hi; int w; u64 nbm; const int32_t*keep; int nk; u64 p; Buf b[SH]; } Gen;
static void* genrun(void*a){ Gen*g=a; u64 ok[4],ov[4];
  for(u64 i=g->lo;i<g->hi;i++){ int r=succ(g->k[i],g->v[i],g->w,g->nbm,g->keep,g->nk,g->p,ok,ov);
    for(int j=0;j<r;j++){ Buf*b=&g->b[hsh(ok[j])>>(64-SHB)];
      if(b->n==b->cap){ b->cap=b->cap?b->cap*2:1024; b->k=realloc(b->k,b->cap*8); b->v=realloc(b->v,b->cap*8); }
      b->k[b->n]=ok[j]; b->v[b->n++]=ov[j]; } }
  return 0; }
typedef struct { Gen*g; int ng,*next; pthread_mutex_t*mu; Tab*t; u64 p; u64*cnt; } Mer;
static void* merrun(void*a){ Mer*m=a;
  for(;;){ pthread_mutex_lock(m->mu); int s=(*m->next)++; pthread_mutex_unlock(m->mu); if(s>=SH) break;
    tinit(&m->t[s],1024);
    for(int q=0;q<m->ng;q++){ Buf*b=&m->g[q].b[s]; for(u64 i=0;i<b->n;i++) tadd(&m->t[s],b->k[i],b->v[i],m->p); free(b->k); free(b->v); }
    m->cnt[s]=tpack(&m->t[s]); }
  return 0; }

/* Rueckgabe: Anzahl Endzustaende, -1 bei drohendem Ueberlauf. *K,*V gehoeren dem Aufrufer. */
int64_t v7_run(int steps,const int32_t*w,const u64*nbm,const int32_t*koff,const int32_t*keep,
               u64 p,int nth,u64**K,u64**V,u64*peak){
  u64 n=1,*k=malloc(8),*v=malloc(8); k[0]=0|(1<<2)|(2<<4); v[0]=1; *peak=1;
  for(int s=0;s<steps;s++){
    if(!p){ u128 sum=0; for(u64 i=0;i<n;i++) sum+=v[i]; if(sum>>62){ free(k); free(v); return -1; } }
    const int32_t*kp=keep+koff[s]; int nk=koff[s+1]-koff[s];
    if(nth<=1 || n<200000){
      Tab t; tinit(&t,64); u64 ok[4],ov[4];
      for(u64 i=0;i<n;i++){ int r=succ(k[i],v[i],w[s],nbm[s],kp,nk,p,ok,ov); for(int j=0;j<r;j++) tadd(&t,ok[j],ov[j],p); }
      free(k); free(v); n=tpack(&t); k=t.k; v=t.v;
    } else {
      Gen*g=calloc(nth,sizeof(Gen)); pthread_t*th=malloc(nth*sizeof(pthread_t));
      for(int q=0;q<nth;q++){ g[q].k=k; g[q].v=v; g[q].lo=n*q/nth; g[q].hi=n*(q+1)/nth; g[q].w=w[s]; g[q].nbm=nbm[s]; g[q].keep=kp; g[q].nk=nk; g[q].p=p; pthread_create(&th[q],0,genrun,&g[q]); }
      for(int q=0;q<nth;q++) pthread_join(th[q],0);
      free(k); free(v);
      Tab*t=malloc(SH*sizeof(Tab)); u64 cnt[SH]; int next=0; pthread_mutex_t mu; pthread_mutex_init(&mu,0);
      Mer m={g,nth,&next,&mu,t,p,cnt};
      for(int q=0;q<nth;q++) pthread_create(&th[q],0,merrun,&m);
      for(int q=0;q<nth;q++) pthread_join(th[q],0);
      n=0; for(int q=0;q<SH;q++) n+=cnt[q];
      k=malloc(n*8+8); v=malloc(n*8+8); u64 o=0;
      for(int q=0;q<SH;q++){ memcpy(k+o,t[q].k,cnt[q]*8); memcpy(v+o,t[q].v,cnt[q]*8); o+=cnt[q]; free(t[q].k); free(t[q].v); }
      free(t); free(g); free(th);
    }
    if(n>*peak) *peak=n;
  }
  *K=k; *V=v; return (int64_t)n;
}
void v7_free(u64*p){ free(p); }

/* Summe L(s)*N(sigma s) fuer die Spiegelung zweier gleicher Haelften.
   sigma verschiebt die Ringposition j auf perm[j]. Ergebnis in hi/lo (128 Bit). */
typedef struct { const u64*k,*v; u64 lo,hi,cap; const u64*tk,*tv; int w; const int32_t*perm; u128 sum; u64 miss; } Dot;
static void* dotrun(void*a){ Dot*d=a; u128 S=0;
  for(u64 i=d->lo;i<d->hi;i++){ u64 key=d->k[i],x=0; int mp[4]={-1,-1,-1,-1},nx=0;
    for(int j=0;j<d->w;j++){ int c=(key>>(2*d->perm[j]))&3; if(mp[c]<0) mp[c]=nx++; x|=(u64)mp[c]<<(2*j); }
    u64 h=hsh(x)&(d->cap-1); while(d->tk[h]!=EMPTY && d->tk[h]!=x) h=(h+1)&(d->cap-1);
    if(d->tk[h]==EMPTY){ d->miss++; continue; }
    S+=(u128)d->v[i]*d->tv[h]*(nx==2?2:1); }
  d->sum=S; return 0; }
u64 v7_dot(const u64*k,const u64*v,u64 n,int w,const int32_t*perm,int nth,u64*hi,u64*lo){
  u64 cap=64; while(cap*6<n*10) cap*=2; Tab t; tinit(&t,cap);
  for(u64 i=0;i<n;i++) tadd(&t,k[i],v[i],0);
  Dot*d=calloc(nth,sizeof(Dot)); pthread_t*th=malloc(nth*sizeof(pthread_t));
  for(int q=0;q<nth;q++){ d[q].k=k; d[q].v=v; d[q].lo=n*q/nth; d[q].hi=n*(q+1)/nth; d[q].cap=t.cap; d[q].tk=t.k; d[q].tv=t.v; d[q].w=w; d[q].perm=perm; pthread_create(&th[q],0,dotrun,&d[q]); }
  u128 S=0; u64 miss=0; for(int q=0;q<nth;q++){ pthread_join(th[q],0); S+=d[q].sum; miss+=d[q].miss; }
  *hi=(u64)(S>>64); *lo=(u64)S; free(t.k); free(t.v); free(d); free(th); return miss;
}
"""

U64P = ctypes.POINTER(ctypes.c_uint64)
_lib = None


def lib():
    """Übersetzt den C-Kern einmal pro Quelltextstand ins temporäre Verzeichnis."""
    global _lib
    if _lib is None:
        tag = hashlib.sha1(C_SOURCE.encode()).hexdigest()[:12]
        path = os.path.join(tempfile.gettempdir(), f"v7_count_{tag}.dylib")
        if not os.path.exists(path):
            d = tempfile.mkdtemp()
            src = os.path.join(d, "v7.c")
            with open(src, "w") as fh:
                fh.write(C_SOURCE)
            tmp = os.path.join(d, "v7.dylib")
            subprocess.run(["clang", "-O3", "-shared", "-fPIC", "-o", tmp, src, "-lpthread"],
                           check=True)
            os.replace(tmp, path)
        _lib = ctypes.CDLL(path)
        _lib.v7_run.restype = ctypes.c_int64
        _lib.v7_dot.restype = ctypes.c_uint64
    return _lib


# Primzahlen unter 2^62, mit Miller-Rabin bestimmt.
def _is_prime(n):
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _primes(count):
    out, x = [], 2 ** 62 - 1
    while len(out) < count:
        if _is_prime(x):
            out.append(x)
        x -= 2
    return out


def _greedy(adj, tri, keep_set):
    """Knotenreihenfolge ab einem Dreieck. Gewählt wird jeweils der Knoten, nach
    dem die Frontier am kleinsten ist. Bei Gleichstand zählt der älteste Nachbar."""
    order = list(tri)
    done = set(tri)
    left = {v: len(adj[v] - done) for v in adj}
    front = [v for v in tri if left[v] > 0 or v in keep_set]
    widths = [len(front)]
    while len(order) < len(adj):
        age = {v: j for j, v in enumerate(front)}
        best = None
        for v in {u for f in front for u in adj[f] if u not in done}:
            nb = [f for f in adj[v] if f in done]
            drop = sum(1 for f in nb if left[f] == 1 and f not in keep_set)
            drop += 1 if left[v] == 0 and v not in keep_set else 0
            key = (-drop, min(age[f] for f in nb), v)
            if best is None or key < best[0]:
                best = (key, v)
        v = best[1]
        order.append(v)
        done.add(v)
        for u in adj[v]:
            left[u] -= 1
        front = [f for f in front + [v] if left[f] > 0 or f in keep_set]
        widths.append(len(front))
    return order, sum(3.0 ** w for w in widths), max(widths)


def find_order(adj, tris, keep=(), max_starts=16):
    """Beste gierige Reihenfolge über mehrere Startdreiecke."""
    keep_set = set(keep)
    tris = sorted(tris, key=lambda t: (len(set(t) & keep_set), t))
    free = [t for t in tris if not set(t) & keep_set] or tris
    step = max(1, len(free) // max_starts)
    return min((_greedy(adj, t, keep_set) for t in free[::step]), key=lambda r: r[1])[0]


def frontier_counts(adj, order, keep=(), threads=1, stats=None):
    """Zählvektor L über den Mustern der Knoten `keep` am Ende der Reihenfolge.

    adj: dict Knoten -> Nachbarmenge. Die ersten drei Knoten von order müssen
    ein Dreieck bilden. Rückgabe: dict Muster (Tupel in Reihenfolge von keep)
    -> L als Python-Ganzzahl.
    """
    front, k, v, primes = _run(adj, order, keep, threads, stats)
    pos = [front.index(x) for x in keep]
    out = {}
    vals = [[int(x) for x in vv] for vv in v]
    for i, key in enumerate(k[0]):
        key = int(key)
        t = canon(tuple(key >> (2 * p) & 3 for p in pos))
        if primes == [0]:
            val = vals[0][i]
        else:
            val, mod = 0, 1
            for j, p in enumerate(primes):
                r = v[j][k[j] == key]
                r = int(r[0]) if len(r) else 0
                val += mod * ((r - val) * pow(mod, -1, p) % p)
                mod *= p
        out[t] = out.get(t, 0) + val
    return out


def _run(adj, order, keep, threads, stats, raw=False):
    keep_set = set(keep)
    a, b, c = order[:3]
    assert b in adj[a] and c in adj[a] and c in adj[b]
    done = set(order[:3])
    left = {x: len(adj[x] - done) for x in adj}
    front = [a, b, c]
    w, nbm, koff, kp = [], [], [0], []
    bound = 1
    for v in order[3:]:
        nb = [f for f in adj[v] if f in done]
        assert set(nb) <= set(front)
        nbs = set(nb)
        # Zwei benachbarte Nachbarn lassen höchstens 2 Farben, ein Nachbar 3.
        bound *= 2 if any(adj[x] & nbs for x in nb) else (3 if nb else 4)
        w.append(len(front))
        nbm.append(sum(1 << front.index(f) for f in nb))
        full = front + [v]
        done.add(v)
        for u in adj[v]:
            left[u] -= 1
        idx = [j for j, f in enumerate(full) if left[f] > 0 or f in keep_set]
        front = [full[j] for j in idx]
        kp += idx
        koff.append(len(kp))
    assert max(w, default=3) < 31
    L = lib()
    A = lambda x, t: np.array(x if x else [0], dtype=t)
    args = (A(w, np.int32), A(nbm, np.uint64), A(koff, np.int32), A(kp, np.int32))

    def call(p):
        K, V, peak = U64P(), U64P(), ctypes.c_uint64()
        n = L.v7_run(len(w), *(x.ctypes.data_as(ctypes.c_void_p) for x in args),
                     ctypes.c_uint64(p), threads, ctypes.byref(K), ctypes.byref(V),
                     ctypes.byref(peak))
        if stats is not None:
            stats.update(peak_states=peak.value, max_frontier=max(w, default=3) + 1)
        if n < 0:
            return None
        if raw:
            return K, V, n
        ks = np.ctypeslib.as_array(K, (n,)).copy()
        vs = np.ctypeslib.as_array(V, (n,)).copy()
        L.v7_free(K)
        L.v7_free(V)
        return ks, vs

    r = call(0)
    if raw:
        assert r is not None
        return front, r
    if r is not None:
        return front, [r[0]], [r[1]], [0]
    m = 1
    while 2 ** (61 * m) <= bound:
        m += 1
    ps = _primes(m)
    rs = [call(p) for p in ps]
    if stats is not None:
        stats["primes"] = m
    return front, [x[0] for x in rs], [x[1] for x in rs], ps


def count_c(t, stats=None, threads=1):
    """c(T): Anzahl der 4-Färbungen der Triangulierung t, geteilt durch 24."""
    order = find_order(t.adj, t.tris)
    d = frontier_counts(t.adj, order, (), threads, stats)
    return d.get((), 0)


def remove_vertex(t, v):
    """Fast-Triangulierung T - v als (adj, Dreiecke)."""
    adj = {u: t.adj[u] - {v} for u in t.adj if u != v}
    return adj, [x for x in t.tris if v not in x]


def ring_vector(t, v, link=None):
    """L-Vektor von T - v über dem Link von v. Rückgabe: (Link, dict Muster -> L)."""
    ring = link or t.link(v)
    adj, tris = remove_vertex(t, v)
    return ring, frontier_counts(adj, find_order(adj, tris, ring, 8), ring)


# ---------------------------------------------------------------------------
# Unabhängige Gegenprobe: direktes Backtracking ohne Frontier
# ---------------------------------------------------------------------------

def brute_count(adj, fixed):
    """Anzahl der eigentlichen 4-Färbungen, die `fixed` (dict) fortsetzen."""
    for u in fixed:
        if any(w in fixed and fixed[w] == fixed[u] for w in adj[u]):
            return 0
    col = dict(fixed)
    rest = [v for v in adj if v not in fixed]

    def rec():
        best, free = None, None
        for v in rest:
            if v not in col:
                f = {0, 1, 2, 3} - {col[u] for u in adj[v] if u in col}
                if best is None or len(f) < len(free):
                    best, free = v, f
        if best is None:
            return 1
        tot = 0
        for c in free:
            col[best] = c
            tot += rec()
            del col[best]
        return tot

    return rec()


def brute_c(t):
    a, b, c = min(t.tris)
    return brute_count(t.adj, {a: 0, b: 1, c: 2})
