"""Gegenproben und absichtlich beschädigte Belege. Originaldateien bleiben unverändert."""
import subprocess
import tempfile
import unittest
from pathlib import Path

import gegenprobe as G
import lokal as L
import vorbereiten as V
from pruefen import build, orbit_count

HERE = L.HERE


class Pruefungen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.K = L.patches()
        cls.preise = list(map(int, (HERE/'preise7.txt').read_text().split()))

    def test_ikosaeder(self):
        disk = self.K[1]
        adj = {v:set(nb) for v,nb in disk.adj.items()}
        adj[11] = {1,2,3,6,12}
        adj[12] = {3,4,5,6,11}
        for v in [11,12]:
            for w in adj[v]:
                adj[w].add(v)
        self.assertTrue(all(len(nb)==5 for nb in adj.values()))
        order = [1,2,3,4,5,6,11,12,7,8,9,10]
        colors = {}
        counts = []

        def visit(j):
            if j == 12:
                return 1
            v = order[j]
            n = 0
            for c in set(range(4)) - {colors.get(w) for w in adj[v]}:
                colors[v] = c
                n += visit(j+1)
                del colors[v]
            if j == 8:
                counts.append(n)
            return n

        total = visit(0)
        self.assertEqual((len(counts),sum(c>0 for c in counts),total),(312,192,240))
        self.assertEqual(G.count(disk, (0,1,0,1,0,1)),0)
        self.assertEqual(G.count(disk, (0,1,0,1,2,1)),1)

    def test_typen_und_bahnen(self):
        for k in range(4,9):
            types, rows = G.system(k)
            self.assertEqual(len(types),(3**k+(15 if k%2==0 else -3))//24)
            self.assertEqual(len(rows),orbit_count(k)+int(k%2==0))

    def test_falsche_drehlage(self):
        K = self.K[1]
        bad = L.Patch(K.number,K.ring,K.extensions,dict(K.adj))
        bad.adj[7] = tuple(reversed(bad.adj[7]))
        with self.assertRaises(ValueError):
            bad.inspect()

    def test_bild_und_fehlende_injektivitaet(self):
        self.assertEqual(L.image(self.K[1],12,'1 12 24 13'.split()),
                         {1:5,12:5,24:5,13:5})
        with self.assertRaises(ValueError):
            L.image(self.K[1],12,'1 12 24 24'.split())

    def test_symmetrie_ohne_vorgaenger(self):
        self.assertFalse(L.sym_done(5,0,[(0,0)],1,1))
        with tempfile.TemporaryDirectory() as tmp:
            tree = Path(tmp)/'leer'
            tree.write_text('Degree 5\nQ.E.D.\n')
            with self.assertRaises(ValueError):
                L.tree(5,None,tree)

    def test_gradminimum_nicht_abgedeckt(self):
        box = L.box({1:(5,6)})
        p = {((1,6),):(1, ['1'])}
        self.assertFalse(L.Cover(5,p).prove(box))
        p[((1,5),)] = (2,['1'])
        self.assertTrue(L.Cover(5,p).prove(box))

    def test_scharfe_schranke_und_negative_bahn(self):
        self.assertEqual(G.verify(self.K[7],self.preise)['model'],dict(total=127,good=1))
        y = self.preise.copy()
        # Die Typsummen bleiben unverändert. Die Bahn (3,24,159,186)
        # hat jetzt die Summe -1.
        y[3] -= 1
        y[4] += 1
        with self.assertRaisesRegex(ValueError,'negative Bahn'):
            G.verify(self.K[7],y)

    def test_falsche_basisregeln(self):
        with self.assertRaisesRegex(ValueError, 'Prüfsumme'):
            V.combine(b'0 0 0\n', (HERE/'regeln-v19.txt').read_bytes())

    @unittest.skipUnless(L.RULES.is_file(), 'Für diesen Test zuerst vorbereiten.py ausführen')
    def test_sechs_eingaenge_als_cliquen(self):
        # Paarweise geschnittene Intervalle einer Koordinate haben einen
        # gemeinsamen Punkt. Alle nichtleeren Sechserschnitte sind daher
        # genau die 6-Cliquen des Verträglichkeitsgraphen.
        rules = dict(L.outlets(12,L.read_rules()))

        def compatible(a,b):
            return all(max(a[p][0],b[p][0]) <= min(a[p][1],b[p][1])
                       for p in a.keys() & b.keys())

        graph = {i:{j for j in rules if j>i and compatible(rules[i],rules[j])}
                 for i in rules}

        def cliques(t, choices):
            if len(t)==6:
                yield t
                return
            for v in choices:
                yield from cliques(t+(v,),choices & graph[v])

        need = set(cliques((),set(rules)))
        self.assertEqual(len(need),93)
        splits = 0
        for row in (HERE/'sechser.tsv').read_text().splitlines()[1:]:
            entries, cid, img, where, alt, alt_img = row.split('\t')
            vertices = tuple(map(int,entries.split()))
            need.remove(vertices)
            cond = {}
            for v in vertices:
                for p,(lo,hi) in rules[v].items():
                    cond.setdefault(p,set(range(5,10))).intersection_update(range(lo,hi+1))
            self.assertTrue(all(cond.values()))
            def fits(i, places):
                req = L.image(self.K[int(i)],12,places.split())
                self.assertTrue(all(cond[p]=={g} for p,g in req.items()))
            if where!='-':
                splits += 1
                p = int(where)
                self.assertEqual(cond[p],{5,6})
                cond[p] = {5}
                fits(alt,alt_img)
                cond[p] = {6}
            fits(cid,img)
        self.assertEqual(splits,6)
        self.assertFalse(need)

    def test_cpp_lehnt_fehler_ab(self):
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            exe = build(tmp)
            jobs = tmp/'jobs'
            jobs.write_text('7 0 0 0\n')
            price = tmp/'gewichte'
            cmd = [str(exe),str(L.LIST),str(jobs),str(price)]
            for correct in [True,False]:
                y = self.preise.copy()
                if not correct:
                    y[3] -= 1
                    y[4] += 1
                price.write_text(' '.join(map(str,y)))
                p = subprocess.run(cmd, capture_output=True, text=True)
                self.assertEqual(p.returncode==0,correct)
                if not correct:
                    self.assertIn('negative Bahnsumme',p.stderr)
            bad = tmp/'falsch.conf'
            block = L.LIST.read_text().split('\n\n',1)[0]
            bad.write_text(block.replace('10 6 16 0','10 6 15 0')+'\n')
            jobs.write_text('1 8 0 0\n')
            cmd[1] = str(bad)
            p = subprocess.run(cmd,capture_output=True,text=True)
            self.assertNotEqual(p.returncode,0)
            self.assertIn('Anzahl fortsetzbarer Typen',p.stderr)


if __name__ == '__main__':
    unittest.main(verbosity=2)
