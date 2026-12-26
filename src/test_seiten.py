"""Offline-Prüfungen für die Karte und die beiden Sprachfassungen des Atlas."""
from collections import defaultdict
from html.parser import HTMLParser
from itertools import product
from pathlib import Path
import unittest
from urllib.parse import unquote, urlsplit

from gradlisten import LIST

ROOT = Path(__file__).resolve().parents[1]


class Page(HTMLParser):
    def __init__(self, filename):
        super().__init__()
        self.ids = []
        self.links = []
        self.regions = []
        self.feed((ROOT / filename).read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        data = dict(attrs)
        if "id" in data:
            self.ids.append(data["id"])
        if tag == "polygon" and "data-color" in data:
            self.regions.append((int(data["data-color"]), data["points"].split()))
        for name in ("href", "src"):
            if name in data:
                self.links.append(data[name])


class Website(unittest.TestCase):
    def test_karte_und_farbwechsel(self):
        regions = Page("index.html").regions
        colors = tuple(color for color, _ in regions)
        self.assertEqual(colors[:6], (0, 1, 0, 1, 2, 1))

        # Nur gemeinsame Seiten erzeugen eine Kante. Nummerierung ab 1 wie in V19.
        sides = defaultdict(list)
        for i, (_, points) in enumerate(regions, 1):
            for a, b in zip(points, points[1:] + points[:1]):
                sides[frozenset([a, b])].append(i)
        self.assertTrue(all(len(pair) <= 2 for pair in sides.values()))
        edges = [tuple(pair) for pair in sides.values() if len(pair) == 2]

        with LIST.open() as source:
            self.assertEqual(next(source).strip(), "1")
            count, ring, *_ = map(int, next(source).split())
            next(source)
            expected = set()
            for _ in range(count):
                i, _, *neighbors = map(int, next(source).split())
                expected.update((i, j) for j in neighbors if i < j)
        self.assertEqual((count, ring), (len(regions), 6))
        self.assertCountEqual(edges, expected)

        def fillings(boundary):
            for inside in product(range(4), repeat=count - ring):
                row = boundary + inside
                if all(row[i - 1] != row[j - 1] for i, j in edges):
                    yield inside

        self.assertEqual(list(fillings(colors[:ring])), [colors[ring:]])
        self.assertEqual(list(fillings((0, 1, 0, 1, 0, 1))), [])

    def test_einstieg_und_atlas(self):
        pages = {name: Page(name) for name in (
            "index.html", "visualisierung/index.html", "visualisierung/en.html"
        )}
        # Dieselbe Steuerung in ansicht.js bedient beide Sprachen.
        self.assertCountEqual(pages["visualisierung/index.html"].ids,
                              pages["visualisierung/en.html"].ids)
        for name, page in pages.items():
            self.assertEqual(len(page.ids), len(set(page.ids)))
            for link in page.links:
                url = urlsplit(link)
                if url.scheme:
                    continue
                with self.subTest(page=name, link=link):
                    self.assertFalse(url.netloc or url.path.startswith("/"))
                    target = ROOT / name
                    if url.path:
                        target = (target.parent / unquote(url.path)).resolve()
                    self.assertTrue(target.is_relative_to(ROOT) and target.is_file())
                    if url.fragment:
                        dest = pages.get(target.relative_to(ROOT).as_posix()) or Page(target)
                        self.assertIn(unquote(url.fragment), dest.ids)


if __name__ == "__main__":
    unittest.main()
