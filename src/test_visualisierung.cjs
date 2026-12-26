// Offline mit "node src/test_visualisierung.cjs", ohne npm-Pakete.
"use strict";
const assert = require("node:assert/strict");
const Graph = require("../visualisierung/graph.js");
const data = require("../visualisierung/daten.js");

const counts = [];
const first = Graph.decode(data[0]);
const types = Graph.hexagon(first);
assert.equal(types.size, 31);
assert.equal([...types.values()].filter(a => a.length).length, first.extendible);
assert.equal([...types.values()].flat().length, first.completions);
assert.deepEqual(types.get("010101"), []);
assert.deepEqual(types.get("010121"), [[0,1,0,1,2,1,2,3,0,3]]);
assert.equal(types.get("010123").length, 2);

function side([x, y], [u, v], [a, b]) {
  return (u - x) * (b - y) - (v - y) * (a - x);
}

for (const [i, row] of data.entries()) {
  const disk = Graph.decode(row);
  const {k, adj, edges} = disk;
  const points = Graph.layout(disk);
  const c = Graph.color(disk);
  const msg = "Kern " + (i + 1);
  counts[k] = (counts[k] || 0) + 1;
  assert.equal(edges.length, 3 * adj.length - 3 - k, msg);
  assert.ok(c.every(color => Number.isInteger(color) && color >= 0 && color <= 3), msg);
  assert.ok(Graph.separation(points) > .15, msg);
  for (let j = 0; j < k; j++) assert.ok(adj[j].includes((j + 1) % k), msg);
  for (const [x, y] of edges) {
    assert.ok(x < y && c[x] !== c[y], msg);
    // Alle nicht anliegenden Kanten müssen sich auch in der Zeichnung verfehlen.
    const p = points[x], q = points[y];
    for (const [u, v] of edges) {
      if (x >= u || u === y || v === y) continue;
      const r = points[u], s = points[v];
      if (side(p, q, r) * side(p, q, s) < 0 && side(r, s, p) * side(r, s, q) < 0) {
        assert.fail(msg + " hat eine Kreuzung");
      }
    }
  }
}
assert.equal(data.length, 6929);
assert.deepEqual(counts.slice(6), [1, 1, 5, 15, 62, 216, 717, 1598, 2318, 1996]);
console.log("31 Randtypen und 6929 Färbungen und Einbettungen geprüft.");
