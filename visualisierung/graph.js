"use strict";

// Reine Rechenfunktionen. Die Zeichnung ist unabhängig vom Beweisprüfer.
const Graph = (() => {
  function decode([k, extendible, completions, code]) {
    const groups = code.split(".");
    const adj = groups.map(() => []);
    const edges = [];
    groups.forEach((letters, i) => {
      for (const letter of letters) {
        const j = parseInt(letter, 36);
        adj[i].push(j);
        adj[j].push(i);
        edges.push([i, j]);
      }
    });
    return {k, extendible, completions, adj, edges};
  }

  // Die erste auftretende Farbe heisst 0, die nächste neue Farbe 1 usw.
  // Rotationen und Spiegelungen sind keine Umbenennungen der Farben.
  function hexagon(disk) {
    const types = new Map();
    function visit(ring) {
      if (ring.length === 6) {
        if (ring[5] === ring[0]) return;
        const good = [];
        for (let n = 0; n < 256; n++) {
          const colors = ring.concat([n & 3, (n >> 2) & 3, (n >> 4) & 3, n >> 6]);
          if (disk.edges.every(([u, v]) => colors[u] !== colors[v])) good.push(colors);
        }
        types.set(ring.join(""), good);
        return;
      }
      const next = Math.min(3, 1 + Math.max(...ring));
      for (let c = 0; c <= next; c++) {
        if (c !== ring[ring.length - 1]) visit([...ring, c]);
      }
    }
    visit([0]);
    return types;
  }

  // Suche eine Beispielfärbung, zuerst an Knoten mit wenig freien Farben.
  // Die Anzahlen im Atlas kommen separat aus der geprüften Parametertabelle.
  function color({adj}) {
    const colors = adj.map(() => -1);
    function assign(left) {
      if (!left) return true;
      let pos = -1, choices;
      for (let i = 0; i < adj.length; i++) {
        if (colors[i] !== -1) continue;
        const free = [0, 1, 2, 3].filter(c => adj[i].every(j => colors[j] !== c));
        if (!free.length) return false;
        if (pos < 0 || free.length < choices.length ||
            (free.length === choices.length && adj[i].length > adj[pos].length)) {
          pos = i;
          choices = free;
        }
      }
      for (const c of choices) {
        colors[pos] = c;
        if (assign(left - 1)) return true;
      }
      colors[pos] = -1;
      return false;
    }
    if (!assign(colors.length)) throw new Error("Keine Beispielfärbung gefunden.");
    return colors;
  }

  // Die Knoten des Rings bilden ein regelmässiges Vieleck. Die inneren Knoten
  // liegen jeweils im Schwerpunkt ihrer Nachbarn (baryzentrische Einbettung).
  function layout({k, adj}) {
    const points = adj.map((_, i) => {
      const angle = (i - 1) * 2 * Math.PI / k - Math.PI / 2;
      return i < k ? [Math.cos(angle), Math.sin(angle)] : [0, 0];
    });
    for (let step = 0; step < 160; step++) {
      let change = 0;
      for (let i = k; i < adj.length; i++) {
        let x = 0, y = 0;
        for (const j of adj[i]) {
          x += points[j][0];
          y += points[j][1];
        }
        x /= adj[i].length;
        y /= adj[i].length;
        change = Math.max(change, Math.abs(points[i][0] - x), Math.abs(points[i][1] - y));
        points[i] = [x, y];
      }
      if (change < 1e-10) break;
    }
    return points;
  }

  function separation(points) {
    let gap = Infinity;
    points.forEach(([x, y], i) => {
      for (let j = 0; j < i; j++) {
        gap = Math.min(gap, Math.hypot(x - points[j][0], y - points[j][1]));
      }
    });
    return gap;
  }

  return {decode, hexagon, color, layout, separation};
})();

if (typeof module !== "undefined") module.exports = Graph;
