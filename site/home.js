"use strict";

(() => {
  const byId = id => document.getElementById(id);

  // A side is a pair of coordinates. A corner alone is not an adjacency.
  function dual(regions) {
    const owners = new Map();
    const adj = regions.map(() => []);
    const edges = [];
    regions.forEach((region, i) => {
      const points = region.getAttribute("points").trim().split(/\s+/);
      points.forEach((a, j) => {
        const b = points[(j + 1) % points.length];
        const key = [a, b].sort().join(" ");
        if (owners.has(key)) {
          const neighbor = owners.get(key);
          adj[i].push(neighbor);
          adj[neighbor].push(i);
          edges.push([neighbor, i]);
        } else {
          owners.set(key, i);
        }
      });
    });
    return {k: 6, adj, edges};
  }

  function setupExample() {
    const diagram = byId("diagram");
    const regions = Array.from(byId("regions").children);
    const disk = dual(regions);
    const solutions = Graph.hexagon(disk);
    const points = Graph.layout(disk).map(([x, y]) => [160 * x, 160 * y]);
    const network = byId("network");
    function add(tag, attrs) {
      const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
      for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
      network.append(node);
      return node;
    }
    for (const [i, j] of disk.edges) {
      const [x1, y1] = points[i], [x2, y2] = points[j];
      add("line", {x1, y1, x2, y2, class: j < disk.k ? "rim" : "edge"});
    }
    const nodes = points.map(([cx, cy], i) => {
      if (i === 4) add("circle", {cx, cy, r: 28, class: "ring"});
      const dot = add("circle", {cx, cy, r: i < disk.k ? 23 : 20});
      const label = add("text", {x: cx, y: cy + 6.5});
      return {dot, label};
    });

    const result = byId("result");
    const toggle = byId("switch");
    const mapButton = byId("show-map");
    const graphButton = byId("show-graph");
    let graph = false;
    let boundary = "010121";

    function render() {
      const [solution] = solutions.get(boundary);
      const colors = solution || Array.from(boundary, Number);
      regions.forEach((region, i) => {
        const color = colors[i] ?? "open";
        region.dataset.color = color;
        nodes[i].dot.dataset.color = color;
        nodes[i].label.textContent = colors[i] ?? "?";
      });
      const action = graph ? "Switch vertex 5" : "Switch region 5";
      toggle.querySelector("span").textContent = action;
      toggle.setAttribute("aria-label", action + (solution ? " from green to blue" : " from blue to green"));
      diagram.classList.toggle("graph", graph);
      mapButton.setAttribute("aria-pressed", String(!graph));
      graphButton.setAttribute("aria-pressed", String(graph));
      result.toggleAttribute("data-blocked", !solution);
      result.textContent = solution
        ? "Exactly one coloring fits the center."
        : "No solution. Only two colors remain for a triangle.";
      byId("map-title").textContent = graph
        ? "The adjacency graph. Digits on vertices indicate colors."
        : "A map with six outer regions and four inner regions.";
      byId("map-description").textContent = "Clockwise from the upper left, the outer colors are " +
        [...boundary].join(", ") + ". " + result.textContent +
        (solution ? " Interior colors in vertex order are " + solution.slice(disk.k).join(", ") + "." : "");
    }
    mapButton.addEventListener("click", () => { graph = false; render(); });
    graphButton.addEventListener("click", () => { graph = true; render(); });
    function switchColor() {
      boundary = boundary === "010121" ? "010101" : "010121";
      render();
    }
    toggle.addEventListener("click", switchColor);
    // Clicking the highlighted region or its number is a shortcut for the button.
    diagram.querySelectorAll(".target").forEach(el => el.addEventListener("click", switchColor));
    diagram.classList.add("interactive");
    render();
    document.querySelector(".tools").hidden = false;
  }

  if (typeof Graph !== "undefined") setupExample();

  const copy = byId("copy");
  if (navigator.clipboard?.writeText) {
    copy.hidden = false;
    copy.setAttribute("aria-label", "Copy example commands");
    copy.addEventListener("click", async () => {
      const status = byId("copy-message");
      try {
        await navigator.clipboard.writeText(byId("commands").textContent);
        status.textContent = "Commands copied.";
      } catch {
        status.textContent = "Select the two commands above and copy them manually.";
      }
    });
  }
})();
