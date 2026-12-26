"use strict";

(() => {
  const $ = id => document.getElementById(id);
  const first = Graph.decode(katalog[0]);
  const types = Graph.hexagon(first);
  const en = document.documentElement.lang === "en";
  const number = n => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, en ? "," : "\u202f");
  const extensions = n => en
    ? n + (n === 1 ? " extension" : " extensions")
    : n + (n === 1 ? " Füllung" : " Füllungen");
  const ink = "var(--ink)", paper = "var(--paper)";
  const palette = ["var(--blue)", "var(--gold)", "var(--green)", "var(--red)"];

  function svg(parent, tag, attrs, text) {
    const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [key, value] of Object.entries(attrs)) el.setAttribute(key, value);
    if (text !== undefined) el.textContent = text;
    parent.append(el);
    return el;
  }

  function label(parent, x, y, value, fill, size) {
    svg(parent, "text", {
      x, y: y + size * .35, fill, "text-anchor": "middle",
      "font-size": size, "font-weight": 650, "font-family": "Arial, sans-serif"
    }, value);
  }

  function diagram(target, disk, colors, {hero = false, blocked = false} = {}) {
    const {k, edges} = disk;
    const pos = Graph.layout(disk);
    const mid = hero ? 270 : 240;
    const radius = hero ? 198 : 202;
    const xy = pos.map(p => p.map(n => mid + n * radius));
    const r = Math.min(hero ? 28 : 24, radius * Graph.separation(pos) * .435);
    const ring = colors.slice(0, k).join("");
    const core = colors.slice(k).join("");
    const desc = core ? (en ? "Interior " : "Innen ") + core + "."
      : blocked ? (en ? "No extension." : "Keine Füllung.")
      : (en ? "Interior uncolored." : "Kern noch leer.");
    target.setAttribute("aria-label", "Ring " + ring + ". " + desc);
    target.replaceChildren();
    const pic = svg(target, "g", {class: "appear"});
    if (hero) {
      svg(pic, "circle", {cx: mid, cy: mid, r: radius, fill: paper,
        stroke: "#a5b4c5", "stroke-width": 1.5, "stroke-dasharray": "4 7"});
      for (let i = 0; i < k; i++) {
        const [x, y] = pos[i].map(n => mid + 251 * n);
        label(pic, x, y, i + 1, "var(--muted)", 19);
      }
    }
    // Im blockierten Sechserring brauchen schon 7, 8, 9 drei Farben.
    const highlight = hero && blocked;
    if (highlight) {
      svg(pic, "polygon", {points: xy.slice(6, 9).join(" "), fill: "#fce1dd"});
    }
    for (const [i, j] of edges) {
      const boundary = j < k, inner = i >= k;
      const triangle = highlight && inner && j <= 8;
      const empty = !core && !boundary;
      const stroke = triangle ? palette[3] : boundary ? ink :
        inner && !empty ? ink : "var(--muted)";
      svg(pic, "line", {
        x1: xy[i][0], y1: xy[i][1], x2: xy[j][0], y2: xy[j][1],
        stroke, "stroke-width": boundary ? 4 : triangle ? 3.6 : inner ? 2.5 : 1.7,
        "stroke-opacity": !inner && !boundary ? .62 : 1,
        "stroke-dasharray": empty && !triangle ? "5 5" : "none"
      });
    }
    xy.forEach(([x, y], i) => {
      const color = colors[i];
      const empty = color === undefined;
      const alert = highlight && i >= 6 && i <= 8;
      const point = i < k ? r + (hero ? 3 : 1) : r;
      if (hero && i === 4) {
        svg(pic, "circle", {cx: x, cy: y, r: point + 6, fill: paper,
          stroke: blocked ? ink : palette[2], "stroke-width": 2.5,
          "stroke-dasharray": blocked ? "5 4" : "none"});
      }
      svg(pic, "circle", {
        cx: x, cy: y, r: point, fill: empty ? paper : palette[color],
        stroke: empty ? (alert ? palette[3] : "var(--muted)") : paper,
        "stroke-width": empty ? 2.4 : 2
      });
      const foreground = empty ? (alert ? palette[3] : "var(--muted)") :
        color === 1 ? "#15243c" : "#ffffff";
      label(pic, x, y, empty ? (blocked ? "?" : "·") : color, foreground,
            Math.max(18, point * .97));
    });
  }

  // Die drei Schritte des Beispiels zeigen dieselbe Zeichnung.
  const steps = en ? [
    ["The triangle needs a third color.",
     "The ring alternates between 0 and 1. Every interior vertex touches both colors, leaving just 2 and 3 for the highlighted triangle.",
     "Switch vertex 5"],
    ["One vertex changes from 0 to 2.",
     "The ring now reads 010121. The lower-right interior vertex can use color 0, so the triangle has three colors available.",
     "Color the interior"],
    ["All 21 edges join different colors.",
     "The four interior vertices take colors 2, 3, 0 and 3. Of the 256 assignments, this is the only one that fits.",
     "Start again"]
  ] : [
    ["Das Dreieck blockiert.",
     "Am Rand wechseln sich 0 und 1 ab. Jeder innere Knoten sieht beide Farben. Für das markierte Dreieck bleiben nur 2 und 3.",
     "Ecke 5 wechseln"],
    ["Eine Ecke wechselt von 0 auf 2.",
     "Jetzt liest sich der Rand als 010121. Unten rechts im Kern wird die Farbe 0 frei. Damit hat das Dreieck wieder drei Farben zur Auswahl.",
     "Kern ausfüllen"],
    ["Alle 21 Kanten passen.",
     "Die vier Knoten im Kern tragen die Farben 2, 3, 0 und 3. Für diesen Rand ist das die einzige passende Füllung von 256 Möglichkeiten.",
     "Noch einmal"]
  ];
  let step = 0;
  const tabs = document.querySelectorAll(".steps button");
  function showStep(i) {
    step = i;
    const [title, text, action] = steps[i];
    $("schritt").textContent = title;
    $("erklaerung").textContent = text;
    $("weiter").firstChild.textContent = action + " ";
    $("weiter").lastElementChild.textContent = i === 2 ? "↺" : "→";
    tabs.forEach((b, j) => b.setAttribute("aria-pressed", String(i === j)));
    const ring = i === 0 ? "010101" : "010121";
    const colors = i === 2 ? types.get(ring)[0] : Array.from(ring, Number);
    diagram($("beispiel"), first, colors, {hero: true, blocked: i === 0});
  }
  tabs.forEach((b, i) => b.addEventListener("click", () => showStep(i)));
  $("weiter").addEventListener("click", () => showStep((step + 1) % steps.length));
  showStep(0);

  // Die kleinen Sechsecke zeigen die Farben und die Zahl der Lösungen.
  const buttons = new Map();
  let selected;
  let solution;
  function showType(ring, index = 0) {
    selected = ring;
    solution = index;
    const choices = types.get(ring);
    const n = choices.length;
    const msg = en
      ? (n === 0 ? "blocked" : n === 1 ? "one extension" : "extension " + (index + 1) + " of " + n)
      : (n === 0 ? "blockiert" : n === 1 ? "eine Füllung" : "Füllung " + (index + 1) + " von " + n);
    $("ergebnis").textContent = ring + " · " + msg;
    $("andere").disabled = n < 2;
    buttons.forEach((button, word) => button.setAttribute("aria-pressed", String(word === ring)));
    diagram($("typbild"), first, choices[index] || Array.from(ring, Number), {blocked: !n});
  }

  const hex = Graph.layout(first).slice(0, 6);
  for (const [ring, choices] of types) {
    const b = document.createElement("button");
    b.className = "type";
    b.type = "button";
    b.dataset.n = choices.length;
    b.setAttribute("aria-label", ring + ", " + extensions(choices.length));
    const icon = svg(b, "svg", {"aria-hidden": true, viewBox: "0 0 54 54"});
    hex.forEach(([x, y], j) => {
      svg(icon, "circle", {cx: 27 + 20 * x, cy: 27 + 20 * y, r: 6, fill: palette[ring[j]],
        stroke: "#ffffff", "stroke-width": .6});
    });
    label(icon, 27, 27, choices.length, "currentColor", 15);
    b.append(ring);
    b.addEventListener("click", () => showType(ring));
    $("typen").append(b);
    buttons.set(ring, b);
  }
  $("andere").addEventListener("click", () => {
    const n = types.get(selected).length;
    if (n > 1) showType(selected, (solution + 1) % n);
  });
  showType("010123");

  // Die Verteilung und die Navigation beziehen sich auf dieselbe Datenquelle.
  const groups = new Map();
  katalog.forEach(([k], index) => {
    if (!groups.has(k)) groups.set(k, {firstId: index + 1, count: 0});
    groups.get(k).count++;
  });
  const largest = Math.max(...Array.from(groups.values(), group => group.count));
  let current;
  function showDisk(id) {
    if (!Number.isInteger(id) || id < 1 || id > katalog.length) return;
    current = id;
    const disk = Graph.decode(katalog[id - 1]);
    const {k, adj, extendible} = disk;
    const words = (3 ** k + (k % 2 === 0 ? 15 : -3)) / 24;
    $("nummer").value = id;
    $("vorher").disabled = id === 1;
    $("nachher").disabled = id === katalog.length;
    groups.forEach(({button}, size) => button.setAttribute("aria-pressed", String(size === k)));
    $("auswahl").textContent = (en ? "No. " : "Nr. ") + number(id) + " · Ring " + k + " · " +
      (adj.length - k) + (en ? " interior vertices" : " innere Knoten");
    $("anzahl").textContent = en
      ? number(extendible) + " of " + number(words) + " boundary types extend."
      : number(extendible) + " von " + number(words) + " Randtypen lassen sich fortsetzen.";
    $("anteil").textContent = "≥ 1 / " + number(2 ** (k - 1) - 1);
    diagram($("zeichnung"), disk, Graph.color(disk));
  }
  for (const [k, group] of groups) {
    const b = document.createElement("button");
    group.button = b;
    b.className = "bar";
    b.type = "button";
    b.setAttribute("aria-label", en
      ? "Ring length " + k + ", " + number(group.count) + (group.count === 1 ? " configuration" : " configurations")
      : "Ringlänge " + k + ", " + number(group.count) + (group.count === 1 ? " Kern" : " Kerne"));
    for (const [name, value] of [["size", k], ["mark", ""], ["value", number(group.count)]]) {
      const item = document.createElement("span");
      item.className = name;
      item.textContent = value;
      if (name === "mark") item.style.width = 100 * group.count / largest + "%";
      b.append(item);
    }
    b.addEventListener("click", () => showDisk(group.firstId));
    $("balken").append(b);
  }
  $("wahl").addEventListener("submit", e => {
    e.preventDefault();
    showDisk($("nummer").valueAsNumber);
  });
  $("vorher").addEventListener("click", () => showDisk(current - 1));
  $("nachher").addEventListener("click", () => showDisk(current + 1));
  showDisk(797);
})();
