# 4cols – A Computational Exploration of the Four-Color Theorem

**English** · [Deutsch](README.de.md) · [Project website](https://thepmm.github.io/4cols/) · [Explore the atlas](https://thepmm.github.io/4cols/visualisierung/en.html)

A reproducible computer-assisted proof approach based on local counting,
Kempe classes and independently checkable certificates.

> **Who developed 4cols?**
>
> I first asked **Claude Fable 5.2** (Anthropic) to develop 4cols.
> **Claude Opus 5.6** (Anthropic) and **OpenAI Codex** (based on GPT-6)
> continued the work. My role was to commission the project.
>
> The AI models worked out the mathematical arguments, wrote and tested
> the code, ran the computations and wrote the manuscript.
> The [research report](https://thepmm.github.io/4cols/bericht/) also
> documents the contributions of ten additional AI agents.

The project has yet to undergo independent mathematical review or formal
verification in a proof assistant. It makes no claim of priority.

[Manuscript](beweis/Beweis.md) · [PDF](beweis/Vierfarbenbeweis.pdf) ·
[Read online](https://thepmm.github.io/4cols/beweis/) · [Verification results](beweis/prueflauf.json) ·
[Change log](AENDERUNGEN.md)

The website and [interactive atlas](https://thepmm.github.io/4cols/visualisierung/en.html)
are available in English. The manuscript, research notes and command-line messages are in German.
See [Reproduce the computation](#reproduce-the-computation) for instructions in English.

## Can the coloring be extended?

Remove a small group of vertices from a plane triangulation and color the
remaining graph with four colors. How often can you fill the hole while
keeping every color already assigned?

![The boundary 010101 leaves only two colors for an inner triangle. Switching vertex 5 to color 2 gives 010121 and a unique extension, 2303.](figures/v23_farbwechsel.en.svg)

Read the six boundary vertices clockwise from the upper left. With boundary
`010101`, every interior vertex has neighbors of both colors 0 and 1.
That leaves just two colors for a triangle. Switching vertex 5 from 0 to 2
frees color 0 for the lower-right interior vertex.

Try the [interactive map](https://thepmm.github.io/4cols/) or download
the project and open `index.html` in a browser. The [English atlas](visualisierung/en.html)
also runs offline. It checks all 256 assignments to the
four interior vertices for each of the 31 boundary types and lets you
explore all 6,929 configurations.

## What the argument claims

A **Kempe switch** swaps two colors on one connected component of the
subgraph they induce. Colorings reachable from one another by such switches
form a **Kempe class**.

For each listed configuration occurring as specified in
[Section 7](beweis/Beweis.md#7-vom-kern-zur-lücke), remove its interior.
If the boundary walk has length *k*, the proposed lower bound on the
fraction of colorings that extend directly **in every Kempe class** is

> **1 / (2<sup>k−1</sup> − 1)** for **6 ≤ k ≤ 15**.

Each coloring of the remaining graph counts once, even if it has several
extensions. A separate discharging argument shows why a smallest
counterexample would have to contain one of the listed configurations.

| What the [full run](beweis/prueflauf.json) checked | Count |
|---|---:|
| Configurations with ring lengths 6 through 15 | 6,929 |
| Distinct configurations used in the discharging argument | 6,821 |
| Oriented rule entries from 42 base rules and 93 additions | 272 |
| Orbit inequalities with nonempty support checked using integer arithmetic | 14,560,499,834 |

The [Python verifier](beweis/lokal.py) checks the local case analysis.
The [C++ counter](beweis/zaehlen.cpp) reconstructs and checks the counting
certificates. Both run independently of the programs that searched for
the configurations and weights.

## Reproduce the computation

Run these commands from the project root with **Python 3.10 or later**
and a **C++17 compiler** (GCC or Clang). The verifier uses only the Python
standard library and builds the counter in a temporary directory.

### Try three configurations offline

```sh
python3 beweis/klein.py
python3 beweis/pruefen.py --nummer 1 7 797
```

The first command checks separating cycles of lengths four and five.
The second checks the drawings and runs the count for the three selected
configurations. Number 1 is the example above.

### Run the full verification

The local case analysis needs John Steinberger's file `L_42` from
[arXiv:0905.0043v3](https://arxiv.org/abs/0905.0043v3). Download it once.

```sh
python3 beweis/vorbereiten.py --download
```

If you already have the file or the arXiv source archive, replace
`--download` with its path. The script checks the SHA-256 digests of
the input and the combined rules. All subsequent steps work offline.

```sh
python3 beweis/pruefen.py --kurz
python3 beweis/tests.py
python3 beweis/pruefen.py --jobs 4 --protokoll mein-lauf.json
```

Only the last command runs the full check. It took about 23 minutes with
four workers on Apple Silicon. Use `--jobs 1` to reduce memory use.
A successful full run prints `Vollständige Prüfung bestanden.` and writes
`"complete": true` to `mein-lauf.json`. Compare it with the
[reference run](beweis/prueflauf.json), allowing for a different runtime.

## Research notes and review

The 23 experiments include unsuccessful approaches. The method builds on
Robertson, Sanders, Seymour and Thomas and on
[Steinberger](https://arxiv.org/abs/0905.0043v3). The [list comparison](results/v19_s5_final.json)
finds 2,178 configurations in common with Steinberger's list of 2,822.
The larger 4cols list reduces the maximum ring length from 16 to 15.

For a mathematical review, the key passages are Sections 2–3 on switch
orbits and multiplicities, Sections 7–8 on repeated boundary vertices
and Section 16 on unbounded degrees. The stronger
[single-vertex conjecture](notes/v22_nachtrag.md) remains open in this project.

- [D-reducibility checks](notes/v19.md) · [Rule search](notes/v21.md) · [Counting certificates](notes/v23.md)
- [Verification guide in English](beweis/README.md) · [Experiments and dependencies](notes/reproduktion.md) · [External inputs](src/discharge/data/QUELLEN.md)
- [Literature](notes/literatur.md) · [Open questions](notes/fortsetzung.md)

## Licenses

The project's original software is available under the [MIT License](LICENSE).
The original text, figures, research data and certificates are available
under [CC BY 4.0](LICENSE-CONTENT.md). Credit **4cols contributors**.
Third-party material retains its own terms.
