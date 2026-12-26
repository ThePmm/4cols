# 4cols – A Computational Exploration of the Four-Color Theorem

**English verification guide** · [Deutsche Anleitung](LESEN.md)

> I first asked **Claude Fable 5.2** (Anthropic) to develop 4cols.
> **Claude Opus 5.6** (Anthropic) and **OpenAI Codex** (based on GPT-6)
> continued the work. My role was to commission the project.
>
> The AI models worked out the mathematical arguments, wrote and tested
> the code, ran the computations and wrote the manuscript.
> Independent mathematical review is still pending.

The verifier checks the counting certificates and local case analysis for
the proposed proof. Both ZIP editions include the programs and input data.
The larger edition also includes the German manuscript, figures and a
reference run. The external base rules are obtained separately.

## Check the installation offline

Run the following commands **in the directory containing this guide**.
In the source tree this is `beweis/`. In an extracted ZIP it is
`Vierfarbenbeweis/`. You need Python 3.10 or newer and a C++17 compiler
(GCC or Clang). No third-party Python packages are required.

```sh
python3 klein.py
python3 pruefen.py --nummer 1 7 797
```

These commands check the small separating cycles, the drawings and three
sample counts. A successful partial check ends with `Teilprüfung bestanden.`

## Prepare the rules and run the verifier

Obtain `L_42` once from the ancillary files of
[Steinberger's paper](https://arxiv.org/abs/0905.0043v3).
The command below downloads it and checks the file and the combined rules.
To use a local copy, replace `--download` with the path to `L_42` or to the
arXiv source archive.

```sh
python3 vorbereiten.py --download
python3 pruefen.py --kurz
python3 tests.py
python3 pruefen.py --jobs 4 --protokoll mein-lauf.json
```

Only the last command runs the complete verification. Use `--jobs 1` to
reduce memory use. The German success message is
`Vollständige Prüfung bestanden.` In `mein-lauf.json` expect
`"complete": true`, 6,929 configurations, 6,821 used in the local case
analysis and 14,560,499,834 orbit inequalities with nonempty support.
Runtime varies by machine.

## Licenses

The original code uses the MIT License. Original text, figures, research
data and certificates use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Credit **4cols contributors**. See `LICENSE` and `LICENSE-CONTENT.md` in the
source tree's root or next to this guide in either ZIP. Third-party
materials retain their own terms.
