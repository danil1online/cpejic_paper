# Paper 1 (sub-step 1.1.4) — CPEJIC: bilingual article + bibliography

## Files

| File | Role |
|---|---|
| `paper_en.md` | **Primary** English IMRAD article (Markdown). |
| `paper_ru.md` | **Primary** Russian IMRAD article (Markdown), identical in substance. |
| `main_en.tex` | LaTeX mirror of the English article (`article` class, T1/utf8). |
| `main_ru.tex` | LaTeX mirror of the Russian article (`babel` russian + T2A fontenc). |
| `refs.bib` | Journal-only main bibliography, entries [1]–[13] in citation order. |
| `references_pending.md` | The 8 blocked/pending URLs and what still needs verification (no network access was available at preparation time). |

Both LaTeX mirrors use `\bibliographystyle{unsrt}` + `\bibliography{refs}` and
include the figures via `\includegraphics{../results/figs/...}`.

## Reading

Markdown is the canonical text; read `paper_en.md` / `paper_ru.md` directly.
All numbers in the papers are traceable to `results/manifest.json` (single
source of truth) and its strict-JSON sidecars (`results/m3c_validation.json`,
`results/series_e.json`); no experiment was re-run for the paper text.

## Building (optional)

A TeX installation is **not** required: Markdown is primary, and this
environment has no `pdflatex` (checked with `command -v pdflatex`), so LaTeX
compilation was skipped here. Where a TeX distribution is available:

```bash
cd paper
pdflatex main_en && bibtex main_en && pdflatex main_en && pdflatex main_en
pdflatex main_ru && bibtex main_ru && pdflatex main_ru && pdflatex main_ru
```

Note for `main_ru.tex`: T2A Cyrillic font support (`cm-super` or
`texlive-lang-cyrillic`) is required by the Russian mirror.

## Bibliography status

Entries 5 (szelag2022), 6 (srmoverview2022), 11 (lankin2018) and 12
(sakhavov2014) carry `% TODO` markers in `refs.bib`; the verification items
and the 8 blocked URLs are listed in `references_pending.md`. Software
(ngspice-39, PySpice 1.5, NGSolve/Netgen 6.2.2608, numpy/scipy/matplotlib) is
cited in-text with URLs and intentionally absent from the main bib list.
