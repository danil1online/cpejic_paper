# Paper 1 (sub-step 1.1.4) — CPEJIC: bilingual article + bibliography

## Files

| File | Role |
|---|---|
| `paper_en.md` | **Primary** English IMRAD article (Markdown). |
| `paper_ru.md` | **Primary** Russian IMRAD article (Markdown), identical in substance. |
| `main_en.tex` | LaTeX mirror of the English article (`article` class, T1/utf8). |
| `main_ru.tex` | LaTeX mirror of the Russian article (`babel` russian + T2A fontenc). |
| `refs.bib` | Journal-only main bibliography, entries [1]–[13]; all verified against publisher PDFs (M4d). |
| `references_pending.md` | RESOLVED log: the 8 formerly blocked sources and their verification provenance. |
| `main_en.pdf` / `main_ru.pdf` | Compiled PDFs of the two mirrors (git-tracked, M4d). |

Both LaTeX mirrors embed the bibliography as a `thebibliography` environment
(numbered [1]–[13], matching the Markdown reference lists exactly) and include
the figures via `\includegraphics{../results/figs/...}`.

## Reading

Markdown is the canonical text; read `paper_en.md` / `paper_ru.md` directly.
All numbers in the papers are traceable to `results/manifest.json` (single
source of truth) and its strict-JSON sidecars (`results/m3c_validation.json`,
`results/series_e.json`); no experiment was re-run for the paper text.

## Building (verified)

LaTeX compilation is **verified** (M4d): both mirrors compile with 0 errors
on the system TeX Live (`pdflatex` + `bibtex` available; T2A Cyrillic support
via `texlive-lang-cyrillic`). Markdown remains the canonical text; the PDFs
are git-tracked artifacts. To recompile:

```bash
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main_en.tex && pdflatex -interaction=nonstopmode -halt-on-error main_en.tex
pdflatex -interaction=nonstopmode -halt-on-error main_ru.tex && pdflatex -interaction=nonstopmode -halt-on-error main_ru.tex
```

No `bibtex` pass is needed: both mirrors embed their bibliography as a
`thebibliography` environment (see above). Note for `main_ru.tex`: T2A
Cyrillic font support (`texlive-lang-cyrillic`) is required; `main_en.tex`
uses `\usepackage[T1,T2A]{fontenc}` for the Russian reference titles [12]/[13]
and the abbreviation ЭДжИ.

## Bibliography status (resolved, M4d)

All 13 entries are verified against the uploaded publisher PDFs ([13] via
cross-citation in the companion PDF); no `% TODO` markers remain in
`refs.bib`. Entry [4] was re-attributed to König/Carbon/Nienhaus/Grasso
(Energies 14(20):6706) after a mis-attribution was discovered; entry [12] is
Sakhavova et al., 2013 no. 5. Full provenance log: `references_pending.md`.
The only remaining open item is the full author list of [11] (initials N. I.
corroborated indirectly). Software (ngspice-39, PySpice 1.5, NGSolve/Netgen
6.2.2608, numpy/scipy/matplotlib) is cited in-text with URLs and
intentionally absent from the main bib list.
