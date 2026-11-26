#!/usr/bin/env python3
"""M4 verification (sub-step 1.1.4, CPEJIC Paper 1).

Validates the bilingual paper deliverables and the GitHub-ready repository
state; writes results/m4_paper_repo.json (strict JSON, allow_nan=False) and
returns a compact payload consumed by scripts/make_manifest.py (manifest key
"M4"). No experiments are re-run: all numeric references are read from
results/manifest.json and its strict-JSON sidecars.

Checks (boolean flags):
  p1_papers      paper_en.md / paper_ru.md exist, >= 3000 words each, contain
                 the six IMRAD section headings (EN and RU) and reference all
                 six figure filenames in both papers.
  p2_numbers     key numbers present in both papers: 97.37, 4.643, 1568,
                 0.283, 63.66, 1.1402 (RU comma decimals accepted).
  p3_bib         refs.bib has >= 13 @article entries, zero "% TODO" markers,
                  and contains the M4d-verified author strings (Baranski,
                  Tang, Sakhavova, Carbon); references_pending.md (RESOLVED
                  log) lists >= 8 URLs.
  p4_repo        LICENSE/README/CITATION.cff authorship, fully pinned
                  requirements.txt, executable reproduce.sh, ci.yml present.
  p5_consistency dev_s003 / gamma_pr / f_boundary rounded strings extracted
                  from the manifest/sidecars appear in both papers (anti-
                  tampering).
  p6_latex       paper/main_en.pdf and paper/main_ru.pdf exist, are > 20000 B
                  and start with the %PDF magic bytes.

Exit code: 0 iff all checks pass.
"""
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

PAPER_EN = ROOT / "paper" / "paper_en.md"
PAPER_RU = ROOT / "paper" / "paper_ru.md"
REFS_BIB = ROOT / "paper" / "refs.bib"
REFS_PENDING = ROOT / "paper" / "references_pending.md"

FIGURES = [
    "fig_psi_i_loop.png",
    "fig_R_t_schemes.png",
    "fig_gamma_pr_vs_drift.png",
    "fig_NR_pole.png",
    "fig_mini_scaling.png",
    "fig_skin_ratio.png",
]

EN_SECTIONS = ["Introduction", "Theory", "Methods",
               "Results", "Discussion", "Conclusion"]
RU_SECTIONS = ["Введение", "Теория", "Методы",
               "Результаты", "Обсуждение", "Заключение"]

KEY_NUMBERS = ["97.37", "4.643", "1568", "0.283", "63.66", "1.1402"]
MIN_WORDS = 3000


def _read(path):
    if path.is_file():
        return path.read_text(encoding="utf-8")
    return ""


def _headings(text):
    return [ln.strip() for ln in text.splitlines()
            if re.match(r"^#{1,4}\s", ln)]


def _has_sections(text, names):
    heads = "\n".join(_headings(text)).lower()
    return {n: (n.lower() in heads) for n in names}


def _number_in(text, num):
    """Substring search accepting RU comma decimals."""
    return (num in text) or (num in text.replace(",", "."))


def p1_papers():
    ok = True
    details = {}
    for label, path, sections in (("en", PAPER_EN, EN_SECTIONS),
                                  ("ru", PAPER_RU, RU_SECTIONS)):
        text = _read(path)
        if not path.is_file():
            details[label] = {"exists": False}
            ok = False
            continue
        words = len(text.split())
        secs = _has_sections(text, sections)
        figs = {f: (f in text) for f in FIGURES}
        details[label] = {"exists": True, "words": words,
                          "sections": secs, "figures": figs}
        ok = ok and words >= MIN_WORDS and all(secs.values()) \
            and all(figs.values())
    return bool(ok), details


def p2_numbers():
    ok = True
    details = {}
    for label, path in (("en", PAPER_EN), ("ru", PAPER_RU)):
        text = _read(path)
        present = {n: _number_in(text, n) for n in KEY_NUMBERS}
        details[label] = present
        ok = ok and all(present.values())
    return bool(ok), details


def p3_bib():
    bib = _read(REFS_BIB)
    entries = re.findall(r"@\w+\s*\{", bib)
    n_entries = len(entries)
    all_article = (n_entries > 0
                    and all(e.startswith("@article") for e in entries))
    todo_idx = set()
    entry_no = 0
    for chunk in re.split(r"(?=@\w+\s*\{)", bib):
        if not chunk.lstrip().startswith("@"):
            continue  # header comment block, not an entry
        entry_no += 1
        if "TODO" in chunk:
            todo_idx.add(entry_no)
    pending = _read(REFS_PENDING)
    n_urls = len(re.findall(r"https?://", pending))
    verified_strings = ["Baranski", "Tang", "Sakhavova", "Carbon"]
    strings_present = {s: (s in bib) for s in verified_strings}
    ok = (n_entries >= 13 and all_article
          and todo_idx == set() and n_urls >= 8
          and all(strings_present.values()))
    details = {"entries": n_entries, "all_journal_articles": all_article,
               "todo_entries": sorted(todo_idx), "pending_urls": n_urls,
               "verified_strings": strings_present}
    return bool(ok), details


def p4_repo():
    authors = ("Konstantin Shirokov", "Danil Shaykhutdinov")
    lic = _read(ROOT / "LICENSE")
    readme = _read(ROOT / "README.md")
    cff = _read(ROOT / "CITATION.cff")
    req_path = ROOT / "requirements.txt"
    req_lines = [ln.strip() for ln in _read(req_path).splitlines()
                 if ln.strip() and not ln.strip().startswith("#")]
    pinned = (len(req_lines) > 0 and all(
        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*==\S+", ln)
        for ln in req_lines))
    repro = ROOT / "reproduce.sh"
    ci = ROOT / ".github" / "workflows" / "ci.yml"
    details = {
        "license_authors": {a: (a in lic) for a in authors},
        "readme_authors": {a: (a in readme) for a in authors},
        "readme_mit": ("MIT" in readme),
        "requirements_pinned": {"lines": len(req_lines), "all_pinned": bool(pinned)},
        "reproduce_executable": bool(repro.is_file() and os.access(repro, os.X_OK)),
        "ci_present": ci.is_file(),
        "citation_authors": {a: (a.split()[0] in cff and a.split()[1] in cff)
                             for a in authors},
    }
    ok = (all(details["license_authors"].values())
          and all(details["readme_authors"].values())
          and details["readme_mit"]
          and details["requirements_pinned"]["all_pinned"]
          and details["reproduce_executable"]
          and details["ci_present"]
          and all(details["citation_authors"].values()))
    return bool(ok), details


def p5_consistency():
    manifest = json.loads(_read(ROOT / "results" / "manifest.json"))
    dev_s003 = manifest["M3b"]["series_c"]["scales"][-1]["dev_pct"]
    gamma_pr = manifest["M3b"]["series_d"]["gamma_pr"]
    sidecar_e = _read(ROOT / "results"
                      / manifest["M3b"]["series_e"]["sidecar"])
    f_boundary = json.loads(sidecar_e)["f_boundary_hz"]
    expected = {
        "dev_s003": f"{dev_s003:.3f}",
        "gamma_pr": f"{gamma_pr:.3f}",
        "f_boundary": f"{f_boundary:.0f}",
    }
    ok = True
    per_paper = {}
    for label, path in (("en", PAPER_EN), ("ru", PAPER_RU)):
        text = _read(path)
        present = {k: _number_in(text, v) for k, v in expected.items()}
        per_paper[label] = present
        ok = ok and all(present.values())
    details = {"values": {"dev_s003": dev_s003, "gamma_pr": gamma_pr,
                          "f_boundary_hz": f_boundary},
               "expected_strings": expected,
               "papers": per_paper}
    return bool(ok), details


def p6_latex():
    ok = True
    details = {}
    for label, name in (("en", "main_en.pdf"), ("ru", "main_ru.pdf")):
        path = ROOT / "paper" / name
        size_b = 0
        magic_ok = False
        if path.is_file():
            with open(path, "rb") as f:
                head = f.read(8)
            size_b = path.stat().st_size
            magic_ok = head.startswith(b"%PDF")
        details[label] = {"exists": path.is_file(), "size_b": size_b,
                          "pdf_magic": magic_ok}
        ok = ok and path.is_file() and size_b > 20000 and magic_ok
    return bool(ok), details


def run_all():
    checks = {}
    details = {}
    for name, fn in (("p1_papers", p1_papers), ("p2_numbers", p2_numbers),
                     ("p3_bib", p3_bib), ("p4_repo", p4_repo),
                     ("p5_consistency", p5_consistency),
                     ("p6_latex", p6_latex)):
        ok, det = fn()
        checks[name] = bool(ok)
        details[name] = det
    all_pass = all(checks.values())
    bibliography_verified = (
        details["p3_bib"]["todo_entries"] == []
        and all(details["p3_bib"]["verified_strings"].values()))
    payload = {
        "all_pass": all_pass,
        "checks": checks,
        "bibliography_verified": bool(bibliography_verified),
        "word_counts": {"en": details["p1_papers"].get("en", {}).get("words", 0),
                        "ru": details["p1_papers"].get("ru", {}).get("words", 0)},
        "details": details,
    }
    out = ROOT / "results" / "m4_paper_repo.json"
    with open(out, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2, sort_keys=True,
                  allow_nan=False)
        f.write("\n")
    return payload


def main():
    payload = run_all()
    print(json.dumps({"all_pass": payload["all_pass"], "checks": payload["checks"],
                      "word_counts": payload["word_counts"]},
                     ensure_ascii=False, indent=2))
    return 0 if payload["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
