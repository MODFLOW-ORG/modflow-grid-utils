"""
Convert the user guide's LaTeX to reStructuredText for its web pages.

Expands what pandoc cannot (the values and excerpts make_figures.py writes,
the script listings, figure, table, and appendix numbers, and the
usgsreport appendices), then runs pandoc with the guide's bibliography.
Run `pixi run -e doc build-guide` first, for values.tex and the figures.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
GUIDE = REPOSITORY / "doc" / "UserGuide"
HTML = REPOSITORY / "doc" / "html"
TEX = GUIDE / "modflow-grid-utils.tex"


def read_values():
    """The macros of values.tex, by name."""
    text = (GUIDE / "values.tex").read_text(encoding="utf-8")
    return dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", text))


def verbatim(path, first=None, last=None):
    """A verbatim block of the lines of a script, all or first to last."""
    lines = (GUIDE / path).read_text(encoding="utf-8").splitlines()
    if first is not None:
        lines = lines[int(first) - 1 : int(last)]
    return "\\begin{verbatim}\n" + "\n".join(lines) + "\n\\end{verbatim}"


def numbers(body):
    """The number of each figure, table, and appendix label, in order."""
    found, counts = {}, {"fig": 0, "tab": 0}
    for env, block in re.findall(
        r"\\begin\{(figure|table)\}(.*?)\\end\{\1\}", body, re.S
    ):
        kind = "fig" if env == "figure" else "tab"
        counts[kind] += 1
        for label in re.findall(r"\\label\{([^}]*)\}", block):
            found[label] = str(counts[kind])
    appendices = re.findall(r"\\APPENDIX\{[^}]*\}\{\}\s*\\label\{([^}]*)\}", body)
    for i, label in enumerate(appendices):
        found[label] = str(i + 1)
    return found


def expand(tex, values):
    """The guide's body, with everything pandoc cannot follow expanded."""
    body = tex[tex.index(r"\section*{Abstract}") : tex.index(r"\end{document}")]
    body = re.sub(r"\\bibliographystyle\{[^}]*\}|\\bibliography\{[^}]*\}", "", body)
    body = re.sub(
        r"\\(codelead|centering|small|addcontentsline\{[^}]*\}\{[^}]*\})", "", body
    )
    # the release notes the guide inputs, written by release_notes.py
    body = re.sub(
        r"\\input\{([^}]+)\}",
        lambda m: (GUIDE / m.group(1)).read_text(encoding="utf-8"),
        body,
    )
    body = body.replace(r"\begin{appendix}", "").replace(r"\end{appendix}", "")

    def excerpt(m):
        name = m.group(1)
        first, last = values[f"excerpt{name}first"], values[f"excerpt{name}last"]
        return verbatim(m.group(2), first, last)

    body = re.sub(r"\\excerpt\{(\w+)\}\{([^}]+)\}", excerpt, body)
    body = re.sub(
        r"\\excerptlines\{(\w+)\}",
        lambda m: (
            f"lines {values[f'excerpt{m.group(1)}first']}--"
            f"{values[f'excerpt{m.group(1)}last']}"
        ),
        body,
    )
    body = re.sub(
        r"\\VerbatimInput(\[[^\]]*\])?\{([^}]+)\}",
        lambda m: verbatim(m.group(2)),
        body,
    )
    labels = numbers(body)
    count = iter(range(1, 100))
    body = re.sub(
        r"\\APPENDIX\{([^}]*)\}\{\}",
        lambda m: rf"\section{{Appendix {next(count)}. {m.group(1)}}}",
        body,
    )
    # captions numbered as in the PDF
    for kind, word in (("figure", "Figure"), ("table", "Table")):
        count = iter(range(1, 1000))
        body = re.sub(
            rf"(\\begin\{{{kind}\}}.*?\\caption\{{)",
            lambda m, w=word: f"{m.group(1)}{w} {next(count)}. ",
            body,
            flags=re.S,
        )
    body = re.sub(
        r"\\ref\{([^}]*)\}", lambda m: labels.get(m.group(1), m.group(1)), body
    )
    # numbered above, and pandoc writes a figure's label as a broken option
    body = re.sub(r"\\label\{[^}]*\}", "", body)
    body = re.sub(
        r"\\includegraphics(\[[^\]]*\])?\{([^}.]+)\.pdf\}",
        r"\\includegraphics{\2.png}",
        body,
    )
    # the values, longest name first so that none is cut by a shorter one
    for name in sorted(values, key=len, reverse=True):
        body = re.sub(
            rf"\\{name}(?![A-Za-z])(\\ )?",
            lambda m, v=values[name]: v + (" " if m.group(1) else ""),
            body,
        )
    return "\\documentclass{article}\n\\begin{document}\n" + body + "\\end{document}\n"


def main():
    values = read_values()
    tex = expand(TEX.read_text(encoding="utf-8"), values)
    work = HTML / "_build_guide"
    work.mkdir(parents=True, exist_ok=True)
    (work / "guide.tex").write_text(tex, encoding="utf-8")
    figures = HTML / "Figures"
    figures.mkdir(exist_ok=True)
    for png in (GUIDE / "Figures").glob("*.png"):
        shutil.copy(png, figures)
    rst = subprocess.run(
        [
            "pandoc",
            str(work / "guide.tex"),
            "--from=latex",
            "--to=rst",
            "--citeproc",
            f"--bibliography={GUIDE / 'modflow-grid-utils.bib'}",
            "--resource-path=Figures",
            "--wrap=none",
            "--fail-if-warnings",
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    rst = rst.replace(".. figure:: ", ".. figure:: Figures/")
    title = "User Guide\n==========\n\n"
    (HTML / "guide.rst").write_text(title + rst, encoding="utf-8")
    print(f"wrote {(HTML / 'guide.rst').relative_to(REPOSITORY)}")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as e:
        sys.exit(e.stderr)
