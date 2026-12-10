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
# marks a code block or the references in the LaTeX given to pandoc
PLACEHOLDER = "GUIDEHTMLBLOCK"


def read_values():
    """The macros of values.tex, by name."""
    text = (GUIDE / "values.tex").read_text(encoding="utf-8")
    return dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", text))


def listing(blocks, path, first=None, last=None, numbered=True):
    """A placeholder for the lines of a script, all or first to last, kept
    in blocks to be set as a numbered code block after pandoc."""
    lines = (GUIDE / path).read_text(encoding="utf-8").splitlines()
    start = 1 if first is None else int(first)
    if first is not None:
        lines = lines[start - 1 : int(last)]
    blocks.append((path, start, lines, numbered))
    return f"\n\n{PLACEHOLDER}{len(blocks) - 1:04d}\n\n"


def number(body):
    """Number figures, tables, and appendices as the PDF does, figures and
    tables by appendix within the appendices; return the body with the
    numbers in the captions and headings, and the number of each label."""
    labels, out, pos = {}, [], 0
    appendix, counts, current = None, {"figure": 0, "table": 0}, None
    pattern = re.compile(
        r"\\APPENDIX\{([^}]*)\}\{\}"
        r"|\\begin\{(?:sideways)?(figure|table)\*?\}"
        r"|\\end\{(?:sideways)?(?:figure|table)\*?\}"
        r"|\\caption\{"
        r"|\\label\{([^}]*)\}"
    )
    for m in pattern.finditer(body):
        out.append(body[pos : m.start()])
        pos = m.end()
        text = m.group(0)
        if text.startswith(r"\APPENDIX"):
            appendix = 1 if appendix is None else appendix + 1
            counts = {"figure": 0, "table": 0}
            current = str(appendix)
            out.append(rf"\section{{Appendix {appendix}. {m.group(1)}}}")
        elif text.startswith(r"\begin"):
            kind = m.group(2)
            counts[kind] += 1
            n = counts[kind]
            current = f"{appendix}.{n}" if appendix else str(n)
            out.append(r"\begin{" + kind + "}")
            caption_word = kind.capitalize()
        elif text.startswith(r"\end"):
            out.append(r"\end{" + ("figure" if "figure" in text else "table") + "}")
            current = str(appendix) if appendix else None
        elif text.startswith(r"\caption"):
            out.append(rf"\caption{{{caption_word} {current}. ")
        else:
            # pandoc writes a figure's label as a broken option, so it goes
            if current is not None:
                labels[m.group(3)] = current
    out.append(body[pos:])
    return "".join(out), labels


def expand(tex, values, blocks):
    """The guide's body, with everything pandoc cannot follow expanded."""
    body = tex[tex.index(r"\section*{Abstract}") : tex.index(r"\end{document}")]
    body = re.sub(r"\\bibliographystyle\{[^}]*\}", "", body)
    # the references, which citeproc puts at the end, go where the PDF has them
    body = re.sub(
        r"\\bibliography\{[^}]*\}",
        lambda m: f"\\section*{{References Cited}}\n\n{PLACEHOLDER}REFS\n\n",
        body,
    )
    body = re.sub(r"\\addcontentsline\{[^}]*\}\{[^}]*\}\{[^}]*\}", "", body)
    body = re.sub(r"\\(codelead|centering|small)(?![A-Za-z])", "", body)
    # the release notes the guide inputs, written by release_notes.py
    body = re.sub(
        r"\\input\{([^}]+)\}",
        lambda m: (GUIDE / m.group(1)).read_text(encoding="utf-8"),
        body,
    )
    body = body.replace(r"\begin{appendix}", "").replace(r"\end{appendix}", "")
    body = re.sub(
        r"\\excerpt\{(\w+)\}\{([^}]+)\}",
        lambda m: listing(
            blocks,
            m.group(2),
            values[f"excerpt{m.group(1)}first"],
            values[f"excerpt{m.group(1)}last"],
        ),
        body,
    )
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
        lambda m: listing(
            blocks, m.group(2), numbered="numbers=left" in (m.group(1) or "")
        ),
        body,
    )
    body, labels = number(body)
    unknown = sorted(set(re.findall(r"\\ref\{([^}]*)\}", body)) - set(labels))
    if unknown:
        raise ValueError(f"no number for the labels {', '.join(unknown)}")
    body = re.sub(r"\\ref\{([^}]*)\}", lambda m: labels[m.group(1)], body)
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


def code_blocks(rst, blocks):
    """The rst with each placeholder set as a code block, numbered as in the
    script, and the references moved to their placeholder."""
    refs = rst.index(".. container:: references")
    rst, references = rst[:refs], rst[refs:]
    rst = re.sub(rf"^{PLACEHOLDER}REFS$", lambda m: references, rst, flags=re.M)

    def block(m):
        path, start, lines, numbered = blocks[int(m.group(2))]
        indent = m.group(1)
        language = "python" if path.endswith(".py") else "none"
        head = [f".. code-block:: {language}"]
        if numbered:
            head += ["   :linenos:", f"   :lineno-start: {start}"]
        head.append("")
        body = ["   " + line if line else "" for line in lines]
        return "\n".join(indent + line if line else "" for line in head + body)

    rst = re.sub(rf"^( *){PLACEHOLDER}(\d{{4}})$", block, rst, flags=re.M)
    if PLACEHOLDER in rst:
        raise ValueError("a placeholder was not replaced")
    return rst


def main():
    values = read_values()
    blocks = []
    tex = expand(TEX.read_text(encoding="utf-8"), values, blocks)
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
            # the sections under the page's title
            "--shift-heading-level-by=1",
            "--fail-if-warnings",
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    rst = rst.replace(".. figure:: ", ".. figure:: Figures/")
    rst = code_blocks(rst, blocks)
    title = "User Guide\n==========\n\n"
    (HTML / "guide.rst").write_text(title + rst, encoding="utf-8")
    print(f"wrote {(HTML / 'guide.rst').relative_to(REPOSITORY)}")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as e:
        sys.exit(e.stderr)
    except ValueError as e:
        sys.exit(str(e))
