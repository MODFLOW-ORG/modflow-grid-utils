"""Write the command-line and C API reference pages from the program and header.

The command-line page is the help of `mgu` and each of its commands, and the
C API page is the declarations and comments of src/mgu.h, so neither can
drift from the code.
"""

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HEADER = ROOT / "src" / "mgu.h"
PROGRAM = ROOT / "bin" / ("mgu.exe" if sys.platform == "win32" else "mgu")
COMMAND = re.compile(r"^  ([a-z][a-z-]*)  ", re.M)
# a typedef, a macro, or a function
TYPEDEF = re.compile(r"typedef struct \w+ (\w+);")
MACRO = re.compile(r"#define (MGU_\w+)(?: (.+))?")
FUNCTION = re.compile(r"(.*\bmgu_\w+\(.*\));", re.S)
# a group of declarations, /* == title == */ in the header
GROUP = re.compile(r"== (.+) ==")
USAGE = """\
How the API works
-----------------

- Meshes, geometry, grids, layers, and the other results are opaque handles:
  a function creates one, others read or change it, and its ``*_free``
  function frees it.
- Each function that can fail returns a status, ``MGU_OK`` on success; after
  another status, :c:func:`mgu_last_error` gives the reason, and
  :c:func:`mgu_warning_count` and :c:func:`mgu_warning` give the input a call
  left out.
- Arrays are read in two steps: a ``*_count`` or ``*_counts`` function gives
  their sizes, and the caller passes arrays of those sizes to be filled.
- Indices passed to and returned by the functions are from 0, and points
  are x and y of each in turn.

Examples
--------

A C program that builds a grid of rows and columns, prints each cell's center,
and frees it, and the same in Fortran with ``iso_c_binding``; both are built and
run by the tests.

.. literalinclude:: ../../../examples/grid.c
   :language: c

.. literalinclude:: ../../../examples/grid.f90
   :language: fortran
"""


def heading(text, underline):
    """A reStructuredText heading."""
    return f"{text}\n{underline * len(text)}\n"


def literal(text):
    """A literal block of text."""
    lines = [f"   {line}" if line else "" for line in text.rstrip().splitlines()]
    return "::\n\n" + "\n".join(lines) + "\n"


def run(*args):
    """The help that mgu prints."""
    if not PROGRAM.exists():
        raise FileNotFoundError(f"{PROGRAM} is missing; run `pixi run build` first")
    result = subprocess.run(
        [PROGRAM, *args], capture_output=True, text=True, check=True
    )
    return result.stdout


def cli_page():
    """The command-line reference: the help of mgu and of each command."""
    usage = run("--help")
    parts = [
        heading("Command-line reference", "="),
        "The ``mgu`` program and its commands, as ``mgu --help`` and "
        "``mgu <command> -h`` print them.\n",
        literal(usage),
    ]
    commands = COMMAND.findall(usage.split("Commands:")[1].split("Options:")[0])
    for command in commands:
        parts += [heading(command, "-"), literal(run(command, "-h"))]
    return "\n".join(parts)


def comment_text(comment):
    """A header comment as one paragraph of reStructuredText, with links to
    the functions it names."""
    lines = [line.strip().lstrip("*").strip() for line in comment.splitlines()]
    text = " ".join(line for line in lines if line)
    text = re.sub(r"([\\*`|])", r"\\\1", text)
    return re.sub(r"\b(mgu_\w+)\(\)", r":c:func:`\1`", text)


def sentence(text):
    """Text as a sentence, capitalized and ending in a period."""
    text = text[:1].upper() + text[1:]
    return text if text.endswith(".") else text + "."


def declarations(text):
    """Each comment, macro, and declaration of a header, in order; a comment
    after a blank line is a "section"."""
    token = re.compile(r"/\*(.*?)\*/|(#[^\n]*)|([^#/;{}]+?;)|[{}]|\S", re.S)
    end = 0
    for match in token.finditer(text):
        comment, directive, declaration = match.groups()
        blank = "\n\n" in text[end : match.start()]
        end = match.end()
        if comment is not None:
            yield "section" if blank else "comment", comment_text(comment)
        elif directive:
            yield "directive", directive.strip()
        elif declaration:
            yield "declaration", " ".join(declaration.split())


def c_api_page():
    """The C API reference: each declaration in mgu.h with its comment."""
    items = list(declarations(HEADER.read_text(encoding="utf-8")))
    parts = [
        heading("C API reference", "="),
        "The functions, types, and constants that ``mgu.h`` declares, with "
        "the header's comment on each.\n",
        items[0][1] + "\n",
        ".. contents::\n   :local:\n   :depth: 1\n",
        USAGE,
    ]
    # the comment before a run of macros describes those without their own
    comment, group = "", ""
    for kind, text in items[1:]:
        if kind == "section" and (match := GROUP.fullmatch(text)):
            parts.append(heading(match.group(1), "-"))
            comment, group = "", ""
            continue
        if kind in ("comment", "section"):
            comment = text
            if kind == "section":
                group = ""
            continue
        directive, description = None, sentence(comment) if comment else ""
        if not text.startswith("#define"):
            group = ""
        if kind == "directive" and (match := MACRO.fullmatch(text)):
            name, value = match.groups()
            # a macro without a value is the include guard
            if value is not None:
                group = group or description
                directive = f"c:macro:: {name}"
                description = f"{description or group} Value ``{value}``.".strip()
        elif match := TYPEDEF.fullmatch(text):
            directive = f"c:type:: {match.group(1)}"
        elif match := FUNCTION.fullmatch(text):
            directive = f"c:function:: {match.group(1)}"
        if directive:
            parts.append(f".. {directive}\n\n   {description}\n")
        comment = ""
    return "\n".join(parts)


def write(directory):
    """Write cli.rst and c_api.rst in directory."""
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "cli.rst").write_text(cli_page(), encoding="utf-8")
    (directory / "c_api.rst").write_text(c_api_page(), encoding="utf-8")
