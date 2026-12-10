"""
Tests the release notes script, scripts/release_notes.py.

Cases:
  - test_repository_notes : the repository's items, known issues, and
                            releases are valid.
  - test_invalid_files    : an unknown section, an empty description, and a
                            bad issue number are each reported.
  - test_latex            : special characters are escaped and `code` is set
                            in typewriter type.
  - test_release          : a release moves the items to previous/, and the
                            guide's history and the release description
                            list them.
"""

import importlib.util
import shutil
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "release_notes.py"
spec = importlib.util.spec_from_file_location("release_notes", SCRIPT)
release_notes = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release_notes)


@pytest.fixture
def notes(tmp_path):
    root = tmp_path / "release-notes"
    for name in ("items", "known-issues", "previous"):
        (root / name).mkdir(parents=True)
    shutil.copy(release_notes.NOTES / "schema.toml", root)
    return root


def test_repository_notes():
    release_notes.load_notes()


def test_invalid_files(notes):
    (notes / "items" / "a.toml").write_text('section = "other"\ndescription = "x"\n')
    (notes / "items" / "b.toml").write_text('section = "fixes"\ndescription = " "\n')
    (notes / "known-issues" / "c.toml").write_text('issue = true\ndescription = "x"\n')
    with pytest.raises(ValueError) as error:
        release_notes.load_notes(notes)
    message = str(error.value)
    assert "a.toml: invalid section 'other'" in message
    assert "b.toml: 'description' must be a nonempty string" in message
    assert "c.toml: 'issue' must be a GitHub issue number" in message


def test_latex():
    text = 'A 50% "head" in `top_m` & $'
    expected = r"A 50\% ``head'' in \texttt{top\_m} \& \$"
    assert release_notes.to_latex(text) == expected


def test_release(notes):
    (notes / "items" / "a.toml").write_text(
        'section = "fixes"\ndescription = "The \\"well\\" cell, é."\n',
        encoding="utf-8",
    )
    path = release_notes.release("0.2.0", "2027-01-15", notes)
    assert path == notes / "previous" / "0.2.0.toml"
    assert not list((notes / "items").glob("*.toml"))
    sections, items, issues, releases = release_notes.load_notes(notes)
    assert items == []
    assert releases["0.2.0"]["items"][0]["description"] == 'The "well" cell, é.'
    changes, history = release_notes.latex_guide(sections, items, issues, releases)
    assert "Nothing has changed since the last release." in changes
    assert r"\subsection*{Version 0.2.0, 2027-01-15}" in history
    text = release_notes.markdown(sections, releases["0.2.0"]["items"], issues)
    assert '- The "well" cell, é.' in text
    with pytest.raises(ValueError, match="already released"):
        release_notes.release("0.2.0", "2027-01-15", notes)
