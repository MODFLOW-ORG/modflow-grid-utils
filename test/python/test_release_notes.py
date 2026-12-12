"""
Tests the release notes script, scripts/release_notes.py.

Cases:
  - test_repository_notes : the repository's items, known issues, and
                            releases are valid.
  - test_invalid_files    : an unknown section, an empty description, a bad
                            issue number, a known issue without a final
                            period, and a release not named for a version
                            are each reported.
  - test_latex            : special characters are escaped, `code` is set in
                            typewriter type, and quotes pair across code.
  - test_release          : a release moves the items to previous/ with the
                            known issues, and the guide's history and the
                            release description list them.
  - test_version_key      : alpha, beta, and release candidate versions sort
                            before their release.
  - test_prepare          : preparing a release sets the version in
                            meson.build, pixi.toml, and the conda recipe
                            and moves the items;
                            an earlier or released version, including an
                            earlier pre-release, is an error, and
                            versions that differ are reported.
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
    (notes / "known-issues" / "d.toml").write_text('issue = 4\ndescription = "x"\n')
    (notes / "previous" / "1.0.toml").write_text('version = "1.0"\n')
    with pytest.raises(ValueError) as error:
        release_notes.load_notes(notes)
    message = str(error.value)
    assert "a.toml: invalid section 'other'" in message
    assert "b.toml: 'description' must be a nonempty string" in message
    assert "c.toml: 'issue' must be a GitHub issue number" in message
    assert "d.toml: 'description' must end with a period" in message
    assert "1.0.toml: the name must be a version" in message


def test_latex():
    text = 'A 50% "head" in `top_m` & $'
    expected = r"A 50\% ``head'' in \texttt{top\_m} \& \$"
    assert release_notes.to_latex(text) == expected
    text = 'the "`x` value" and "y"'
    expected = r"the ``\texttt{x} value'' and ``y''"
    assert release_notes.to_latex(text) == expected


def test_release(notes):
    (notes / "items" / "a.toml").write_text(
        'section = "fixes"\ndescription = "The \\"well\\" cell, é."\n',
        encoding="utf-8",
    )
    (notes / "known-issues" / "b.toml").write_text(
        'issue = 7\ndescription = "Heads are wrong."\n'
    )
    path = release_notes.release("0.2.0", "2027-01-15", notes)
    assert path == notes / "previous" / "0.2.0.toml"
    assert not list((notes / "items").glob("*.toml"))
    sections, items, issues, releases = release_notes.load_notes(notes)
    assert items == []
    assert release_notes.release_issues(releases["0.2.0"]) == {7: "Heads are wrong."}
    assert issues == {7: "Heads are wrong."}
    assert releases["0.2.0"]["items"][0]["description"] == 'The "well" cell, é.'
    changes, history = release_notes.latex_guide(sections, items, issues, releases)
    assert "Nothing has changed since the last release." in changes
    assert r"\subsection*{Version 0.2.0, 2027-01-15}" in history
    text = release_notes.markdown(sections, releases["0.2.0"]["items"], issues)
    assert '- The "well" cell, é.' in text
    assert "- Heads are wrong ([issue 7](" in text
    assert r"(issue~\href{" in changes
    with pytest.raises(ValueError, match="is not YYYY-MM-DD"):
        release_notes.release("0.3.0", "20270115", notes)
    with pytest.raises(ValueError, match="already released"):
        release_notes.release("0.2.0", "2027-01-15", notes)


def test_version_key():
    versions = ["0.2.0", "0.1.0", "0.1.0rc1", "0.1.0a2", "0.1.0b1", "0.1.0a1"]
    ordered = ["0.1.0a1", "0.1.0a2", "0.1.0b1", "0.1.0rc1", "0.1.0", "0.2.0"]
    assert sorted(versions, key=release_notes.version_key) == ordered
    assert release_notes.is_prerelease("0.1.0a1")
    assert not release_notes.is_prerelease("0.1.0")
    for version in ["0.1.0-alpha", "0.1.0a", "0.1.0rc", "0.1.0a01"]:
        assert not release_notes.VERSION.fullmatch(version)


def test_prepare(notes, tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    (root / "meson.build").write_text(
        "project(\n  'mgu',\n  version: '0.1.0',\n)\n", encoding="utf-8"
    )
    (root / "pixi.toml").write_text(
        '[workspace]\nname = "mgu"\nversion = "0.1.0"\n\n[dependencies]\nnumpy = "*"\n'
        '\n[feature.x]\nversion = "9.9.9"\n',
        encoding="utf-8",
    )
    (root / "recipe").mkdir()
    (root / "recipe" / "recipe.yaml").write_text(
        'context:\n  version: "0.1.0"\n\nrecipe:\n  version: ${{ version }}\n',
        encoding="utf-8",
    )
    (notes / "items" / "a.toml").write_text(
        'section = "fixes"\ndescription = "A fix."\n', encoding="utf-8"
    )
    release_notes.check_versions(root)
    path = release_notes.prepare("0.2.0", "2027-01-15", root, notes)
    assert path == notes / "previous" / "0.2.0.toml"
    assert release_notes.versions(root) == ("0.2.0", "0.2.0", "0.2.0")
    text = (root / "pixi.toml").read_text(encoding="utf-8")
    assert 'numpy = "*"' in text
    assert 'version = "9.9.9"' in text
    with pytest.raises(ValueError, match="already released"):
        release_notes.prepare("0.2.0", "2027-01-15", root, notes)
    with pytest.raises(ValueError, match="is before"):
        release_notes.prepare("0.1.5", "2027-01-15", root, notes)
    with pytest.raises(ValueError, match="is before"):
        release_notes.prepare("0.2.0rc1", "2027-01-15", root, notes)
    # no items: refused before either file is changed
    with pytest.raises(ValueError, match="no release note items"):
        release_notes.prepare("0.3.0", "2027-01-15", root, notes)
    assert release_notes.versions(root) == ("0.2.0", "0.2.0", "0.2.0")
    release_notes.set_version("0.3.0", root)
    (root / "pixi.toml").write_text(
        '[workspace]\nversion = "0.2.0"\n', encoding="utf-8"
    )
    with pytest.raises(
        ValueError, match=r"pixi\.toml's .* is not meson\.build's 0\.3\.0"
    ):
        release_notes.check_versions(root)
    release_notes.set_version("0.3.0", root)
    (root / "recipe" / "recipe.yaml").write_text(
        'context:\n  version: "0.2.0"\n', encoding="utf-8"
    )
    with pytest.raises(ValueError, match=r"recipe\.yaml's .* is not meson\.build's"):
        release_notes.check_versions(root)
