"""
Check the release note items and write the release notes from them.

The items in doc/release-notes/items/ are the changes since the last
release, the known issues in doc/release-notes/known-issues/ are open
defects, and doc/release-notes/previous/ holds the items of each release.
The user guide's Changes in This Version section and History appendix, and
the release description, are written from these files. The version is set
in meson.build and copied in pixi.toml and recipe/recipe.yaml,
MAJOR.MINOR.PATCH with an optional aN, bN, or rcN; prepare sets all three
and makes the release.
"""

import argparse
import datetime
import json
import re
import sys
import tomllib
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
NOTES = REPOSITORY / "doc" / "release-notes"
GUIDE = REPOSITORY / "doc" / "UserGuide"
# MAJOR.MINOR.PATCH, with an alpha, beta, or release candidate number
VERSION = re.compile(r"(\d+)\.(\d+)\.(\d+)(?:(a|b|rc)(0|[1-9]\d*))?")
PRERELEASE_ORDER = {"a": 0, "b": 1, "rc": 2, None: 3}
DATE = re.compile(r"\d{4}-\d\d-\d\d")
ISSUES_URL = "https://github.com/MODFLOW-ORG/modflow-grid-utils/issues"

# characters that are special in LaTeX, in text and in `code`
LATEX_ESCAPES = {
    "\\": r"\textbackslash{}",
    "{": r"\{",
    "}": r"\}",
    "~": r"\textasciitilde{}",
    "^": r"\textasciicircum{}",
    "&": r"\&",
    "%": r"\%",
    "#": r"\#",
    "_": r"\_",
    "$": r"\$",
}


def load_toml(path, errors):
    """Return the table in a TOML file, or None after adding its error."""
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except tomllib.TOMLDecodeError as e:
        errors.append(f"{path.name}: invalid TOML: {e}")
        return None


def check_item(name, item, sections, errors):
    """Add an error for each key of an item that is missing or invalid."""
    if not isinstance(item, dict):
        errors.append(f"{name}: must be a table")
        return
    unknown = sorted(set(item) - {"section", "description"})
    if unknown:
        errors.append(f"{name}: unknown keys {', '.join(unknown)}")
    if item.get("section") not in sections:
        errors.append(f"{name}: invalid section {item.get('section')!r}")
    description = item.get("description")
    if not isinstance(description, str) or not description.strip():
        errors.append(f"{name}: 'description' must be a nonempty string")


def load_notes(notes=NOTES):
    """Return the sections, items, known issues, and releases; raise ValueError
    listing every invalid file."""
    schema = tomllib.loads((notes / "schema.toml").read_text(encoding="utf-8"))
    sections = schema["sections"]
    errors, items, issues, releases = [], [], {}, {}
    for path in sorted((notes / "items").glob("*.toml")):
        item = load_toml(path, errors)
        if item is not None:
            check_item(path.name, item, sections, errors)
            items.append(item)
    for path in sorted((notes / "known-issues").glob("*.toml")):
        entry = load_toml(path, errors)
        if entry is None:
            continue
        unknown = sorted(set(entry) - {"issue", "description"})
        if unknown:
            errors.append(f"{path.name}: unknown keys {', '.join(unknown)}")
        number, description = entry.get("issue"), entry.get("description")
        # bool is an int in Python, but not an issue number
        if not isinstance(number, int) or isinstance(number, bool) or number < 1:
            errors.append(f"{path.name}: 'issue' must be a GitHub issue number")
        elif number in issues:
            errors.append(f"{path.name}: issue {number} is listed twice")
        elif not isinstance(description, str) or not description.strip():
            errors.append(f"{path.name}: 'description' must be a nonempty string")
        elif not description.strip().endswith("."):
            errors.append(f"{path.name}: 'description' must end with a period")
        else:
            issues[number] = description
    for path in sorted((notes / "previous").glob("*.toml")):
        release = load_toml(path, errors)
        if release is None:
            continue
        if not VERSION.fullmatch(path.stem):
            errors.append(
                f"{path.name}: the name must be a version, MAJOR.MINOR.PATCH[aN|bN|rcN]"
            )
            continue
        if release.get("version") != path.stem:
            errors.append(f"{path.name}: 'version' must be {path.stem!r}")
        if not is_date(release.get("date")):
            errors.append(f"{path.name}: 'date' must be a date as YYYY-MM-DD")
        for key in ("items", "known-issues"):
            if not isinstance(release.get(key, []), list):
                errors.append(f"{path.name}: '{key}' must be an array of tables")
                release[key] = []
        for i, item in enumerate(release.get("items", [])):
            check_item(f"{path.name} item {i + 1}", item, sections, errors)
        for i, issue in enumerate(release.get("known-issues", [])):
            if (
                not isinstance(issue, dict)
                or type(issue.get("issue")) is not int
                or not isinstance(issue.get("description"), str)
            ):
                errors.append(f"{path.name} known issue {i + 1}: invalid")
        releases[path.stem] = release
    if errors:
        raise ValueError("invalid release notes:\n" + "\n".join(errors))
    return sections, items, issues, releases


def is_date(text):
    """Whether text is a date as YYYY-MM-DD."""
    if not isinstance(text, str) or not DATE.fullmatch(text):
        return False
    try:
        datetime.date.fromisoformat(text)
    except ValueError:
        return False
    return True


def toml_string(text):
    """A TOML basic string of text; JSON leaves DEL, which TOML forbids."""
    return json.dumps(text.strip(), ensure_ascii=False).replace("\x7f", "\\u007f")


def version_key(version):
    """Sort key of a version; a pre-release sorts before its release."""
    major, minor, patch, stage, number = VERSION.fullmatch(version).groups()
    return (
        int(major),
        int(minor),
        int(patch),
        PRERELEASE_ORDER[stage],
        int(number or 0),
    )


def is_prerelease(version):
    """Whether a version is an alpha, beta, or release candidate."""
    return VERSION.fullmatch(version).group(4) is not None


def to_latex(text):
    """Escape special characters and set `code` in typewriter type."""
    out, quote_open = [], False
    for part in re.split(r"(`[^`]*`)", text.strip()):
        is_code = len(part) > 1 and part.startswith("`") and part.endswith("`")
        if is_code:
            part = "".join(LATEX_ESCAPES.get(c, c) for c in part[1:-1])
            out.append(r"\texttt{" + part + "}")
            continue
        # straight double quotes as opening and closing quotes, paired
        # across code
        for c in part:
            if c == '"':
                out.append("''" if quote_open else "``")
                quote_open = not quote_open
            else:
                out.append(LATEX_ESCAPES.get(c, c))
    return "".join(out)


def latex_changes(sections, items, heading):
    """Lines of LaTeX listing items under a heading for each section."""
    lines = []
    for section, title in sections.items():
        chosen = [it for it in items if it["section"] == section]
        if chosen:
            lines += [heading(to_latex(title)), r"\begin{itemize}"]
            lines += [r"  \item " + to_latex(it["description"]) for it in chosen]
            lines.append(r"\end{itemize}")
    return lines


def latex_issues(issues):
    """Lines of LaTeX listing the known issues by number."""
    lines = []
    for number in sorted(issues):
        text = to_latex(issues[number]).removesuffix(".")
        url = f"{ISSUES_URL}/{number}"
        lines.append(rf"  \item {text} (issue~\href{{{url}}}{{{number}}}).")
    return lines


def latex_guide(sections, items, issues, releases):
    """The guide's Changes in This Version section and History appendix."""
    head = "% written by scripts/release_notes.py; do not edit"
    changes = [head]
    if items:
        changes += latex_changes(sections, items, lambda t: rf"\subsection*{{{t}}}")
    else:
        changes.append("Nothing has changed since the last release.")
    changes.append(r"\subsection*{Known Issues}")
    if issues:
        changes += [
            "The problems known in this version, each with the number of the "
            "GitHub issue that follows it until it is fixed:",
            r"\begin{itemize}",
            *latex_issues(issues),
            r"\end{itemize}",
        ]
    else:
        changes.append("No defects are known in this version.")
    history = [head]
    if releases:
        history.append("The changes in each earlier version, newest first.")
    else:
        history.append("No earlier version has been released.")
    for version in sorted(releases, key=version_key, reverse=True):
        release = releases[version]
        history.append(rf"\subsection*{{Version {version}, {release['date']}}}")
        history += latex_changes(
            sections, release.get("items", []), lambda t: rf"\textit{{{t}}}"
        )
    return "\n".join(changes) + "\n", "\n".join(history) + "\n"


def release_issues(release):
    """The known issues saved with a release, by number."""
    return {i["issue"]: i["description"] for i in release.get("known-issues", [])}


def markdown(sections, items, issues):
    """The release description: the changes and the known issues."""
    lines = []
    for section, title in sections.items():
        chosen = [it for it in items if it["section"] == section]
        if chosen:
            lines += [f"### {title}", ""]
            lines += [f"- {it['description'].strip()}" for it in chosen]
            lines.append("")
    lines += ["### Known Issues", ""]
    if issues:
        for number in sorted(issues):
            text = issues[number].strip().removesuffix(".")
            lines.append(f"- {text} ([issue {number}]({ISSUES_URL}/{number})).")
    else:
        lines.append("No defects are known in this version.")
    return "\n".join(lines) + "\n"


# the version in project() in meson.build, in [workspace] in pixi.toml, and
# in context: in recipe/recipe.yaml
MESON_VERSION = re.compile(r"(project\([^)]*?\bversion:\s*')([^']+)(')")
PIXI_VERSION = re.compile(
    r'(^\[workspace\]\n(?:(?!\[)[^\n]*\n)*?version = ")([^"]+)(")', re.MULTILINE
)
RECIPE_VERSION = re.compile(
    r'(^context:\n(?:  [^\n]*\n)*?  version: ")([^"]+)(")', re.M
)
# the files that set the version, meson.build first
VERSION_FILES = (
    ("meson.build", MESON_VERSION),
    ("pixi.toml", PIXI_VERSION),
    ("recipe/recipe.yaml", RECIPE_VERSION),
)


def versions(root=REPOSITORY):
    """The versions meson.build, pixi.toml, and the conda recipe set."""
    found = []
    for name, pattern in VERSION_FILES:
        match = pattern.search((root / name).read_text(encoding="utf-8"))
        if match is None:
            raise ValueError(f"{name} sets no version")
        found.append(match.group(2))
    return tuple(found)


def meson_version(root=REPOSITORY):
    """The version set in project() in meson.build."""
    return versions(root)[0]


def check_versions(root=REPOSITORY):
    """Raise ValueError unless every version is meson.build's."""
    meson, *others = versions(root)
    for (name, _), version in zip(VERSION_FILES[1:], others, strict=True):
        if version != meson:
            raise ValueError(f"{name}'s version {version} is not meson.build's {meson}")


def set_version(version, root=REPOSITORY):
    """Set the version in meson.build, pixi.toml, and the conda recipe."""
    if not VERSION.fullmatch(version):
        raise ValueError(f"version {version!r} is not MAJOR.MINOR.PATCH[aN|bN|rcN]")
    for name, pattern in VERSION_FILES:
        path = root / name
        text = path.read_text(encoding="utf-8")
        path.write_text(
            pattern.sub(rf"\g<1>{version}\g<3>", text, count=1), encoding="utf-8"
        )


def release(version, date, notes=NOTES):
    """Move the items, with the known issues, to previous/<version>.toml;
    return its path."""
    if not VERSION.fullmatch(version):
        raise ValueError(f"version {version!r} is not MAJOR.MINOR.PATCH[aN|bN|rcN]")
    if not is_date(date):
        raise ValueError(f"date {date!r} is not YYYY-MM-DD")
    _, items, issues, releases = load_notes(notes)
    if version in releases:
        raise ValueError(f"version {version} is already released")
    if not items:
        raise ValueError("there are no release note items")
    lines = [f'version = "{version}"', f'date = "{date}"']
    for item in items:
        description = toml_string(item["description"])
        lines += ["", "[[items]]", f'section = "{item["section"]}"']
        lines.append(f"description = {description}")
    for number in sorted(issues):
        description = toml_string(issues[number])
        lines += ["", "[[known-issues]]", f"issue = {number}"]
        lines.append(f"description = {description}")
    path = notes / "previous" / f"{version}.toml"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for item_path in (notes / "items").glob("*.toml"):
        item_path.unlink()
    return path


def prepare(version, date, root=REPOSITORY, notes=NOTES):
    """Set the version and move the items into its release, for the release
    pull request; return the release's path."""
    if not VERSION.fullmatch(version):
        raise ValueError(f"version {version!r} is not MAJOR.MINOR.PATCH[aN|bN|rcN]")
    _, _, _, releases = load_notes(notes)
    if version in releases:
        raise ValueError(f"version {version} is already released")
    current = meson_version(root)
    if version_key(version) < version_key(current):
        raise ValueError(f"version {version} is before {current}")
    if not is_date(date):
        raise ValueError(f"date {date!r} is not YYYY-MM-DD")
    if not load_notes(notes)[1]:
        raise ValueError("there are no release note items")
    set_version(version, root)
    return release(version, date, notes)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("check", help="check the items, known issues, and releases")
    commands.add_parser("guide", help="write the user guide's sections")
    md = commands.add_parser("markdown", help="print the release description")
    md.add_argument("--version", help="a released version (default: the items)")
    rel = commands.add_parser("release", help="move the items into a release")
    rel.add_argument("--version", required=True)
    rel.add_argument("--date", default=datetime.date.today().isoformat())
    prep = commands.add_parser(
        "prepare", help="set the version and move the items into its release"
    )
    prep.add_argument("--version", required=True)
    prep.add_argument("--date", default=datetime.date.today().isoformat())
    args = parser.parse_args()

    sections, items, issues, releases = load_notes()
    if args.command == "check":
        check_versions()
        count = sum(len(r.get("items", [])) for r in releases.values())
        print(
            f"{len(items)} items, {len(issues)} known issues, and "
            f"{len(releases)} releases with {count} items are valid"
        )
    elif args.command == "guide":
        changes, history = latex_guide(sections, items, issues, releases)
        (GUIDE / "changes.tex").write_text(changes, encoding="utf-8")
        (GUIDE / "history.tex").write_text(history, encoding="utf-8")
    elif args.command == "markdown":
        if args.version:
            if args.version not in releases:
                raise ValueError(f"version {args.version} is not released")
            items = releases[args.version].get("items", [])
            issues = release_issues(releases[args.version])
        print(markdown(sections, items, issues), end="")
    elif args.command == "prepare":
        path = prepare(args.version, args.date)
        print(f"set version {args.version}; wrote {path.relative_to(REPOSITORY)}")
    else:
        if args.version != meson_version():
            raise ValueError(
                f"version {args.version} is not meson.build's {meson_version()}"
            )
        print(f"wrote {release(args.version, args.date).relative_to(REPOSITORY)}")


if __name__ == "__main__":
    try:
        main()
    except ValueError as e:
        sys.exit(str(e))
