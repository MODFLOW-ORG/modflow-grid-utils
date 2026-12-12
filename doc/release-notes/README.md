# Release notes

The release notes are written from the files here by
`scripts/release_notes.py`, into the user guide's Changes in This Version
section and History appendix and into the description of each release.

## Items

Each pull request that changes what a user runs, gets back, reads, or
compiles (the program, the library and its API, the Python package, the
grids and files they write, the user guide, or the build and installation)
adds one TOML file to `items/`. A `refactor`, `ci`, `test`, `style`, or
`chore` pull request that changes none of these adds none. Name the file
after the change, not the pull request number (for example
`river-cells-layer.toml`).

```toml
section = "fixes"
description = "A river that crossed a pass-through cell was mapped to the layer below it. It is now mapped to the next layer with thickness."
```

- `section` is a key in `schema.toml`.
- `description` is one to four sentences for someone building a model: what
  was wrong or what is new, and what it means for an existing model. Text in
  backticks is set as code.

## Known issues

Each open defect a user can run into is one TOML file in `known-issues/`,
named after the defect. Add it when the issue is filed, and delete it in the
pull request that fixes the defect, which adds an item instead. A release
saves a copy of them and keeps the files.

```toml
issue = 12
description = "What goes wrong, when, and any workaround, ending with a period."
```

## Releases

The release pull request runs `pixi run prepare-release --version
<version>`, which sets the version in `meson.build`, `pixi.toml`, and
`recipe/recipe.yaml`, moves
the items into `previous/<version>.toml` with the date and the known issues
of that moment, and removes the items. (`release --version <version>`
moves the items alone, for a version already set in `meson.build`.) After
it is merged, the release workflow publishes the version (`AGENTS.md`).
`markdown --version <version>` prints that release's description; without
`--version` it prints the items not yet released.

`pixi run check-release-notes` checks every file here, and CI runs it.
