"""Sphinx configuration of the modflow-grid-utils web pages."""

import re
from pathlib import Path

MESON = Path(__file__).resolve().parents[2] / "meson.build"

project = "modflow-grid-utils"
author = "modflow-grid-utils developers"
copyright = "dedicated to the public domain under CC0 1.0"
release = re.search(r"project\([^)]*?\bversion:\s*'([^']+)'", MESON.read_text()).group(
    1
)
version = release
extensions = []
exclude_patterns = ["_build", "_build_guide"]
html_theme = "sphinx_rtd_theme"
html_title = f"modflow-grid-utils {release}"
