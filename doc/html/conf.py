"""Sphinx configuration of the modflow-grid-utils web pages."""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MESON = ROOT / "meson.build"
# the tutorials import mgu from the source tree
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(Path(__file__).parent))

import reference  # noqa: E402

# the command-line and C API pages, from the program and mgu.h
reference.write(Path(__file__).parent / "generated")

project = "modflow-grid-utils"
author = "modflow-grid-utils developers"
copyright = "dedicated to the public domain under CC0 1.0"
release = re.search(r"project\([^)]*?\bversion:\s*'([^']+)'", MESON.read_text()).group(
    1
)
version = release
extensions = ["sphinx.ext.autodoc", "myst_parser", "sphinx_gallery.gen_gallery"]
# the members of the Python module in the order the source gives them
autodoc_member_order = "bysource"
exclude_patterns = ["_build", "_build_guide", "tutorials"]
# the tutorials, run on each build, with their pages in generated/tutorials
sphinx_gallery_conf = {
    "examples_dirs": "tutorials",
    "gallery_dirs": "generated/tutorials",
    "filename_pattern": "plot_",
    "download_all_examples": False,
    "remove_config_comments": True,
    # run every tutorial on every build, not only those that changed
    "run_stale_examples": True,
}
html_theme = "sphinx_rtd_theme"
# the logo in white for the sidebar, and the icon as the favicon
html_logo = "../logo/mgu-logo-white.svg"
html_favicon = "../logo/mgu-icon.png"
html_title = f"modflow-grid-utils {release}"
