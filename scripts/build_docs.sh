#!/usr/bin/env bash
# Build the user guide PDF and its web pages, as Read the Docs does.
#
# Takes a usgslatex checkout and installs its style files and fonts for the
# current user, since Read the Docs builds without root; TeX Live and pixi
# must be installed.
set -euo pipefail

usgslatex=${1:?usage: build_docs.sh <usgslatex checkout>}

texmf=$(kpsewhich -var-value TEXMFHOME)
mkdir -p "$texmf"
cp -R "$usgslatex"/usgsLaTeX/{fonts,tex,dvips,bibtex} "$texmf"/
# where updmap looks for map files
mkdir -p "$texmf/fonts/map/dvips/usgs"
cp "$usgslatex"/usgsLaTeX/dvips/*.map "$texmf/fonts/map/dvips/usgs/"
updmap-user --enable Map=funivers.map
updmap-user --enable Map=timesnew.map

pixi run -e gcc setup
pixi run -e gcc build
pixi run -e doc build-guide
pixi run -e doc build-html
