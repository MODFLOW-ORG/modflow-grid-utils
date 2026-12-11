#!/usr/bin/env bash
# Build the user guide PDF and its web pages, as Read the Docs does.
#
# Takes a usgslatex checkout and installs its style files and fonts in
# builddir-texmf, which the build reads instead of the user's own TeX tree;
# TeX Live and pixi must be installed.
set -euo pipefail

usgslatex=$(cd "${1:?usage: build_docs.sh <usgslatex checkout>}" && pwd)
cd "$(dirname "$0")/.."

# keep the style files and font maps out of $HOME
export TEXMFHOME=$PWD/builddir-texmf
export TEXMFVAR=$TEXMFHOME/var
export TEXMFCONFIG=$TEXMFHOME/config
mkdir -p "$TEXMFHOME"
cp -R "$usgslatex"/usgsLaTeX/{fonts,tex,dvips,bibtex} "$TEXMFHOME"/
# where updmap looks for map files
mkdir -p "$TEXMFHOME/fonts/map/dvips/usgs"
cp "$usgslatex"/usgsLaTeX/dvips/*.map "$TEXMFHOME/fonts/map/dvips/usgs/"
updmap-user --enable Map=funivers.map
updmap-user --enable Map=timesnew.map

pixi run -e gcc setup
pixi run -e gcc build
pixi run -e doc build-guide
pixi run -e doc build-html
