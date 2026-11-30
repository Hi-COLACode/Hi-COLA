#!/usr/bin/env bash
# Upload tested native conda packages to Anaconda.org under $ANACONDA_OWNER/$ANACONDA_LABEL.
set -euo pipefail
if [ -z "$BINSTAR_API_TOKEN" ]; then
  echo 'Set the ANACONDA_API_TOKEN repository secret.'
  exit 1
fi
# Artifact downloads may flatten the platform subdirectory.
shopt -s nullglob globstar
packages=(conda-dist/**/*.conda conda-dist/**/*.tar.bz2)
if [ "${#packages[@]}" -eq 0 ]; then
  echo 'Expected tested native conda packages.'
  exit 1
fi
anaconda upload --user "$ANACONDA_OWNER" --label "$ANACONDA_LABEL" --skip-existing "${packages[@]}"
