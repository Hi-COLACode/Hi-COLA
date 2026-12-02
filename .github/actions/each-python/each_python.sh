#!/usr/bin/env bash
# Run $COMMAND in a fresh environment, with $INSTALL installed, for each of
# $PYTHON_VERSIONS. Every version runs; any failure fails the script.
set -uo pipefail
failed=""

run_version() {
  local environment="$RUNNER_TEMP/python-$1"
  uv venv --clear --seed --python "$1" "$environment" || return 1
  # Windows environments use Scripts rather than bin.
  local activate="$environment/bin/activate"
  [ -f "$activate" ] || activate="$environment/Scripts/activate"
  (
    # shellcheck disable=SC1090
    source "$activate" || exit 1
    if [ -n "$INSTALL" ]; then
      # shellcheck disable=SC2086
      uv pip install $INSTALL || exit 1
    fi
    bash -euo pipefail -c "$COMMAND"
  )
}

for version in $PYTHON_VERSIONS; do
  echo "::group::Python $version"
  if run_version "$version"; then result=passed; else result=FAILED; failed="$failed $version"; fi
  echo "::endgroup::"
  echo "Python $version: $result"
  echo "- Python $version: $result" >> "$GITHUB_STEP_SUMMARY"
done

if [ -n "$failed" ]; then
  echo "::error::Failed on Python$failed"
  exit 1
fi
