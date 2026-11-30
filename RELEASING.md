# Release and publishing setup

The pip distribution is `hicola-frontend` (Python import: `HiCOLA`). Its wheel
contains the frontend; its source archive also contains the C++ backend sources.

The version comes from git tags through setuptools-scm; no file holds it.
To release, push a `vMAJOR.MINOR.PATCH` tag (for example `git tag v2.0.0 &&
git push upstream v2.0.0`). Packaged releases start at `v2.0.0`, following the
2023 release `Hi-COLA_v1.0.0` (tag `first_release`). Version-tag pushes publish
verified Python artifacts to PyPI using Trusted Publishing.

Untagged commits build as development versions: the next patch after the latest
release tag with `.devN`, where N counts commits since that tag (for example
`2.0.1.dev3`). Default-branch pushes publish them to TestPyPI. Nothing needs
changing after a release.

Before the first release, development versions count from a `v2.0.0.dev0` tag
on the default branch, giving `2.0.0.devN`. Push it once:
`git tag v2.0.0.dev0 <commit> && git push upstream v2.0.0.dev0`. Tags of the
form `vX.Y.Z.devN` set development numbering only and do not publish anything.

Register Trusted Publishers separately on PyPI and TestPyPI for project
`hicola-frontend`, GitHub owner `Hi-COLACode`, repository `Hi-COLA`, and workflow
`pypi.yml`. Use the `pypi` environment on PyPI and `testpypi` on TestPyPI.
A publisher registered for `Hi_COLA` does not cover this project name.
