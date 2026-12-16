# Development

[![Python](https://img.shields.io/badge/python-3.11%E2%80%933.15-blue)](https://github.com/Hi-COLACode/Hi-COLA/blob/Hi-COLA_public/.github/workflows/unit-tests.yml)
[![Unit tests (Ubuntu)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests.yml/badge.svg?branch=Hi-COLA_public&event=push)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests.yml)
[![Unit tests (macOS)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-macos.yml/badge.svg?branch=Hi-COLA_public&event=push)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-macos.yml)
[![Unit tests (Windows)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-windows.yml/badge.svg?branch=Hi-COLA_public&event=push)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-windows.yml)
[![Coverage](https://codecov.io/gh/Hi-COLACode/Hi-COLA/branch/Hi-COLA_public/graph/badge.svg)](https://codecov.io/gh/Hi-COLACode/Hi-COLA)
[![PyPI](https://img.shields.io/pypi/v/hicola-frontend)](https://pypi.org/project/hicola-frontend/)
[![Conda](https://img.shields.io/conda/vn/conda-forge/hi-cola)](https://anaconda.org/conda-forge/hi-cola)
[![Documentation](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/documentation.yml/badge.svg)](https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/documentation.yml)
[![Latest tag](https://img.shields.io/github/v/tag/Hi-COLACode/Hi-COLA?sort=semver&label=latest%20tag)](https://github.com/Hi-COLACode/Hi-COLA/tags)

## Tests

```sh
python -m pip install -e '.[tests]'
python -m unittest discover -s tests -v
python -m unittest discover -s tests/command_line -v
python -m coverage run -m unittest discover -s tests && python -m coverage html
```

The unit tests cover the Python frontend, plotting tools, and backend launcher, not the C++ code; CI runs them, and the command line tests, on Linux, macOS and Windows, with every Python version listed in `.github/actions/each-python/action.yml`. [tests/README.md](repo:tests/README.md) explains the references, tolerances, expected failures, and Codecov.

Each operating system has its own unit test workflow and badge. A badge shows the latest push to `Hi-COLA_public`, and a run that GitHub cancels, for example because no hosted runner became available, shows as failing. Open the badge's workflow to see whether a failing status is a test failure or a cancelled run.

The **Regression tests** workflow runs the GR, cubic Galileon, and K-mouflage [examples](examples.md#run-the-examples) on a pinned baseline and on the candidate revision. **Regression summary statistics** compares power spectra, expansion and growth tables, particle counts, and velocities within explicit tolerances and should be a required check; **Regression particle reproducibility** compares particles and force grids and is advisory.

The **Build and publish Python distributions** workflow builds the pip package and checks it on Linux, macOS, and Windows. The conda workflow builds and tests the native package on Linux and macOS; [RELEASING.md](repo:RELEASING.md) covers publishing them.

## Further pages

```{toctree}
:maxdepth: 1

python-versions
documentation
```
