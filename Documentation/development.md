# Development

## Tests

```sh
python -m pip install -e '.[tests]'
python -m unittest discover -s tests -v
python -m unittest discover -s tests/command_line -v
python -m coverage run -m unittest discover -s tests && python -m coverage html
```

The unit tests cover the Python frontend, plotting tools, and backend launcher, not the C++ code; CI runs them, and the command line tests, on Python 3.11 to 3.15. [tests/README.md](repo:tests/README.md) explains the references, tolerances, expected failures, and Codecov.

The **Regression tests** workflow runs the GR, cubic Galileon, and K-mouflage [examples](examples.md#run-the-examples) on a pinned baseline and on the candidate revision. **Regression summary statistics** compares power spectra, expansion and growth tables, particle counts, and velocities within explicit tolerances and should be a required check; **Regression particle reproducibility** compares particles and force grids and is advisory.

The **Build and publish Python distributions** workflow builds the pip package and checks it on Linux, macOS, and Windows. The conda workflow builds and tests the native package on Linux and macOS; [RELEASING.md](repo:RELEASING.md) covers publishing them.

## Further pages

```{toctree}
:maxdepth: 1

python-versions
documentation
```
