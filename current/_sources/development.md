# Development

## Contributing changes

Contribute through a fork and a pull request:

1. [Fork](https://github.com/Hi-COLACode/Hi-COLA/fork) the repository on GitHub, then clone your fork and add the main repository as `upstream`:

   ```sh
   git clone git@github.com:YOUR-USERNAME/Hi-COLA.git
   cd Hi-COLA
   git remote add upstream https://github.com/Hi-COLACode/Hi-COLA.git
   ```

2. Create a branch from the latest `Hi-COLA_public`:

   ```sh
   git fetch upstream
   git switch -c my-change upstream/Hi-COLA_public
   ```

3. Make the change, run the [tests](#tests), and push the branch to your fork.
4. Open a pull request from that branch into `Hi-COLA_public` on [Hi-COLACode/Hi-COLA](https://github.com/Hi-COLACode/Hi-COLA/pulls). The checks run on the pull request, and a maintainer reviews it.

Keep each pull request to one change. To bring in later changes from `Hi-COLA_public`, fetch `upstream` again and rebase or merge.

## Tests

```sh
python -m pip install -e '.[tests]'
python -m unittest discover -s tests -v
python -m unittest discover -s tests/command_line -v
python -m coverage run -m unittest discover -s tests && python -m coverage html
```

The unit tests cover the Python frontend, plotting tools, and backend launcher, not the C++ code; CI runs them, and the command line tests, on Linux, macOS and Windows, with every Python version listed in `.github/actions/each-python/action.yml`. [tests/README.md](repo:tests/README.md) explains the references, tolerances, expected failures, and Codecov.

The **Regression tests** workflow runs the GR, cubic Galileon, and K-mouflage [examples](examples.md#run-the-examples) on a pinned baseline and on the candidate revision. **Regression summary statistics** compares power spectra, expansion and growth tables, particle counts, and velocities within explicit tolerances and should be a required check; **Regression particle reproducibility** compares particles and force grids and is advisory.

The **Build and publish Python distributions** workflow builds the pip package and checks it on Linux, macOS, and Windows. The conda workflow builds and tests the native package on Linux and macOS; [RELEASING.md](repo:RELEASING.md) covers publishing them.

macOS runners are scarce, so pull requests run the macOS jobs only when they change a file listed in `.github/macos-paths.yml`, such as Python, C++, build or workflow files. On pull requests these jobs use Intel runners (`macos-15-intel`), which are easier to obtain; pushes to the default branch, version tags and manual runs always include macOS on arm64 (`macos-latest`), which builds the published packages. To change which files need a macOS check, edit that list.

## Further pages

```{toctree}
:maxdepth: 1

python-versions
documentation
```
