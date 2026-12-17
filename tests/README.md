# Hi-COLA tests

From the repository root, with Python 3 and the dependencies installed:

```sh
python -m pip install -e '.[tests]'
MPLBACKEND=Agg python -m unittest discover -s tests -v
```

To measure Python statement and branch coverage:

```sh
MPLBACKEND=Agg python -m coverage run -m unittest discover -s tests -v
python -m coverage report
python -m coverage html
```

CI runs the unit and command line tests on each Python version listed in `.github/actions/each-python/action.yml`. A failure on any version
fails the job without stopping the other versions. Each operating system has its own
workflow: `unit-tests.yml` (Linux, plus coverage), `unit-tests-macos.yml` and
`unit-tests-windows.yml`, so runner availability on one platform does not affect the
status of the others. On pull requests, the macOS jobs in these tests and in the
pip and conda package workflows run only when the pull request changes a file
listed in `.github/macos-paths.yml`, and use Intel runners (`macos-15-intel`),
which are easier to obtain than arm64 runners. Pushes, version tags and manual
runs always run them on arm64 (`macos-latest`).

Open `htmlcov/index.html` for uncovered lines and branches. CI publishes a summary
and uploads HTML/XML reports as `python-coverage`, including
when tests fail.
Coverage includes untested Python modules under `HiCOLA`, excludes FML, and does
not measure C++ execution. No minimum percentage is enforced yet.

The Coverage job uploads `coverage.xml` to Codecov after generating the local
reports. Before using this integration, enable `Hi-COLACode/Hi-COLA` in Codecov and add its upload
token as the repository's GitHub Actions secret `CODECOV_TOKEN`. If the token is
absent, including on fork pull requests, the Codecov upload is skipped. Unit tests
and local coverage reporting still run.

With a token configured, upload failures fail the job; the HTML/XML artifacts
remain available. Codecov
analyses coverage produced by GitHub Actions; it does not execute the unit tests.
The README badge is deferred until collaborator approval and account setup.
The initial local public-branch coverage baseline was 41% on 21 October 2026.

Discovery is restricted to `tests/`; neither `FML/` nor `HiCOLA/FML/` is
collected or modified. The base branch is `Hi-COLA_public`. Its C++ code is
entirely under FML, so this suite tests Python and the actual SciPy integration
and root-solving boundaries. No C++ simulator coverage is claimed.

The suite checks scalar and NumPy numeric types, list/array inputs where
supported, malformed types and configurations, callback argument order,
normal and threshold solver paths, and exported table layout and precision.
Independent references include exact pure-component expansion histories,
finite-difference density derivatives, hand-derived polynomial derivatives,
an exact linear closure root, and an integrated Einstein-de Sitter solution.
Tolerances account for finite differences, ODE error, and five-digit ASCII
output. Inputs outside physical domains do not yet have consistent validation;
these tests do not imply that all such inputs raise sensible errors.

Two tests are explicitly marked `expectedFailure` to record existing defects:

- `test_hubble_closure_argument_substitution`: closure index 0 references an
  undefined `f_phi`, rather than passing the documented callback arguments.
- `test_g3_phi_derivative`: the `phi` selector constructs a symbol rather than
  taking the derivative.

Unexpected success fails the suite, so remove the marker when fixing either
implementation. Production code is unchanged in this branch.

Coverage is a starting baseline, not every function. Remaining work includes
independent references for the full Horndeski expressions and lambdified model
builder, complete scanner/legacy-reader paths, ESS Cartesian export and
tracking/root helpers, broader full-solver models, and consistent domain/error
contracts. Executable generation and plotting scripts need subprocess tests
because importing them executes their workflows.

If Hi-COLA-specific backend classes under `HiCOLA/FML/COLASolver` are later
included in scope, use tiny deterministic simulations through a subprocess
wrapper: check exit status and error diagnostics, parse the generated expansion
and force tables, compare against analytic GR limits, then compare power
spectra statistically with explicit tolerances. Do not compare stochastic
simulation outputs byte-for-byte or replace the simulator with a mock.

## Command line tests

The tests in `tests/command_line/` start every command line tool in a subprocess
and check that it answers `--help`. Unit test discovery skips that folder, which
has no `__init__.py`; run it on its own with:

```sh
python -m pip install -e .
MPLBACKEND=Agg python -m unittest discover -s tests/command_line -v
```

`test_version.py` is a placeholder for `--version` checks, which the tools do
not support yet.
