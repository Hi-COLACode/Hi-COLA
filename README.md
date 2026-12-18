# Hi-COLA

<table align="center">
  <tr>
    <td align="center">
      <picture>
        <source media="(prefers-color-scheme: dark)" srcset="logos/Hi-COLA-dark.png">
        <source media="(prefers-color-scheme: light)" srcset="logos/Hi-COLA-light.png">
        <img alt="Hi-COLA logo" src="logos/Hi-COLA-light.png" width="160">
      </picture>
    </td>
    <td align="left">
      <a href="https://github.com/Hi-COLACode/Hi-COLA/blob/Hi-COLA_public/.github/workflows/unit-tests.yml"><img alt="Python" src="https://img.shields.io/badge/python-3.11%E2%80%933.15-blue"></a><br>
      <a href="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests.yml"><img alt="Unit tests (Ubuntu)" src="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests.yml/badge.svg?branch=Hi-COLA_public&amp;event=push"></a><br>
      <a href="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-macos.yml"><img alt="Unit tests (macOS)" src="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-macos.yml/badge.svg?branch=Hi-COLA_public&amp;event=push"></a><br>
      <a href="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-windows.yml"><img alt="Unit tests (Windows)" src="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/unit-tests-windows.yml/badge.svg?branch=Hi-COLA_public&amp;event=push"></a><br>
      <a href="https://codecov.io/gh/Hi-COLACode/Hi-COLA"><img alt="Coverage" src="https://codecov.io/gh/Hi-COLACode/Hi-COLA/branch/Hi-COLA_public/graph/badge.svg"></a><br>
      <a href="https://pypi.org/project/hicola-frontend/"><img alt="PyPI" src="https://img.shields.io/pypi/v/hicola-frontend"></a><br>
      <a href="https://anaconda.org/conda-forge/hi-cola"><img alt="Conda" src="https://img.shields.io/conda/vn/conda-forge/hi-cola"></a><br>
      <a href="https://hi-colacode.github.io/Hi-COLA/"><img alt="Documentation" src="https://github.com/Hi-COLACode/Hi-COLA/actions/workflows/documentation.yml/badge.svg"></a><br>
      <a href="https://github.com/Hi-COLACode/Hi-COLA/tags"><img alt="Latest tag" src="https://img.shields.io/github/v/tag/Hi-COLACode/Hi-COLA?sort=semver&label=latest%20tag"></a>
    </td>
  </tr>
</table>

The unit test badges show the latest push to `Hi-COLA_public`. GitHub marks a run it cancels, for example because no hosted runner became available, as failing; open the badge's workflow to see whether a failing status is a test failure or a cancelled run.

Hi-COLA is a package that runs fast, approximate N-body simulations of non-linear structure formation in reduced Horndeski gravity (Horndeski theories with luminal gravitational waves). 

Hi-COLA is not hard-coded to solve specific Horndeski theories, but is designed to be generic with respect to the reduced Horndeski class. Given an input Lagrangian, Hi-COLA's frontend dynamically constructs the appropriate field equations and consistently solves for the cosmological background, linear growth, and screened fifth force of that theory. This is passed to the backend, an adaptation of the FML library, where a hybrid N-body simulation at significantly reduced computational and temporal cost compared to traditional N-body codes is run. By analysing the particle snapshots, one is able to study the formation of structure through statistics like the matter power spectrum.

Start with the [documentation pages](https://hi-colacode.github.io/Hi-COLA/): installation with pip or conda, a quickstart with example simulations, model and simulation configuration, outputs and plotting, and the [theory and equations](https://hi-colacode.github.io/Hi-COLA/current/theory.html).

See [versioning](https://hi-colacode.github.io/Hi-COLA/current/versioning.html) for how releases are numbered and which parts of Hi-COLA that covers.

Install the Python frontend with `pip install hicola-frontend` and import it as `HiCOLA`. See [installation](https://hi-colacode.github.io/Hi-COLA/current/installation.html) for the compiled simulation backend.

Also see [our paper introducing Hi-COLA](https://iopscience.iop.org/article/10.1088/1475-7516/2023/03/040) [(pre-print version)](https://arxiv.org/abs/2209.01666), where we detail the work gone into creating the first version of Hi-COLA. We encourage the community to use Hi-COLA for their own research, and request that you cite us as detailed in the user manual (a handy bibtex is also provided there).

### Licence

Hi-COLA is licensed under the [GNU General Public License, version 3](LICENSE). Bundled third-party code under `HiCOLA/FML` keeps its own licence and notices, including `KDTree` (BSD 3-Clause) and `Plotting` (MIT).

Hi-COLA is set up to natively operate with Vainshtein screening. However, with a few specific settings, K-mouflage models can also be simulated -- see our [paper on K-mouflage in Hi-COLA](https://iopscience.iop.org/article/10.1088/1475-7516/2024/11/052) ([pre-print here](https://arxiv.org/abs/2407.00855)). 

How does the accuracy of Hi-COLA fare relative to other approximate tools for LSS? You can find a detailed comparison exercise [in this paper](https://academic.oup.com/mnras/article/536/1/664/7903359?login=true) ([pre-print version here](https://arxiv.org/abs/2406.13667)). 

Hi-COLA remains under active development. You can contact the Hi-COLA team at team.hicola@gmail.com, or at our individual emails (see papers linked above).

For runnable small simulations and the Docker runtime, see
[examples/small_simulations](examples/small_simulations/README.md).
For baseline/MPI comparisons, see the
[regression workflow](.github/workflows/regression-tests.yml).

Regression CI covers GR, cubic Galileon (Horndeski), and manufactured K-mouflage.
It generates baseline and candidate outputs once. Summary comparisons
check matter power spectra, expansion/growth tables, particle counts, mean velocities
and RMS speeds. The separate particle-reproducibility job compares
positions, velocities and force grids and is advisory.
The `regression-summary-plots` artifact holds the `hicola_plot_*` figures (see
[examples/small_simulations](examples/small_simulations/README.md)) for every case
of both revisions, `overview.png` with every group of checks against its tolerance,
and the velocity statistics of each case.
Require the `Regression summary statistics` check in branch protection; leave
`Regression particle reproducibility` optional. Particle-level comparisons use the
explicit numerical tolerances in `tests/regression_tests/compare.py`.

The K-mouflage regression uses fixed manufactured background/force tables and
explicit screening settings. It is a reproducible backend check, including
gradient screening, and is included in the required summary comparisons.
Its expansion, force-table coefficients and smoothing settings must be kept
consistent. These inputs do not represent a calibrated physical cosmology or
test the physical-model frontend.
