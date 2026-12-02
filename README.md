# Hi-COLA

[![Coverage](https://codecov.io/gh/Hi-COLACode/Hi-COLA/branch/Hi-COLA_public/graph/badge.svg)](https://codecov.io/gh/Hi-COLACode/Hi-COLA)

<p align="left">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="logos/Hi-COLA-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="logos/Hi-COLA-light.png">
    <img alt="Hi-COLA logo" src="logos/Hi-COLA-light.png" width="120">
  </picture>
</p>

Hi-COLA is a package that runs fast, approximate N-body simulations of non-linear structure formation in reduced Horndeski gravity (Horndeski theories with luminal gravitational waves). 

Hi-COLA is not hard-coded to solve specific Horndeski theories, but is designed to be generic with respect to the reduced Horndeski class. Given an input Lagrangian, Hi-COLA's frontend dynamically constructs the appropriate field equations and consistently solves for the cosmological background, linear growth, and screened fifth force of that theory. This is passed to the backend, an adaptation of the FML library, where a hybrid N-body simulation at significantly reduced computational and temporal cost compared to traditional N-body codes is run. By analysing the particle snapshots, one is able to study the formation of structure through statistics like the matter power spectrum.

See the Documentation folder for guidance on how to install and use Hi-COLA. There you will find both a quickstart guide and a more detailed user manual. See [versioning and stability](Documentation/versioning.md) for which parts of Hi-COLA are stable and which are experimental.

### Python frontend installation

Install the frontend with `pip install hicola-frontend`; import it as `HiCOLA`.
The pip wheel does not contain the compiled simulation backend. Native conda
packages are named `hi-cola` and include both components; install one or the
other in an environment, not both.

### Python access to COLASolver

The Python package is imported as `HiCOLA`. Standard pip builds contain the
frontend; native builds also install the COLASolver executable. After generating
the expansion and force tables, reference them in a backend Lua parameter file
and launch the simulation from Python:

```python
from HiCOLA import backend

backend.run("/path/to/run.lua", cwd="/path/to/simulation")
```

Relative paths inside the Lua file are resolved from `cwd`. Solver errors raise
`subprocess.CalledProcessError`. `backend.is_available()` reports whether an
executable is present. A separately compiled solver can be selected with
`HICOLA_BACKEND_EXECUTABLE=/path/to/nbody`.

Building the solver from source requires CMake, a C++17 compiler, FFTW, GSL and
Lua. `cmake -S . -B build && cmake --build build && cmake --install build`
installs `hi-cola-nbody`, which `HiCOLA.backend` finds on `PATH`. Builds are
serial by default. CMake's `HICOLA_USE_HEALPIX` option enables lightcone
HEALPix density maps and requires HEALPix C++ (`healpix_cxx`); the conda package
enables it. CMake's `HICOLA_USE_MPI` option additionally requires
MPI and MPI-enabled FFTW. The Python frontend does not implement an N-body solver
to substitute for a missing executable.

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
