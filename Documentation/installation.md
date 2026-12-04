# Installation

Hi-COLA is imported in Python as `HiCOLA` and is published under two package names:

| Command | Contents |
| --- | --- |
| `python -m pip install hicola-frontend` | Python frontend and [plotting tools](plotting.md). No N-body solver. |
| `conda install -c conda-forge hi-cola` | The above plus the compiled COLASolver, ready to [run from Python](backend.md#run-the-simulation). |

pip requires Python 3.11 or later and installs NumPy, SciPy, SymPy, Matplotlib, ConfigObj, and pandas. Conda packages are built for Linux and macOS; Windows has the pip package only. Install either `hicola-frontend` or `hi-cola` in an environment, not both.

```{note}
**Development builds, for testing only.** Every change to the default branch is built and uploaded to the `test` label of the `hi-cola-team` Anaconda.org channel. These builds are not releases: they can change or break at any time and are meant for trying out unreleased changes.

    conda install -c hi-cola-team/label/test -c conda-forge hi-cola
```

Check the installation:

```sh
python -c "from HiCOLA import backend; print(backend.is_available())"
hicola_plot_pofk --help
```

`is_available()` is `True` only when a solver is installed or selected with `HICOLA_BACKEND_EXECUTABLE`.

## From source

Use a checkout to modify the code or to build the solver with MPI:

```sh
git clone https://github.com/Hi-COLACode/Hi-COLA.git
cd Hi-COLA
python -m pip install -e .            # add [tests] for the test tools
```

**Solver through CMake.** This builds `hi-cola-nbody`, as conda does. It needs CMake, a C++17 compiler, FFTW, GSL, and Lua development files:

```sh
cmake -S . -B build && cmake --build build && cmake --install build
```

`HiCOLA.backend` finds the installed solver on `PATH`. Set the install location with `-DCMAKE_INSTALL_PREFIX=/path`. Builds are serial unless `-DHICOLA_USE_MPI=ON` is set, which also needs MPI and MPI-enabled FFTW. `-DHICOLA_USE_HEALPIX=ON` enables lightcone HEALPix density maps and needs HEALPix C++ (`healpix_cxx`) and OpenMP; the conda package enables it.

**Solver through make.** The [Makefile](repo:HiCOLA/FML/COLASolver/Makefile) enables MPI, OpenMP, and FFTW threads by default:

```sh
make -C HiCOLA/FML/COLASolver FML_INCLUDE="$PWD/HiCOLA" -j2
```

`FML_INCLUDE` is the directory containing `FML`. Pass `USE_MPI=false` or `USE_OMP=false` to disable those features, and run `make … clean` after changing flags. Edit the Makefile's dependency paths for your system or cluster modules. The result is `HiCOLA/FML/COLASolver/nbody`; point `HICOLA_BACKEND_EXECUTABLE` at it to use it from Python.

**Docker.** The repository `Dockerfile` provides all build and run dependencies; the [example simulations](examples.md#run-the-examples) use it.

Earlier releases were tested with NumPy 1.23.5, SciPy 1.10.0, SymPy 1.11.1, ConfigObj 5.0.8, FFTW 3.3.8, GSL 2.4, and Lua 5.4.1. With Apple Clang, a repeated template default argument in `FriendsOfFriends/FoF.h` may need removing, or use GCC.
