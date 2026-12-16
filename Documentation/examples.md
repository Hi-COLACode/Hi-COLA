# Example simulations

`examples/small_simulations` contains complete runs with $16^3$ particles in an 80 Mpc/h box, a $32^3$ force mesh, and five steps from redshift 49 to 0:

| Case | Model |
| --- | --- |
| `gr` | GR |
| `cubic_galileon` | Cubic Galileon, tables from the Horndeski frontend |
| `kmouflage` | K-mouflage with manufactured tables (demonstrates the backend, not a calibrated model) |
| `lightcone` | GR lightcone from redshift 0.25 with box replication; the slowest case |

```{warning}
These runs demonstrate execution, not convergence.
```

## Run the examples

In Docker, from the repository root:

```sh
docker build -t hicola-runtime .
docker run --rm -it --user "$(id -u):$(id -g)" -v "$PWD:/workspace" hicola-runtime
python examples/small_simulations/run_simulations.py \
  --work /workspace/example-output --prefix /usr \
  --make-arg LUA_INCLUDE=/usr/include/lua5.4 --make-arg 'LUA_LINK=-llua5.4 -ldl'
```

The runner builds COLASolver, generates tables, runs each case, and plots it into `<case>/plots/`, comparing modified-gravity cases with GR. `--work` must be a new directory. `--cases gr cubic_galileon` selects cases and `--ranks 2` uses two MPI processes. Outside Docker it needs a C++ compiler, make, MPI, MPI-enabled FFTW, GSL, Lua, and `python -m pip install -e .`.

## Run one case directly

`backend_minimal.lua` holds the shared settings, and `gr.lua`, `cubic_galileon.lua`, `kmouflage.lua`, and `lightcone.lua` select model and outputs. A built solver can run one directly; create its `output_folder` first:

```sh
mkdir -p Hi-COLA_Output/gr/output
mpiexec -n 1 HiCOLA/FML/COLASolver/nbody examples/small_simulations/gr.lua
```

Direct modified-gravity runs read tables from `Hi-COLA_Output/frontend/`.

## Plots

These figures are generated each time the documentation is built, with the [plotting tools](plotting.md).

### Frontend tables

```{include} _generated/frontend.md
```

### Power spectrum

```{include} _generated/pofk.md
```

### Background

```{include} _generated/background.md
```

### Growth

```{include} _generated/growth.md
```
