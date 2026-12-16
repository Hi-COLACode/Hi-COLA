# Quickstart

This takes you from a theory to a small simulation and its plots. Start with a [source checkout](installation.md#from-source).

## 1. Generate the frontend tables

From the checkout, run the supplied cubic Galileon model:

```sh
python -m HiCOLA.Frontend.generate_simulation_input \
  HiCOLA/Parameter_files/Frontend_parameter_files/examples/cubic_Galileon/cuGal_f0p2.ini \
  HiCOLA/Parameter_files/Frontend_parameter_files/examples/WMAP_cosmological_parameters.ini
```

The arguments are the theory file and the numerical/cosmology file. The run prints the solved closure parameter and writes `cuGal_f0p2_14dp_WMAP_{expansion,force,full}.txt` to `Hi-COLA_Output/` in the working directory; existing names are renamed, so use the printed paths. The [outputs page](outputs.md#frontend-tables) describes the columns.

## 2. Plot the tables

```sh
hicola_plot_frontend Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_expansion.txt:Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_force.txt \
    --out Hi-COLA_Output/plots/frontend.png
```

The tool takes the expansion and force tables as one argument, joined by a colon. If the run renamed existing files, use the printed paths.

## 3. Run a simulation

The example runner builds the solver, then runs and plots a small GR and cubic Galileon simulation. It needs the [build dependencies](examples.md#run-the-examples), which the Docker image provides:

```sh
python examples/small_simulations/run_simulations.py --work example-output --cases gr cubic_galileon
```

The plots are saved in `example-output/cubic_galileon/plots/`. [Example simulations](examples.md) shows what to expect.

## 4. Use your own model

Copy both INI files from step 1 and edit the copies:

| File | Option | Sets |
| --- | --- | --- |
| Theory file (`cuGal_f0p2.ini`) | `model_name` (line 3) | The prefix of the output file names |
| | `output_directory` (line 6) | Where the tables are written, relative to the working directory |
| | Horndeski functions and parameters (below the `Horndeski functions` heading) | The model itself; see [Theory file](frontend.md#theory-file) |
| Numerical and cosmology file (`WMAP_cosmological_parameters.ini`) | `cosmo_name` (line 3) | The cosmology label in the output file names |
| | Cosmological and solver settings | See [Numerical and cosmology file](frontend.md#numerical-and-cosmology-file) |

Run step 1 again with the paths of your copies. Then set up the simulation with the [backend reference](backend.md).
