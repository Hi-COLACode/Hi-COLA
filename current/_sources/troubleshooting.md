# Troubleshooting

| What you see | Likely cause and fix |
| --- | --- |
| `ModuleNotFoundError: No module named 'HiCOLA'`, or `hicola_plot_*: command not found` | The package is not installed in the active environment. Activate the right environment and install it. |
| `COLASolver is not installed` | The pip package does not include the simulation solver. Install the conda package, build the solver with CMake, or set `HICOLA_BACKEND_EXECUTABLE` to a solver you built. |
| The frontend stops with a SymPy error while reading `K`, `G3` or `G4` | An expression cannot be read. Start from a complete example, fill in all three functions, write multiplication explicitly (`k_1*X`, not `k_1X`), and declare every constant with a `*_symbol` key. |
| The frontend runs, but the results do not match the model you meant | Constants may have been given the wrong values: `*_symbol` and `*_parameter` keys are paired by their order in the file, not by name. Check that both lists have the same order and length. |
| The frontend stops with `IndexError: list assignment index out of range` | `which_odeint_par` is too large for the file. Use `which_odeint_par = 1`; index `2` works only when the file sets `phi0`. |
| The closure fails, or gives an unexpected solution | Compare with the supplied example: check `closure_guess_value`, `Hubble0` and the model parameters. The printed closure result is the solved value; a value printed earlier may be the guess. |
| Solver warnings, NaNs or infinities in the frontend | Set `suppression_flag = False` and look at the first warning. Check the model is valid over the redshift range and the closure result is sensible. Do not use tables containing NaNs. |
| The frontend's output files cannot be found | `output_directory` is relative to the folder the command was run from. If files with the same name already existed, the new files get a suffix such as `_1`; the frontend prints the names it used. |
| `Counter for file renaming loop excessively high`, or `NameError` while saving the frontend's files | Too many files with the same name already exist, or the names end in an unexpected suffix. Use a new `output_directory` or `model_name`. |
| Build error: an `FML/...` header or source file not found | Set `FML_INCLUDE` to the folder containing `FML`, normally the absolute path of the checkout's `HiCOLA` folder. |
| Build error: missing FFTW, GSL or Lua headers, or undefined symbols when linking | A library or its development headers are missing, or the build is pointed at the wrong ones. MPI builds need the MPI version of FFTW as well as MPI itself. |
| Build error mentioning OpenMP (`omp.h`, `-fopenmp`) | The compiler does not support OpenMP. Use one that does, or build with `USE_OMP=false`; run `make clean` before rebuilding. |
| The backend stops reporting a missing parameter | Every key the selected modes read must be in the Lua file. Keep all of the template's keys; `ReadParameters.h` lists what is read. |
| The run is killed or runs out of memory | Start with the small settings in [Run the simulation](backend.md#run-the-simulation). Memory grows with the cube of the particle and mesh counts. |
| The power spectrum or background looks wrong | Check that the frontend and backend cosmologies match, that `ic_input_redshift` matches the input spectrum, the `ic_use_gravity_model_GR` and `ic_sigma8_normalization` settings, and that the frontend tables cover the backend's starting redshift. |

## Getting help

If your problem is not listed here, or for further assistance, check the [issue tracker](https://github.com/Hi-COLACode/Hi-COLA/issues) and open a new issue if it is not already reported. Include the source revision, a minimal input file that reproduces the problem (it need not be your research model), the exact command and working directory, environment, and the relevant part of the log. For more complicated problems, contact the Hi-COLA team at [team.hicola@gmail.com](mailto:team.hicola@gmail.com).
