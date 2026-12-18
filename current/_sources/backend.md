# Backend configuration

The backend runs the N-body simulation. It reads one Lua parameter file that names the frontend tables, the initial matter power spectrum and the output folder, and sets the cosmology, resolution and screening. Copy the [Lua template](repo:HiCOLA/Parameter_files/Backend_parameter_files/Hi-COLA_params.lua) and edit the copy; it has placeholder paths and production-sized grids. The [example simulations](examples.md#run-the-examples) are smaller, complete alternatives.

```{note}
`all_parameters_must_be_in_file = true` makes every key read for the selected modes mandatory, so keep all of the template's keys, even ones you do not change.
```

## Inputs

These keys select the Hi-COLA background and force model and point the backend at its input and output files:

```lua
cosmology_model = "HiCOLA"
gravity_model = "HiCOLA"
HiCOLA_expansion_filename = "/path/model_cosmology_expansion.txt"
HiCOLA_preforce_filename = "/path/model_cosmology_force.txt"
ic_input_filename = "/path/matterpower.dat"
output_folder = "/path/run-output"
```

The two `HiCOLA_*` files are the frontend's expansion and force tables; their first column is the scale factor $a$, although the template's comments call it `k`.

The backend's own cosmology settings must describe the same universe as the frontend's numerical and cosmology file:

| Backend key | Frontend key |
| --- | --- |
| `cosmology_h` | `h` |
| `cosmology_Omegab` | `Omega_b0h2` divided by $h^2$ |
| `cosmology_OmegaCDM` | `Omega_c0h2` divided by $h^2$ |
| `cosmology_TCMB_kelvin`, `cosmology_Neffective` | Together set the radiation density, which should match `Omega_r0h2` |

The shipped frontend example uses WMAP values and the Lua template uses Planck values, so check these whenever you pair the two. Keep `cosmology_OmegaMNu = 0.0` (no massive neutrinos) and `cosmology_OmegaK = 0.0` (no curvature). The backend has no dark-energy key: it sets the dark-energy density to whatever remains, $1-\Omega_{m0}-\Omega_{r0}-\Omega_{K0}$.

## Initial conditions

The simulation starts from a matter power spectrum, which sets how much structure there is on each scale at the starting redshift. With `ic_type_of_input = "powerspectrum"`, the input file has one header line, then $k$ in h/Mpc and $P(k)$ in $(\mathrm{Mpc}/h)^3$ at redshift `ic_input_redshift`. The backend rescales it to the starting redshift `ic_initial_redshift` with its growth factor,

$$
P_{\mathrm{ini}}(k)=\left[\frac{D_1(k,a_{\mathrm{ini}})}{D_1(k,a_{\mathrm{input}})}\right]^2P_{\mathrm{input}}(k),
$$

using GR growth if `ic_use_gravity_model_GR = true`. `ic_sigma8_normalization` can also renormalise it.

```{warning}
Set `ic_input_redshift` to the redshift the file actually describes; otherwise the spectrum is rescaled from the wrong epoch.
```

Ideally the input is a linear spectrum computed for the same theory by an Einstein–Boltzmann code. Otherwise, a ΛCDM spectrum can be rescaled with the modified-gravity growth factor, $P^{\mathrm{MG}}(k,z_{\mathrm{ini}})=[D_1^{\mathrm{MG}}(k,z_{\mathrm{ini}})/D_1^{\Lambda\mathrm{CDM}}(k,z_{\mathrm{target}})]^2P^{\Lambda\mathrm{CDM}}(k,z_{\mathrm{target}})$, provided the two growth factors agree at early times. Transfer-function inputs (`transferfunction`, `transferinfofile`) are shown in the [solver examples](repo:HiCOLA/FML/COLASolver/examples/example_run_different_input).

To start from particles saved by another simulation instead of generating them, give a snapshot in the GADGET format (a standard N-body file format): set `ic_random_field_type = "read_particles"` and `ic_reconstruct_gadgetfilepath` to the file prefix (usually ending `/gadget`). The initial displacement fields are then reconstructed from the particles using `ic_reconstruct_assigment_method` (spelled so in the code), `ic_reconstruct_interlacing`, and `ic_reconstruct_smoothing_filter`; set `ic_nmesh` to the particle grid size.

Random initial conditions are reproducible from `ic_random_seed` and `ic_random_generator`; record both. Two runs with the same seed differ only in the physics, which is what you want when comparing a model with GR.

```{hint}
To reduce random scatter in a power spectrum, run a **fixed-and-paired** pair: keep the seed, set `ic_fix_amplitude = true`, run once with `ic_reverse_phases = false` and once with `true`, and average the two spectra. This lowers the scatter of the mean, but the pair cannot be used to estimate the spread you would see between independent random runs.
```

## Resolution

These settings decide the volume simulated and the smallest scales it resolves. The production values below are starting points from the cited [COLA accuracy study](references.md#cola-growth-and-simulation-choices), not optimal values:

| Setting | Production example | Meaning |
| --- | --- | --- |
| `simulation_boxsize` | 512 or 1024 | Side of the simulated cube in Mpc/h. |
| `particle_Npart_1D` | 512 or 1024 | Particles along each side; the total is its cube. |
| `force_nmesh` | `3 * particle_Npart_1D` | Grid cells per side for the force calculation: three per particle spacing. |
| `timestep_nsteps` | `{50}` | Number of time steps, with `timestep_scalefactor_spacing = "linear"`. |

Each particle stands for a mass of

$$
m_{\mathrm{part}}\simeq8.325\times10^{10}
\left(\frac{\Omega_{m0}}{0.3}\right)\left(\frac{L}{1000\,h^{-1}\mathrm{Mpc}}\right)^3
\left(\frac{1000}{N_{\mathrm{1D}}}\right)^3h^{-1}M_\odot .
$$

The box size limits the largest scales. The smallest reliable scales are limited by the number of time steps, the force cell size $L/N_{\mathrm{force}}$, the number of particles, and the approximations used for screening. Memory grows with the cube of the mesh and particle counts.

```{hint}
To find the range of $k$ you can trust, repeat a run with more particles, a finer force mesh or more time steps, and compare the power spectra. When comparing a model with GR, keep the seed, normalisation, box, meshes and output redshifts identical in both runs.
```

## Screening

Screening hides the extra force from modified gravity in dense regions, so the model still passes Solar System tests. `gravity_model_screening = true` turns on Hi-COLA's approximate screening, described on [the theory page](theory.md#modified-forces-and-expansion-in-hi-cola); `false` applies the unscreened (linear) extra force everywhere. It is tuned by `gravity_model_HiCOLA_smoothing_filter`, `gravity_model_HiCOLA_smoothing_scale_over_boxsize`, `gravity_model_screening_enforce_largescale_linear`, and `gravity_model_screening_linear_scale_hmpc` (in h/Mpc).

```{warning}
The screening approximation is calibrated per theory. Check it for each new theory, using the settings from that theory's [validation paper](references.md#hi-cola-applications-and-validation) where one exists.
```

The solver also supports other `gravity_model` values, each with its own screening settings in the template. All of them use `gravity_model_screening`, `gravity_model_screening_enforce_largescale_linear` and `gravity_model_screening_linear_scale_hmpc` as above:

| `gravity_model` | Model | Screening settings |
| --- | --- | --- |
| `"HiCOLA"` | Horndeski theory from the frontend tables | `gravity_model_HiCOLA_smoothing_filter`, `gravity_model_HiCOLA_smoothing_scale_over_boxsize` |
| `"Geff"` | Effective gravitational constant $G_{\mathrm{eff}}(a)/G$ read from a file | None; the extra force is linear |
| `"mbeta"` | Scalar field with mass $m(a)$ and coupling $\beta(a)$ | `gravity_model_screening_efficiency` scales the amount of screening |
| `"f(R)"` | Hu–Sawicky $f(R)$ | `gravity_model_screening_efficiency`; `gravity_model_fofr_exact_solution = true` solves the full equation instead (slow, for testing) |
| `"Symmetron"` | Symmetron | `gravity_model_screening_efficiency`; `gravity_model_symmetron_exact_solution = true` solves the full equation instead |
| `"DGP"` | DGP braneworld | `gravity_model_dgp_smoothing_filter`, `gravity_model_dgp_smoothing_scale_over_boxsize`; `gravity_model_dgp_exact_solution = true` solves the full equation instead |
| `"kmouflage"` | K-mouflage, from three-column force tables | The screening settings from its [paper](references.md#hi-cola-applications-and-validation) |
| `"GR"` | General relativity | None |

The exact solutions use a multigrid solver controlled by the `multigrid_*` keys.

Other settings are described in the [solver README](repo:HiCOLA/FML/COLASolver/README.md).

## Run the simulation

For a first check, reduce `particle_Npart_1D` to 16, the meshes to 32 and `timestep_nsteps` to `{5}`, and set `output_particles = false`. Create the output folder, then run the solver with MPI:

```sh
OMP_NUM_THREADS=1 mpiexec -n 2 HiCOLA/FML/COLASolver/nbody run.lua > run.log 2>&1
```

With the conda package or a native build, the solver can also be run from Python:

```python
from HiCOLA import backend
backend.run("run.lua", cwd="/path/to/simulation")
```

Relative Lua paths resolve from `cwd`. A failed run raises `subprocess.CalledProcessError`; `capture_output` and `timeout` are passed to `subprocess.run`. `backend.run` starts a single process; to use an MPI Makefile build, set `HICOLA_BACKEND_EXECUTABLE` and launch with `mpiexec` yourself. For ΛCDM and w0waCDM runs, the solver can also output a reference non-linear power spectrum from EuclidEmulator2, a fast emulator trained on simulations. It needs the file `EuclidEmulator2.dat`: the conda package and CMake build install it automatically, and a Makefile build reads it from the FML source folder, so keep that folder in place.

Check the exit status and `run.log`, then the [outputs](outputs.md). Save particles (`output_particles = true`, `output_redshifts`, `output_fileformat`) only when you need them later, for example to reuse exact initial conditions or build an external halo catalogue.
