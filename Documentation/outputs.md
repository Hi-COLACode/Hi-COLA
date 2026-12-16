# Outputs

## Frontend tables

The Horndeski generator writes headerless ASCII tables (`%.4e`), starting at $a=1$ and running back to the earliest epoch:

| File | Columns |
| --- | --- |
| `*_expansion.txt` | $a$, $E=H/H_0$, $E'/E=d\ln H/d\ln a$ |
| `*_force.txt` | $a$, $\chi/\delta$, coupling $\beta$, $G_{G_4}/G_N$ |
| `*_full.txt` | $a$, $E$, $E'/E$, $\phi$, $\phi'$, $\Omega_m$, $\Omega_r$, $\Omega_\phi$, $\Omega_\Lambda$ (diagnostic only) |

The `HiCOLA` gravity model splines both tables against $a$ and uses $G_{\mathrm{eff}}/G_N=1+\beta$. The K-mouflage and DGP generators write three-column force tables, which the `kmouflage` gravity model reads. A quick structural check:

```python
import numpy as np
e = np.loadtxt("Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_expansion.txt")
f = np.loadtxt("Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_force.txt")
assert e.shape[1] == 3 and f.shape[1] == 4 and np.isfinite(e).all() and np.isfinite(f).all()
assert np.array_equal(e[:, 0], f[:, 0]) and (np.diff(e[:, 0]) < 0).all()
assert np.isclose(e[0, 0], 1) and np.isclose(e[0, 1], 1, rtol=1e-4)
assert e[-1, 0] <= 1 / (1 + 49)   # covers the backend's initial redshift
```

This does not show the solution is physically correct; compare with independent calculations and vary the resolution.

## Backend files

`output_folder`, `simulation_name`, and `output_redshifts` set where, what, and when. Snapshots use `output_particles` and `output_fileformat` (`GADGET` or `FML`); power spectra, halos, multipoles, and bispectra have their own toggles. Check each file's header.

**`cosmology_<name>.txt`** has nine columns, named in its header:

| Column | Header | Contents |
| --- | --- | --- |
| 1 | `a` | Scale factor $a$ |
| 2 | `H/H0` | $H/H_0$ |
| 3 | `dlogH/dloga` | $d\ln H/d\ln a$ |
| 4 | `OmegaM` | Matter density $\Omega_m$ |
| 5 | `OmegaR` | Photon radiation density |
| 6 | `OmegaNu` | Neutrino density, treating neutrinos as massless |
| 7 | `OmegaMNu` | Massive-neutrino density |
| 8 | `OmegaNu_exact` | Neutrino density, computed exactly |
| 9 | `OmegaLambda` | Legacy dark-energy column |

Columns 6 to 8 describe the neutrinos in different ways and can usually be ignored. With `cosmology_OmegaMNu = 0.0`, column 7 is zero and columns 6 and 8 are equal. Column 9 is not the scalar's density; total dark energy is $1-\Omega_m-\Omega_r$.

**`gravitymodel_<name>_k<k>.txt`** has one row per scale factor at that $k$. Its header names the columns: $a$, $G_{\mathrm{eff}}/G_N$, $G_{G_4}/G_N$, the growth factors $D_1$, $D_1$ for massive neutrinos, $D_2$, $D_{3a}$ and $D_{3b}$, and the LPT source terms. [GravityModel::output](repo:HiCOLA/FML/COLASolver/src/GravityModel.h) writes them.

**`pofk*_z*.txt`** contains $k$ in h/Mpc, then the simulated $P(k)$, the linear-theory $P(k)$ and a non-linear prediction $P_{\mathrm{NL}}(k)$, all in $(\mathrm{Mpc}/h)^3$. `pofk_<name>_cb_z<z>.txt` is for cold dark matter and baryons, and `pofk_<name>_total_z<z>.txt`, written when there are massive neutrinos, is for all matter. The header field `ShotnoiseSubtracted` follows `pofk_subtract_shotnoise`, which the template sets to true.
