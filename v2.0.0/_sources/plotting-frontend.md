# Frontend tables

`hicola_plot_frontend` plots $E$, $E'/E$, the screening coefficient, the coupling and $G_{G_4}/G_N$ from the frontend's tables. Each run is its expansion and force files joined by a colon:

```sh
hicola_plot_frontend Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_expansion.txt:Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_force.txt \
    --out figures/frontend.png
```

`--reference` takes one `EXPANSION:FORCE` pair. The colon is found by checking which split leaves an existing file on each side, so Windows paths with drive letters work.

## Layouts

These figures are from the [full-resolution simulations](plotting.md#example-figures). Run names are shortened in the commands.

### One run against a reference

```sh
hicola_plot_frontend cuGal_f1p0_Planck_expansion.txt:cuGal_f1p0_Planck_force.txt \
    --label '$f_\phi = 1.0$' \
    --reference cuGal_f0p0_Planck_expansion.txt:cuGal_f0p0_Planck_force.txt --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --out frontend-f1p0.png
```

```{figure} images/plotting/frontend-f1p0.png
:alt: Frontend tables of the cubic Galileon with $f_\phi=1.0$ against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon with $f_\phi=1.0$ (solid) against ΛCDM (dashed).
```

### Several runs against a reference

```sh
hicola_plot_frontend cuGal_f0p2_Planck_expansion.txt:cuGal_f0p2_Planck_force.txt \
    cuGal_f0p4_Planck_expansion.txt:cuGal_f0p4_Planck_force.txt \
    cuGal_f0p6_Planck_expansion.txt:cuGal_f0p6_Planck_force.txt \
    cuGal_f0p8_Planck_expansion.txt:cuGal_f0p8_Planck_force.txt \
    cuGal_f1p0_Planck_expansion.txt:cuGal_f1p0_Planck_force.txt \
    --label '$f_\phi = 0.2$' '$f_\phi = 0.4$' '$f_\phi = 0.6$' '$f_\phi = 0.8$' '$f_\phi = 1.0$' \
    --reference cuGal_f0p0_Planck_expansion.txt:cuGal_f0p0_Planck_force.txt --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --bands 0.05 0.1 --out frontend-all.png
```

```{figure} images/plotting/frontend-all.png
:alt: Frontend tables of the cubic Galileon for five values of f_phi against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon for $f_\phi=0.2$ to $1.0$, light to dark, against ΛCDM, with ±5% and ±10% bands.
```

### One run without a reference

```sh
hicola_plot_frontend cuGal_f1p0_Planck_expansion.txt:cuGal_f1p0_Planck_force.txt --label '$f_\phi = 1.0$' \
    --a-range 1e-3 --out frontend-f1p0-alone.png
```

```{figure} images/plotting/frontend-f1p0-alone.png
:alt: Frontend tables of a single run, without a reference
:width: 100%

The cubic Galileon with $f_\phi=1.0$ on its own.
```

## From the example simulations

The same tool on the small [example simulations](examples.md). This figure is redrawn on every documentation build with the current plotting tools, so its style may differ from the fixed figures above:

```{include} _generated/frontend.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
