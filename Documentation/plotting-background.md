# Background

`hicola_plot_background` plots $H/H_0$, $d\ln H/d\ln a$ and the density fractions. Each run is its `cosmology_*.txt` file:

```sh
hicola_plot_background example-output/cubic_galileon/output/cosmology_cubic_galileon.txt \
    --reference example-output/gr/output/cosmology_gr.txt --out figures/background.png
```

With several runs, the density-fraction panel uses line style for the component and colour for the run.

## Layouts

These figures are from the [full-resolution simulations](plotting.md#example-figures). Run names are shortened in the commands.

### One run against a reference

```sh
hicola_plot_background cuGal_f1p0/cosmology_cuGal_f1p0.txt \
    --label '$f_\phi = 1.0$' \
    --reference LCDM/cosmology_LCDM.txt --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --out background-f1p0.png
```

```{figure} images/plotting/background-f1p0.png
:alt: Background of the cubic Galileon with $f_\phi=1.0$ against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon with $f_\phi=1.0$ (solid) against ΛCDM (dashed).
```

### Several runs against a reference

```sh
hicola_plot_background cuGal_f0p2/cosmology_cuGal_f0p2.txt \
    cuGal_f0p4/cosmology_cuGal_f0p4.txt \
    cuGal_f0p6/cosmology_cuGal_f0p6.txt \
    cuGal_f0p8/cosmology_cuGal_f0p8.txt \
    cuGal_f1p0/cosmology_cuGal_f1p0.txt \
    --label '$f_\phi = 0.2$' '$f_\phi = 0.4$' '$f_\phi = 0.6$' '$f_\phi = 0.8$' '$f_\phi = 1.0$' \
    --reference LCDM/cosmology_LCDM.txt --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --bands 0.05 0.1 --out background-all.png
```

```{figure} images/plotting/background-all.png
:alt: Background of the cubic Galileon for five values of f_phi against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon for $f_\phi=0.2$ to $1.0$, light to dark, against ΛCDM, with ±5% and ±10% bands.
```

### One run without a reference

```sh
hicola_plot_background LCDM/cosmology_LCDM.txt --label '$\Lambda$CDM' \
    --a-range 1e-3 --out background-lcdm.png
```

```{figure} images/plotting/background-lcdm.png
:alt: Background of a single run, without a reference
:width: 100%

ΛCDM on its own.
```

### Late times only

```sh
hicola_plot_background cuGal_f0p2/cosmology_cuGal_f0p2.txt \
    cuGal_f0p4/cosmology_cuGal_f0p4.txt \
    cuGal_f0p6/cosmology_cuGal_f0p6.txt \
    cuGal_f0p8/cosmology_cuGal_f0p8.txt \
    cuGal_f1p0/cosmology_cuGal_f1p0.txt \
    --label '$f_\phi = 0.2$' '$f_\phi = 0.4$' '$f_\phi = 0.6$' '$f_\phi = 0.8$' '$f_\phi = 1.0$' \
    --reference LCDM/cosmology_LCDM.txt --reference-label '$\Lambda$CDM' \
    --a-range 0.1 --bands 0.05 0.1 --out background-all-late.png
```

```{figure} images/plotting/background-all-late.png
:alt: Background of the cubic Galileon runs against ΛCDM from a = 0.1 to today
:width: 100%

As above, from $a=0.1$ ($z=9$) to today, where the runs differ from ΛCDM. `--a-range` sets the range.
```

## From the example simulations

The same tool on the small [example simulations](examples.md). This figure is redrawn on every documentation build with the current plotting tools, so its style may differ from the fixed figures above:

```{include} _generated/background.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
