# Growth

`hicola_plot_growth` plots $D_1$ and $G_{\mathrm{eff}}/G$ at each $k$. Each run is its `gravitymodel_*_k<k>.txt` files as a quoted wildcard:

```sh
hicola_plot_growth "example-output/cubic_galileon/output/gravitymodel_*_k*.txt" \
    --reference "example-output/gr/output/gravitymodel_*_k*.txt" \
    --wavenumbers 0.1 1 --out figures/growth.png
```

`--wavenumbers` chooses which $k$ values, in h/Mpc, to draw (default: all).

## Layouts

These figures are from the [full-resolution simulations](plotting.md#example-figures). Run names are shortened in the commands.

### One run against a reference

```sh
hicola_plot_growth "cuGal_f1p0/gravitymodel_cuGal_f1p0_k*.txt" \
    --label '$f_\phi = 1.0$' \
    --reference "LCDM/gravitymodel_LCDM_k*.txt" --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --out growth-f1p0.png
```

```{figure} images/plotting/growth-f1p0.png
:alt: Growth of the cubic Galileon with $f_\phi=1.0$ against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon with $f_\phi=1.0$ (solid) against ΛCDM (dashed).
```

### Several runs against a reference

```sh
hicola_plot_growth "cuGal_f0p2/gravitymodel_cuGal_f0p2_k*.txt" \
    "cuGal_f0p4/gravitymodel_cuGal_f0p4_k*.txt" \
    "cuGal_f0p6/gravitymodel_cuGal_f0p6_k*.txt" \
    "cuGal_f0p8/gravitymodel_cuGal_f0p8_k*.txt" \
    "cuGal_f1p0/gravitymodel_cuGal_f1p0_k*.txt" \
    --label '$f_\phi = 0.2$' '$f_\phi = 0.4$' '$f_\phi = 0.6$' '$f_\phi = 0.8$' '$f_\phi = 1.0$' \
    --reference "LCDM/gravitymodel_LCDM_k*.txt" --reference-label '$\Lambda$CDM' \
    --a-range 1e-3 --bands 0.05 0.1 --out growth-all.png
```

```{figure} images/plotting/growth-all.png
:alt: Growth of the cubic Galileon for five values of f_phi against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon for $f_\phi=0.2$ to $1.0$, light to dark, against ΛCDM, with ±5% and ±10% bands.
```

### One run without a reference

```sh
hicola_plot_growth "cuGal_f1p0/gravitymodel_cuGal_f1p0_k*.txt" --label '$f_\phi = 1.0$' \
    --a-range 1e-3 --out growth-f1p0-alone.png
```

```{figure} images/plotting/growth-f1p0-alone.png
:alt: Growth of a single run, without a reference
:width: 100%

The cubic Galileon with $f_\phi=1.0$ on its own.
```

## From the example simulations

The same tool on the small [example simulations](examples.md). This figure is redrawn on every documentation build with the current plotting tools, so its style may differ from the fixed figures above:

```{include} _generated/growth.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
