# Power spectrum

`hicola_plot_pofk` plots $P(k)$ at each output redshift. Each run is its `pofk_*_z<z>.txt` files as a quoted wildcard:

```sh
hicola_plot_pofk "example-output/cubic_galileon/output/pofk_*_z*.txt" \
    --reference "example-output/gr/output/pofk_*_z*.txt" \
    --redshifts 0 1 --out figures/pofk-cubic.pdf
```

`--redshifts` chooses which redshifts to draw (default: all those every run has). Runs with many outputs, such as lightcone runs, need a few chosen redshifts to keep the figure readable. A single run is drawn on one axis coloured by redshift, with every boost $P/P_{\mathrm{ref}}$ in one panel below; several runs get one panel per redshift.

## Layouts

These figures are from the [full-resolution simulations](plotting.md#example-figures). Run names are shortened in the commands.

### One run against a reference

```sh
hicola_plot_pofk "cuGal_f1p0/pofk_cuGal_f1p0_cb_z*.txt" \
    --label '$f_\phi = 1.0$' \
    --reference "LCDM/pofk_LCDM_cb_z*.txt" --reference-label '$\Lambda$CDM' \
    --redshifts 0 0.5 1 2 --out pofk-f1p0.png
```

```{figure} images/plotting/pofk-f1p0.png
:alt: Power spectrum of the cubic Galileon with $f_\phi=1.0$ against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon with $f_\phi=1.0$ (solid) against ΛCDM (dashed).
```

### Several runs against a reference

```sh
hicola_plot_pofk "cuGal_f0p2/pofk_cuGal_f0p2_cb_z*.txt" \
    "cuGal_f0p4/pofk_cuGal_f0p4_cb_z*.txt" \
    "cuGal_f0p6/pofk_cuGal_f0p6_cb_z*.txt" \
    "cuGal_f0p8/pofk_cuGal_f0p8_cb_z*.txt" \
    "cuGal_f1p0/pofk_cuGal_f1p0_cb_z*.txt" \
    --label '$f_\phi = 0.2$' '$f_\phi = 0.4$' '$f_\phi = 0.6$' '$f_\phi = 0.8$' '$f_\phi = 1.0$' \
    --reference "LCDM/pofk_LCDM_cb_z*.txt" --reference-label '$\Lambda$CDM' \
    --redshifts 0 0.5 1 2 --bands 0.05 0.1 --out pofk-all.png
```

```{figure} images/plotting/pofk-all.png
:alt: Power spectrum of the cubic Galileon for five values of f_phi against ΛCDM, with ratio panels
:width: 100%

The cubic Galileon for $f_\phi=0.2$ to $1.0$, light to dark, against ΛCDM, with ±5% and ±10% bands.
```

### One run without a reference

```sh
hicola_plot_pofk "LCDM/pofk_LCDM_cb_z*.txt" --label '$\Lambda$CDM' \
    --redshifts 0 0.5 1 2 --out pofk-lcdm.png
```

```{figure} images/plotting/pofk-lcdm.png
:alt: Power spectrum of a single run, without a reference
:width: 100%

ΛCDM on its own.
```

### Many redshifts

```sh
hicola_plot_pofk "LCDM/pofk_LCDM_cb_z*.txt" --label '$\Lambda$CDM' \
    --redshifts 0 1 2.918 6.245 15.696 47 --out pofk-lcdm-history.png
```

```{figure} images/plotting/pofk-lcdm-history.png
:alt: ΛCDM power spectrum at six redshifts from 47 to 0
:width: 100%

ΛCDM from the initial conditions at $z=47$ to today. `--redshifts` picks the outputs to draw.
```

## From the example simulations

The same tool on the small [example simulations](examples.md). This figure is redrawn on every documentation build with the current plotting tools, so its style may differ from the fixed figures above:

```{include} _generated/pofk.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
