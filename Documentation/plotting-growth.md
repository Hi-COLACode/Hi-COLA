# Growth

`hicola_plot_growth` plots $D_1$ and $G_{\mathrm{eff}}/G$ at each $k$. Each run is its `gravitymodel_*_k<k>.txt` files as a quoted wildcard:

```sh
hicola_plot_growth "example-output/cubic_galileon/output/gravitymodel_*_k*.txt" \
    --reference "example-output/gr/output/gravitymodel_*_k*.txt" \
    --wavenumbers 0.1 1 --out figures/growth.png
```

`--wavenumbers` chooses which $k$ values, in h/Mpc, to draw (default: all).

## Example

From the small [example simulations](examples.md), redrawn on every documentation build:

```{include} _generated/growth.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
