# Background

`hicola_plot_background` plots $H/H_0$, $d\ln H/d\ln a$ and the density fractions. Each run is its `cosmology_*.txt` file:

```sh
hicola_plot_background example-output/cubic_galileon/output/cosmology_cubic_galileon.txt \
    --reference example-output/gr/output/cosmology_gr.txt --out figures/background.png
```

With several runs, the density-fraction panel uses line style for the component and colour for the run.

## Example

From the small [example simulations](examples.md), redrawn on every documentation build:

```{include} _generated/background.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
