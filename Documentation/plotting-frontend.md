# Frontend tables

`hicola_plot_frontend` plots $E$, $E'/E$, the screening coefficient, the coupling and $G_{G_4}/G_N$ from the frontend's tables. Each run is its expansion and force files joined by a colon:

```sh
hicola_plot_frontend Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_expansion.txt:Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_force.txt \
    --out figures/frontend.png
```

`--reference` takes one `EXPANSION:FORCE` pair. The colon is found by checking which split leaves an existing file on each side, so Windows paths with drive letters work.

## Example

From the small [example simulations](examples.md), redrawn on every documentation build:

```{include} _generated/frontend.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
