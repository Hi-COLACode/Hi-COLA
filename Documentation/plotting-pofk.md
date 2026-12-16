# Power spectrum

`hicola_plot_pofk` plots $P(k)$ at each output redshift. Each run is its `pofk_*_z<z>.txt` files as a quoted wildcard:

```sh
hicola_plot_pofk "example-output/cubic_galileon/output/pofk_*_z*.txt" \
    --reference "example-output/gr/output/pofk_*_z*.txt" \
    --redshifts 0 1 --out figures/pofk-cubic.pdf
```

`--redshifts` chooses which redshifts to draw (default: all those every run has). Runs with many outputs, such as lightcone runs, need a few chosen redshifts to keep the figure readable. A single run is drawn on one axis coloured by redshift, with every boost $P/P_{\mathrm{ref}}$ in one panel below; several runs get one panel per redshift.

## Example

From the small [example simulations](examples.md), redrawn on every documentation build:

```{include} _generated/pofk.md
```

The input rules, reference comparisons and figure options shared by all the tools are in [Options for all tools](plotting.md#options-for-all-tools).
