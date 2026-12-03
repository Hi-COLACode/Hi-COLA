# Plotting tools

The packages install four commands, each taking the folder holding its input files:

| Command | Reads | Plots |
| --- | --- | --- |
| `hicola_plot_frontend` | `*_expansion.txt`, `*_force.txt` | $E$, $E'/E$, screening coefficient, coupling, $G_{G_4}/G_N$ |
| `hicola_plot_pofk` | `pofk*_z*.txt` | $P(k)$ at each output redshift |
| `hicola_plot_background` | `cosmology_*.txt` | $H/H_0$, $d\ln H/d\ln a$, density fractions |
| `hicola_plot_growth` | `gravitymodel_*_k*.txt` | $D_1$ and $G_{\mathrm{eff}}/G$ at each $k$ |

```sh
hicola_plot_pofk example-output/cubic_galileon/output --reference example-output/gr/output
```

`--reference` overlays a second run and adds ratio panels with bands set by `--bands` (default ±1% and ±2.5%; none if given no values). `--redshifts` and `--wavenumbers` select panels; `--label`, `--reference-label`, `--out`, and `--format` (png, pdf, svg) control the figure. Figures are saved to `plots/` beside an `output` folder; no window is opened.

[Example simulations](examples.md#results) shows a figure from each command.
