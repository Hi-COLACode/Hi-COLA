# Plotting tools

The packages install four commands. Each takes the files it plots, one argument per run, so several runs can be compared in one figure:

| Command | Each run is | Plots |
| --- | --- | --- |
| `hicola_plot_frontend` | `<model>_*_expansion.txt:<model>_*_force.txt`, the two files joined by a colon | $E$, $E'/E$, screening coefficient, coupling, $G_{G_4}/G_N$ |
| `hicola_plot_pofk` | its `pofk_*_z<z>.txt` files as a quoted wildcard | $P(k)$ at each output redshift |
| `hicola_plot_background` | its `cosmology_*.txt` | $H/H_0$, $d\ln H/d\ln a$, density fractions |
| `hicola_plot_growth` | its `gravitymodel_*_k<k>.txt` files as a quoted wildcard | $D_1$ and $G_{\mathrm{eff}}/G$ at each $k$ |

```sh
hicola_plot_pofk "example-output/cubic_galileon/output/pofk_*_z*.txt" \
    --reference "example-output/gr/output/pofk_*_z*.txt" \
    --redshifts 0 1 --out figures/pofk-cubic.pdf
```

Quote each wildcard so the tool expands it: the run stays one argument, and the same command works in Windows shells, which do not expand wildcards. An unquoted wildcard that the shell has expanded into one folder's files is refused with a reminder to quote it. The redshift or $k$ of each `pofk` or `gravitymodel` file is read from the end of its name, and two files at the same redshift or $k$ in one run stop the tool rather than being mixed. A file without the columns a tool plots stops it with an error naming the file. Give the inputs before any option that takes a list (`--reference`, `--redshifts`, `--wavenumbers`, `--label`).

## Comparing runs

`--reference` takes the same files from a second run, for example GR. For the frontend it takes one `EXPANSION:FORCE` pair. The colon is found by checking which split leaves an existing file on each side, so Windows paths with drive letters work. Each figure then overlays the run (solid) and the reference (dashed) and adds ratio panels, such as the boost $P/P_{\mathrm{ref}}$, with grey bands set by `--bands` (default ±1% and ±2.5%; none if given no values). Ratio panels share one $y$ range.

Several runs, for example one per value of a model parameter, are drawn in shades of blue, light to dark in the order given, against the dashed reference, with one ratio curve each; `--label` takes one name per run. For $P(k)$, a single run is drawn on one axis coloured by redshift (with the reference dashed and every boost in one panel below), while several runs get one panel per redshift. With several runs the background fraction panel uses line style for the component and colour for the run.

`--redshifts` and `--wavenumbers` choose which panels to draw. Runs with many outputs, such as lightcone runs, need a few chosen redshifts to keep the figure readable.

## Figure options

| Option | Effect |
| --- | --- |
| `--out` | Figure file, for example `figures/pofk-cubic.pdf`; its ending (`.png`, `.pdf`, `.svg`) sets the format. A folder instead saves `<tool>.<format>` there. Default: `plots/` in the current folder |
| `--format` | Format when `--out` is a folder (default `png`) |
| `--label`, `--reference-label` | `hicola_plot_background` and `hicola_plot_frontend` take one `--label` per run. Names in legends, titles and ratio axes; mathtext works, for example `'$\Lambda$CDM'`. Default: the folder holding the files, or for the frontend the expansion file name |
| `--no-title` | Leave out the figure title, for figures with a caption |
| `--a-range MIN [MAX]` | Background, growth and frontend only: plot scale factors from MIN to MAX, or to today ($a = 1$) without MAX; for example `1e-3` leaves out early times a table does not describe |

Figures are saved at 300 dpi. The legend sits in a spare panel of the grid, or inside the first panel. No window is opened.

[Example simulations](examples.md#results) shows a figure from each command.
