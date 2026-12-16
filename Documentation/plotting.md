# Plotting tools

The package installs four commands, one for each kind of output file. Each takes the files it plots, one argument per run, so several runs can be compared in one figure. The examples below use the output of the [example simulations](examples.md#run-the-examples) in `example-output/`; [Example simulations](examples.md#plots) shows a figure from each command.

## Frontend tables

`hicola_plot_frontend` plots $E$, $E'/E$, the screening coefficient, the coupling and $G_{G_4}/G_N$ from the frontend's tables. Each run is its expansion and force files joined by a colon:

```sh
hicola_plot_frontend Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_expansion.txt:Hi-COLA_Output/cuGal_f0p2_14dp_WMAP_force.txt \
    --out figures/frontend.png
```

`--reference` takes one `EXPANSION:FORCE` pair. The colon is found by checking which split leaves an existing file on each side, so Windows paths with drive letters work.

## Power spectrum

`hicola_plot_pofk` plots $P(k)$ at each output redshift. Each run is its `pofk_*_z<z>.txt` files as a quoted wildcard:

```sh
hicola_plot_pofk "example-output/cubic_galileon/output/pofk_*_z*.txt" \
    --reference "example-output/gr/output/pofk_*_z*.txt" \
    --redshifts 0 1 --out figures/pofk-cubic.pdf
```

`--redshifts` chooses which redshifts to draw (default: all those every run has). Runs with many outputs, such as lightcone runs, need a few chosen redshifts to keep the figure readable. A single run is drawn on one axis coloured by redshift, with every boost $P/P_{\mathrm{ref}}$ in one panel below; several runs get one panel per redshift.

## Background

`hicola_plot_background` plots $H/H_0$, $d\ln H/d\ln a$ and the density fractions. Each run is its `cosmology_*.txt` file:

```sh
hicola_plot_background example-output/cubic_galileon/output/cosmology_cubic_galileon.txt \
    --reference example-output/gr/output/cosmology_gr.txt --out figures/background.png
```

With several runs, the density-fraction panel uses line style for the component and colour for the run.

## Growth

`hicola_plot_growth` plots $D_1$ and $G_{\mathrm{eff}}/G$ at each $k$. Each run is its `gravitymodel_*_k<k>.txt` files as a quoted wildcard:

```sh
hicola_plot_growth "example-output/cubic_galileon/output/gravitymodel_*_k*.txt" \
    --reference "example-output/gr/output/gravitymodel_*_k*.txt" \
    --wavenumbers 0.1 1 --out figures/growth.png
```

`--wavenumbers` chooses which $k$ values, in h/Mpc, to draw (default: all).

## Options for all tools

The rest of this page applies to every tool unless it names one.

### Input files

- `hicola_plot_pofk` and `hicola_plot_growth` take each run as a wildcard; quote it so the tool expands it. The run then stays one argument, and the same command works in Windows shells, which do not expand wildcards. An unquoted wildcard that the shell has expanded is refused with a reminder to quote it.
- Give the inputs before any option that takes a list (`--reference`, `--redshifts`, `--wavenumbers`, `--label`).
- The solver records the redshift of a `pofk` file and the $k$ of a `gravitymodel` file only in the file name, so those two tools read them from there. Keep the solver's file names; two files with the same redshift or $k$ in one run stop the tool rather than being mixed.
- A file without the columns a tool plots stops it with an error naming the file.

### Comparing runs

`--reference` takes the same kind of input from a second run, for example GR. Each figure then overlays the run (solid) and the reference (dashed) and adds ratio panels, with grey bands set by `--bands` (default ±1% and ±2.5%; none if given no values). Ratio panels share one $y$ range.

Several runs, for example one per value of a model parameter, are drawn in shades of blue, light to dark in the order given, against the dashed reference, with one ratio curve each.

### Figure options

| Option | Effect |
| --- | --- |
| `--out` | Figure file, for example `figures/pofk-cubic.pdf`; its ending (`.png`, `.pdf`, `.svg`) sets the format. A folder instead saves `<tool>.<format>` there. Default: `plots/` in the current folder |
| `--format` | Format when `--out` is a folder (default `png`) |
| `--label` | One name per run, used in legends, titles and ratio axes; mathtext works, for example `'$\Lambda$CDM'`. Default: the folder holding the files, or for the frontend the expansion file name |
| `--reference-label` | Name for the reference, with the same default |
| `--bands` | Fractional bands drawn around a ratio of 1 |
| `--no-title` | Leave out the figure title, for figures with a caption |
| `--a-range MIN [MAX]` | Background, growth and frontend only: plot scale factors from MIN to MAX, or to today ($a = 1$) without MAX; for example `1e-3` leaves out early times a table does not describe |

Figures are saved at 300 dpi. The legend sits in a spare panel of the grid, or inside the first panel.
