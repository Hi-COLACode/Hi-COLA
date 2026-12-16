# Plotting tools

The package installs four commands, one for each kind of output file. Each takes the files it plots, one argument per run, so several runs can be compared in one figure. The examples on each tool's page use the output of the [example simulations](examples.md#run-the-examples) in `example-output/`; [Example simulations](examples.md#plots) shows a figure from each command.

| Command | Plots |
| --- | --- |
| [`hicola_plot_frontend`](plotting-frontend.md) | Frontend tables |
| [`hicola_plot_pofk`](plotting-pofk.md) | Power spectrum |
| [`hicola_plot_background`](plotting-background.md) | Background |
| [`hicola_plot_growth`](plotting-growth.md) | Growth |

```{toctree}
:maxdepth: 1
:hidden:

plotting-frontend
plotting-pofk
plotting-background
plotting-growth
```

## Options for all tools

These apply to every tool unless they name one.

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
