"""Arguments, style, table reading and ratio bands shared by the hicola_plot_* tools."""
import argparse
import glob
import os
from contextlib import contextmanager
import logging
from pathlib import Path
import re

import numpy as np

# Categorical colours, assigned in this order; the first two also mark run and reference.
COLORS = ('tab:blue', 'tab:orange', 'tab:green', 'tab:purple', 'tab:brown', 'tab:pink', 'tab:olive', 'tab:cyan')
RUN_COLOR, REFERENCE_COLOR = COLORS[:2]
INK = '#52514e'
# Inner (narrower) band is darker, as in the Hi-COLA papers' grey accuracy bands.
BAND_COLORS = ('#c9c8c3', '#e6e5e1')
MAX_BANDS = 2
FORMATS = ('png', 'pdf', 'svg')
DEFAULT_BANDS = (0.01, 0.025)


def parser(description, several_runs=False):
    """Return a parser with the options shared by every tool; each tool adds its own inputs.

    With ``several_runs``, --label takes one name per run.
    """
    tool = argparse.ArgumentParser(description=description)
    tool.add_argument('--bands', type=float, nargs='*', default=list(DEFAULT_BANDS), metavar='FRACTION',
                      help=f'Up to {MAX_BANDS} fractional bands drawn around a ratio of 1 '
                           '(default: 0.01 0.025, i.e. ±1%% and ±2.5%%); give no values for none')
    if several_runs:
        tool.add_argument('--label', nargs='+', metavar='LABEL',
                          help='One name per run, in the order of the input files '
                               '(default: from each input file\'s folder)')
    else:
        tool.add_argument('--label', help='Run name used in titles (default: from the input file names or folder)')
    tool.add_argument('--reference-label', help='Reference name used in labels (default: as for --label)')
    tool.add_argument('--out', type=Path, default=Path('plots'),
                      help='Figure file, for example figures/pofk-f1p0.pdf, whose ending sets the format; '
                           'or a folder for <tool>.<format> (default: plots/ in the current folder)')
    tool.add_argument('--format', choices=FORMATS,
                      help='Format when --out is a folder (default: png)')
    tool.add_argument('--title', action=argparse.BooleanOptionalAction, default=True,
                      help='Draw a title above the figure (default: yes; use --no-title when a caption describes it)')
    return tool


def parse(tool, argv=None):
    args = tool.parse_args(argv)
    if len(args.bands) > MAX_BANDS:
        tool.error(f'--bands accepts at most {MAX_BANDS} values')
    if any(band <= 0 for band in args.bands):
        tool.error('--bands values must be positive fractions, for example 0.01')
    args.bands = sorted(args.bands)
    ending = args.out.suffix.lower().lstrip('.')
    if ending in FORMATS:
        if args.format not in (None, ending):
            tool.error(f'--format {args.format} does not match --out {args.out}')
        args.format = ending
    elif ending:
        tool.error(f'--out {args.out} must end in one of {", ".join("." + f for f in FORMATS)}, '
                   'or be a folder')
    else:
        args.format = args.format or 'png'
    logging.debug('Plot arguments: %s', args)
    return args


def run_name(path):
    """Name a run after the folder holding its file, skipping a trailing 'output' folder."""
    folder = Path(path).resolve().parent
    return folder.parent.name if folder.name == 'output' else folder.name


def existing(path, tool):
    """Return ``path``, or stop with an error if it is not a file."""
    if not Path(path).is_file():
        tool.error(f'{path} is not a file')
    return Path(path)


def checked_table(path, tool, required):
    """Read a headed table, stopping with an error if it lacks a column the tool plots."""
    table = read_table(existing(path, tool))
    missing = [name for name in required if name not in table]
    if missing:
        tool.error(f'{path} has no {", ".join(missing)} column; is it the right file?')
    return table


WILDCARDS = '*?['


def expand(text, tool, option):
    """The files one argument names: a file, or a wildcard the tool expands itself.

    Expanding here rather than in the shell keeps one argument per run, and works in
    Windows shells, which pass wildcards through unexpanded.
    """
    text = os.path.expanduser(str(text))
    if not any(char in text for char in WILDCARDS):
        return [existing(text, tool)]
    paths = sorted(Path(path) for path in glob.glob(text))
    if not paths:
        tool.error(f'{text} in {option} matches no files')
    return paths


def runs_of(arguments, pattern, tool):
    """Expand each input argument into the files of one run.

    A wildcard the shell expanded (because it was not quoted) arrives as many single
    files from one folder at different redshifts or k; that is refused, since each
    would otherwise be taken for a separate run.
    """
    runs = [expand(text, tool, 'the input') for text in arguments]
    literal = [text for text in arguments if not any(char in str(text) for char in WILDCARDS)]
    if len(runs) > 1 and len(literal) == len(arguments):
        folders = {}
        for text in literal:
            match = pattern.search(Path(text).name)
            folders.setdefault(Path(text).resolve().parent, set()).add(match[1] if match else text)
        if any(len(values) > 1 for values in folders.values()):
            tool.error('Several files from one folder were given as separate runs; quote each run\'s '
                       'wildcard, for example "run/pofk_*_z*.txt", so the tool expands it')
    return runs


def reference_files(arguments, tool):
    """The reference run's files: its arguments, expanded, together form one run."""
    return [path for text in arguments for path in expand(text, tool, '--reference')]


def run_labels(tool, args, runs):
    """One label per run: from --label, else each run's folder name."""
    labels = args.label or [run_name(files[0]) for files in runs]
    if len(labels) != len(runs):
        tool.error(f'--label gives {len(labels)} names for {len(runs)} runs')
    return labels


def legend(axis, labels, colors, args, reference=True, spare=False, extra=(), bands=None):
    """A legend naming the runs, the dashed reference and the ratio bands.

    ``extra`` handles go before the bands, which are listed when there is a reference
    unless ``bands`` says otherwise. The legend goes in ``axis``: an otherwise empty
    panel when ``spare``, else a data panel.
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Line2D([], [], color=color, label=label) for label, color in zip(labels, colors)]
    if reference:
        handles.append(Line2D([], [], color=REFERENCE_COLOR, ls='--', label=args.reference_label))
    handles += list(extra)
    if reference if bands is None else bands:
        handles += [Patch(color=color, label=f'±{100*band:g}%') for band, color in zip(args.bands, BAND_COLORS)]
    if spare:
        axis.set_visible(True)
        axis.set_axis_off()
        axis.legend(handles=handles, loc='center')
    else:
        axis.legend(handles=handles, loc='best')


def keyed(paths, pattern, tool, option):
    """Map the value each file name ends with (a redshift or wavenumber) to its file.

    ``pattern`` captures that value from the file name. Two files with the same value
    would be the same table from different runs, so they are refused.
    """
    found = {}
    for path in paths:
        path = existing(path, tool)
        match = pattern.search(path.name)
        if not match:
            tool.error(f'{path.name} in {option} is not a file this tool reads')
        if match[1] in found:
            tool.error(f'{path.name} and {found[match[1]].name} in {option} are the same table')
        found[match[1]] = path
    logging.debug('Files in %s: %s', option, found)
    return found


def pyplot():
    # The tools only write files, so they never need an interactive backend.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


@contextmanager
def style():
    """Apply the shared Hi-COLA figure style inside the block only."""
    plt = pyplot()
    from cycler import cycler
    with plt.rc_context({
            'axes.prop_cycle': cycler(color=COLORS), 'axes.grid': True, 'grid.alpha': .2, 'grid.linewidth': .6,
            'axes.titlesize': 'medium', 'axes.labelsize': 'medium', 'font.size': 11,
            'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
            'legend.fontsize': 'medium', 'legend.frameon': False, 'lines.linewidth': 1.6,
            'figure.dpi': 110, 'figure.constrained_layout.use': True, 'savefig.dpi': 300}):
        yield plt


def sequential(count):
    """Colours on one hue, light to dark, for an ordered quantity such as redshift or k."""
    return pyplot().get_cmap('Blues')(np.linspace(.4, 1, count)) if count else []


def read_table(path, names=None):
    """Read a whitespace table, naming columns from a '#' header or from ``names``.

    Returns a dict mapping column name to values, in file order.
    """
    data = np.loadtxt(path, ndmin=2)
    if data.size == 0:
        raise ValueError(f'Empty table: {path}')
    labels = list(names or [])
    if not labels:
        with open(path) as stream:
            header = stream.readline()
        if header.startswith('#'):
            # Power spectrum headers end in a 'ShotnoiseSubtracted = true' flag;
            # '(unit)' tokens belong to the preceding name.
            for token in re.sub(r'\S+\s*=.*$', '', header[1:]).split():
                if token.startswith('(') and labels:
                    labels[-1] += f' {token}'
                else:
                    labels.append(token)
    if len(labels) < data.shape[1]:
        labels += [f'column {column}' for column in range(len(labels), data.shape[1])]
    return dict(zip(labels, data.T))


def log_if_wide(axis, values, which='y'):
    """Use a log axis for positive quantities spanning two decades or more."""
    values = np.asarray(values, dtype=float)
    positive = values[values > 0]
    if positive.size == values.size and positive.size and positive.max()/positive.min() >= 100:
        (axis.set_yscale if which == 'y' else axis.set_xscale)('log')


def ratio_axis(axis, bands, label):
    """Prepare a ratio panel: a line at 1 and up to two fractional bands around it."""
    # Widest band first, so the narrower, darker band is drawn on top of it.
    for band, color in zip(reversed(bands), reversed(BAND_COLORS[:len(bands)])):
        axis.axhspan(1-band, 1+band, color=color, lw=0, zorder=0)
    axis.axhline(1, color=INK, lw=1, zorder=1)
    axis.set_ylabel(label)


def overlay(axis, method, x, y, reference_x, reference_y):
    """Draw this run (solid) and the reference run (dashed) on one axis."""
    getattr(axis, method)(x, y, color=RUN_COLOR)
    getattr(axis, method)(reference_x, reference_y, color=REFERENCE_COLOR, ls='--')


def comparison_legend(axis, args, spare=False, runs=None):
    """A legend naming the runs, the reference and the ratio bands.

    ``runs`` lists (label, colour) for figures with several runs; by default the one run
    is args.label in the run colour. The legend goes in ``axis``: an otherwise empty
    panel when ``spare``, else the first data panel.
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    runs = runs or [(args.label, RUN_COLOR)]
    handles = [Line2D([], [], color=color, label=label) for label, color in runs]
    handles.append(Line2D([], [], color=REFERENCE_COLOR, ls='--', label=args.reference_label))
    handles += [Patch(color=color, label=f'±{100*band:g}%') for band, color in zip(args.bands, BAND_COLORS)]
    if spare:
        axis.set_visible(True)
        axis.set_axis_off()
        axis.legend(handles=handles, loc='center')
    else:
        axis.legend(handles=handles, loc='best')


def title(figure, args, text):
    """Draw the figure title unless --no-title was given."""
    if args.title:
        figure.suptitle(text)


def match_ylims(axes):
    """Give ratio panels one y range, so the size of a deviation reads the same in every panel."""
    low = min(axis.get_ylim()[0] for axis in axes)
    high = max(axis.get_ylim()[1] for axis in axes)
    for axis in axes:
        axis.set_ylim(low, high)


def subscript(label):
    """Mathtext for ``label`` as a subscript, for ratio axes such as P / P_ref.

    A label written in mathtext (for example $\\Lambda$CDM) keeps its maths; plain text
    is set upright, with underscores and other mathtext specials escaped.
    """
    parts = re.split(r'(\$[^$]*\$)', label)
    text = ''.join(part[1:-1] if part.startswith('$') and part.endswith('$') and len(part) > 1
                   else r'\mathrm{' + re.sub(r'([_#%&{}\\^~ ])', r'\\\1', part) + '}'
                   for part in parts if part)
    return '{' + text + '}'


def redshift(z):
    """Format a redshift from a file name, for example '0.500' as 'z = 0.5'."""
    return f'z = {float(z):g}'


def grid(plt, count, rows_per_cell, height_ratios, cell_size, max_columns=3):
    """Small multiples: ``count`` cells of ``rows_per_cell`` stacked panels, sharing x.

    Columns are balanced across rows (four cells make a 2 x 2 grid), so at most the
    last row has empty cells, which are hidden. Returns the figure, a list of
    per-cell lists of axes, the number of columns, and the axes of the empty cells.
    """
    rows = -(-count//max_columns)
    columns = -(-count//rows)
    figure, axes = plt.subplots(rows*rows_per_cell, columns, squeeze=False, sharex=True,
                                figsize=(cell_size[0]*columns, cell_size[1]*rows),
                                height_ratios=list(height_ratios)*rows)
    cells, spare = [], []
    for index in range(rows*columns):
        row, column = divmod(index, columns)
        cell = [axes[row*rows_per_cell+offset, column] for offset in range(rows_per_cell)]
        if index < count:
            cells.append(cell)
        else:
            for axis in cell:
                axis.set_visible(False)
            spare.append(cell)
    for index, cell in enumerate(cells):
        # x tick labels only where no cell sits below, so hidden cells leave none missing.
        if index+columns < count:
            for axis in cell:
                axis.tick_params(labelbottom=False)
        else:
            cell[-1].tick_params(labelbottom=True)
    return figure, cells, columns, spare


def interpolate_on(x, reference_x, reference_y):
    """Evaluate a reference column on another run's grid, interpolating in log x.

    Positive columns (H, E, D1, P) are interpolated in log y as well: they follow power
    laws in a or k, which linear interpolation between grid points would bend into a
    zig-zag in the ratio. Outside the reference's x range the result is NaN, so ratios
    are drawn only where both runs have data rather than against a reference held at
    its end values.
    """
    order = np.argsort(reference_x)
    log_x, reference_y = np.log(reference_x[order]), reference_y[order]
    if np.all(reference_y > 0):
        return np.exp(np.interp(np.log(x), log_x, np.log(reference_y), left=np.nan, right=np.nan))
    return np.interp(np.log(x), log_x, reference_y, left=np.nan, right=np.nan)


def add_a_range(tool):
    """Add --a-range to a tool that plots against the scale factor."""
    tool.add_argument('--a-range', type=float, nargs='+', metavar='A',
                      help='Only plot scale factors from MIN to MAX, given as "MIN MAX", or as "MIN" '
                           'for MIN to today (a = 1); for example 1e-3 leaves out early times a table '
                           'does not describe (default: all of each table up to today)')


def check_a_range(tool, args):
    if args.a_range is None:
        return
    if len(args.a_range) > 2:
        tool.error('--a-range takes MIN, or MIN and MAX')
    if len(args.a_range) == 1:
        args.a_range.append(1.)
    if not 0 < args.a_range[0] < args.a_range[1]:
        tool.error('--a-range needs 0 < MIN < MAX (MAX is 1 when only MIN is given)')


def within(table, a_range):
    """Keep rows whose scale factor lies in ``a_range`` (all rows when it is None)."""
    if a_range is None:
        return table
    keep = (table['a'] >= a_range[0]*(1-1e-12)) & (table['a'] <= a_range[1]*(1+1e-12))
    return {name: values[keep] for name, values in table.items()}


def up_to_today(table):
    """Keep rows with a <= 1; backend tables continue past today only for interpolation."""
    keep = table['a'] <= 1+1e-12
    return {name: values[keep] for name, values in table.items()}


def save(figure, args, name):
    """Save to --out when it names a file, else to <name>.<format> inside the --out folder."""
    path = args.out if args.out.suffix else args.out/f'{name}.{args.format}'
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path)
    print(path)
    return path
