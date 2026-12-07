"""hicola_plot_background: the expansion history and density fractions of one or more runs.

Reads the backend's cosmology_*.txt, one per run. With --reference, every panel overlays
the runs (solid) and the reference run (dashed), and a panel under H/H0 shows H/H_ref
with up to two fractional bands around 1. For one run, density fractions keep one colour
per component, so the run and reference differ by line style only. For several runs,
each run has one shade of blue, light to dark in input order, and the fraction panel
shows each run's matter fraction.
"""
from pathlib import Path
import sys

import numpy as np

from HiCOLA.Plotting import common

FRACTION_RANGE = (-.1, 1.1)
SUBSCRIPTS = {'M': 'm', 'R': 'r', 'Nu': '\\nu', 'MNu': 'm\\nu', 'Lambda': '\\Lambda'}


def table(path, tool, a_range=None):
    table = common.within(common.up_to_today(common.checked_table(path, tool, ('a', 'H/H0', 'dlogH/dloga'))), a_range)
    if not len(table['a']):
        tool.error(f'{path} has no rows in --a-range')
    return table


def fractions(table):
    # Constant-zero fractions (for example massless neutrinos) only add clutter.
    return [name for name, values in table.items()
            if name.startswith('Omega') and name != 'OmegaNu_exact' and np.any(values)]


def fraction_label(name):
    return f'$\\Omega_{{\\rm {SUBSCRIPTS.get(name[5:], name[5:])}}}$'


def fraction_axis(axis):
    """Fix the density fraction panel to the physical range, with lines at 0 and 1."""
    axis.set_ylabel('density fraction')
    # Fractions are physical between 0 and 1; a fixed range keeps those curves readable,
    # and anything outside it (for example where H is held beyond its table) leaves the panel.
    axis.set_ylim(*FRACTION_RANGE)
    axis.set_yticks(np.linspace(0, 1, 6))
    for bound in (0, 1):
        axis.axhline(bound, color=common.INK, lw=.8, zorder=1)


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0], several_runs=True)
    tool.add_argument('input', type=Path, nargs='+', metavar='FILE',
                      help='The cosmology_*.txt file of a run, or one file for each of several runs '
                           '(for example one per model parameter value)')
    tool.add_argument('--reference', type=Path, metavar='FILE',
                      help='The cosmology_*.txt file of a reference run (for example GR); '
                           'adds a panel showing H/H_ref')
    common.add_a_range(tool)
    args = common.parse(tool, argv)
    common.check_a_range(tool, args)
    labels = args.label or [common.run_name(path) for path in args.input]
    if len(labels) != len(args.input):
        tool.error(f'--label gives {len(labels)} names for {len(args.input)} input files')
    runs = [table(path, tool, args.a_range) for path in args.input]
    several = len(runs) > 1
    colors = list(common.sequential(len(runs))) if several else [common.RUN_COLOR]
    args.label = ', '.join(labels)
    reference = None
    if args.reference:
        reference = table(args.reference, tool, args.a_range)
        args.reference_label = args.reference_label or common.run_name(args.reference)
    with common.style() as plt:
        layout = [['H', 'dlogH', 'omega']]
        if reference:
            layout.append(['ratio', 'dlogH', 'omega'])
        figure, axes = plt.subplot_mosaic(layout, figsize=(14, 6 if reference else 4.5),
                                          height_ratios=(2, 1) if reference else None)
        for run, color in zip(runs, colors):
            axes['H'].loglog(run['a'], run['H/H0'], color=color)
            axes['dlogH'].semilogx(run['a'], run['dlogH/dloga'], color=color)
        if reference:
            axes['H'].loglog(reference['a'], reference['H/H0'], color=common.REFERENCE_COLOR, ls='--')
            axes['dlogH'].semilogx(reference['a'], reference['dlogH/dloga'], color=common.REFERENCE_COLOR, ls='--')
        axes['H'].set_ylabel('H / H$_0$')
        axes['dlogH'].set_ylabel('d ln H / d ln a')
        if several:
            # All components of every run would overlap; the matter fraction of each run
            # shows how the dark energy share changes between them.
            for run, color in zip(runs, colors):
                axes['omega'].semilogx(run['a'], run['OmegaM'], color=color)
            if reference and 'OmegaM' in reference:
                axes['omega'].semilogx(reference['a'], reference['OmegaM'], color=common.REFERENCE_COLOR, ls='--')
            fraction_axis(axes['omega'])
            axes['omega'].set_ylabel('matter fraction $\\Omega_{\\rm m}$')
        else:
            run = runs[0]
            for name, color in zip(fractions(run), common.COLORS[2:] if reference else common.COLORS):
                axes['omega'].semilogx(run['a'], run[name], color=color, label=fraction_label(name))
                if reference and name in reference:
                    axes['omega'].semilogx(reference['a'], reference[name], color=color, ls='--')
            fraction_axis(axes['omega'])
            axes['omega'].legend(title=f'solid: {args.label}\ndashed: {args.reference_label}' if reference else None)
        if reference:
            for run, color in zip(runs, colors):
                axes['ratio'].semilogx(run['a'], run['H/H0']/common.interpolate_on(
                    run['a'], reference['a'], reference['H/H0']), color=color)
            common.ratio_axis(axes['ratio'], args.bands, f'H / H$_{common.subscript(args.reference_label)}$')
            axes['H'].sharex(axes['ratio'])
            axes['H'].tick_params(labelbottom=False)
            common.comparison_legend(axes['H'], args, runs=list(zip(labels, colors)))
            common.title(figure, args, f'{args.label} and {args.reference_label}: background')
        else:
            if several:
                from matplotlib.lines import Line2D
                axes['H'].legend(handles=[Line2D([], [], color=color, label=label)
                                          for label, color in zip(labels, colors)])
            common.title(figure, args, f'{args.label}: background')
        for name in ('ratio' if reference else 'H', 'dlogH', 'omega'):
            axes[name].set_xlabel('a')
        common.save(figure, args, 'background')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
