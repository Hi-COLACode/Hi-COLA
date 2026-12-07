"""hicola_plot_background: the expansion history and density fractions of one run.

Reads the backend's cosmology_*.txt. With --reference, every panel overlays this run
(solid) and the reference run (dashed), and a panel under H/H0 shows H/H_ref with up
to two fractional bands around 1. Density fractions keep one colour per component,
so there the two runs differ by line style only.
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


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0])
    tool.add_argument('input', type=Path, metavar='FILE', help='The cosmology_*.txt file of a run')
    tool.add_argument('--reference', type=Path, metavar='FILE',
                      help='The cosmology_*.txt file of a reference run (for example GR); '
                           'adds a panel showing H/H_ref')
    common.add_a_range(tool)
    args = common.parse(tool, argv)
    common.check_a_range(tool, args)
    run = table(args.input, tool, args.a_range)
    args.label = args.label or common.run_name(args.input)
    reference = None
    if args.reference:
        reference = table(args.reference, tool, args.a_range)
        args.reference_label = args.reference_label or common.run_name(args.reference)
    a = run['a']
    with common.style() as plt:
        layout = [['H', 'dlogH', 'omega']]
        if reference:
            layout.append(['ratio', 'dlogH', 'omega'])
        figure, axes = plt.subplot_mosaic(layout, figsize=(14, 6 if reference else 4.5),
                                          height_ratios=(2, 1) if reference else None)
        if reference:
            common.overlay(axes['H'], 'loglog', a, run['H/H0'], reference['a'], reference['H/H0'])
            common.overlay(axes['dlogH'], 'semilogx', a, run['dlogH/dloga'], reference['a'], reference['dlogH/dloga'])
        else:
            axes['H'].loglog(a, run['H/H0'])
            axes['dlogH'].semilogx(a, run['dlogH/dloga'])
        axes['H'].set_ylabel('H / H$_0$')
        axes['dlogH'].set_ylabel('d ln H / d ln a')
        names = fractions(run)
        for name, color in zip(names, common.COLORS[2:] if reference else common.COLORS):
            label = f'$\\Omega_{{\\rm {SUBSCRIPTS.get(name[5:], name[5:])}}}$'
            axes['omega'].semilogx(a, run[name], color=color, label=label)
            if reference and name in reference:
                axes['omega'].semilogx(reference['a'], reference[name], color=color, ls='--')
        axes['omega'].set_ylabel('density fraction')
        # Fractions are physical between 0 and 1; a fixed range keeps those curves readable,
        # and anything outside it (for example where H is held beyond its table) leaves the panel.
        axes['omega'].set_ylim(*FRACTION_RANGE)
        axes['omega'].set_yticks(np.linspace(0, 1, 6))
        for bound in (0, 1):
            axes['omega'].axhline(bound, color=common.INK, lw=.8, zorder=1)
        axes['omega'].legend(title=f'solid: {args.label}\ndashed: {args.reference_label}' if reference else None)
        if reference:
            axes['ratio'].semilogx(a, run['H/H0']/common.interpolate_on(a, reference['a'], reference['H/H0']),
                                   color=common.RUN_COLOR)
            common.ratio_axis(axes['ratio'], args.bands, f'H / H$_{common.subscript(args.reference_label)}$')
            axes['H'].sharex(axes['ratio'])
            axes['H'].tick_params(labelbottom=False)
            common.comparison_legend(axes['H'], args)
            common.title(figure, args, f'{args.label} and {args.reference_label}: background')
        else:
            common.title(figure, args, f'{args.label}: background')
        for name in ('ratio' if reference else 'H', 'dlogH', 'omega'):
            axes[name].set_xlabel('a')
        common.save(figure, args, 'background')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
