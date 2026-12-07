"""hicola_plot_growth: linear growth D1(a, k) and G_eff/G of one run, for each k.

Reads the backend's gravitymodel_*_k*.txt files. With --reference, each k the two
runs share gets its own panels, overlaying this run (solid) and the reference run
(dashed): D1, then D1/D1_ref with up to two fractional bands around 1, then G_eff/G.
"""
import logging
import re
from pathlib import Path
import sys

from HiCOLA.Plotting import common

WAVENUMBER = re.compile(r'_k(\d+(?:\.\d+)?)\.txt$')
D1, GEFF = 'D1(a,k)', 'GeffG(a,k)'


def tables(paths, tool, option='the input'):
    """Map k (as written in the file name) to its gravitymodel file, in increasing k."""
    found = common.keyed(paths, WAVENUMBER, tool, option)
    for path in found.values():
        common.checked_table(path, tool, ('a', D1, GEFF))
    return dict(sorted(found.items(), key=lambda item: float(item[0])))


def read(path, a_range=None):
    return common.within(common.up_to_today(common.read_table(path)), a_range)


def single(plt, runs, args):
    """D1 and G_eff/G of one run, one line per k, darker for larger k."""
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    for (k, path), color in zip(runs.items(), common.sequential(len(runs))):
        run = read(path, args.a_range)
        label = f'k = {float(k):g} h/Mpc'
        axes[0].loglog(run['a'], run[D1], color=color, label=label)
        axes[1].semilogx(run['a'], run[GEFF], color=color, label=label)
    axes[0].set(xlabel='a', ylabel='D$_1$(a, k)')
    axes[1].set(xlabel='a', ylabel='G$_{\\rm eff}$ / G')
    axes[1].legend()
    common.title(figure, args, f'{args.label}: linear growth')
    return figure


def compared(plt, runs, references, shared, args):
    """One column of D1, D1 ratio and G_eff/G panels per shared k."""
    figure, cells, ncolumns, spare = common.grid(plt, len(shared), 3, (2, 1, 1.4), (3.8, 6.5), max_columns=4)
    for index, (k, (top, middle, bottom)) in enumerate(zip(shared, cells)):
        last_row = index+ncolumns >= len(shared)
        run, reference = read(runs[k], args.a_range), read(references[k], args.a_range)
        common.overlay(top, 'loglog', run['a'], run[D1], reference['a'], reference[D1])
        middle.semilogx(run['a'], run[D1]/common.interpolate_on(run['a'], reference['a'], reference[D1]),
                        color=common.RUN_COLOR)
        first = index % ncolumns == 0
        common.ratio_axis(middle, args.bands, f'D$_1$ / D$_{{1,{common.subscript(args.reference_label)}}}$' if first else '')
        common.overlay(bottom, 'semilogx', run['a'], run[GEFF], reference['a'], reference[GEFF])
        top.text(.05, .92, f'k = {float(k):g} h/Mpc', transform=top.transAxes, va='top')
        if first:
            top.set_ylabel('D$_1$(a, k)')
            bottom.set_ylabel('G$_{\\rm eff}$ / G')
        if last_row:
            bottom.set_xlabel('a')
    common.match_ylims([middle for _, middle, _ in cells])
    common.comparison_legend(spare[0][0] if spare else cells[0][0], args, bool(spare))
    common.title(figure, args, f'{args.label} and {args.reference_label}: linear growth')
    return figure


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0])
    tool.add_argument('input', type=Path, nargs='+', metavar='FILE', help='The gravitymodel_*_k<k>.txt files of a run')
    tool.add_argument('--reference', type=Path, nargs='+', metavar='FILE',
                      help='The same files from a reference run (for example GR); adds ratio panels')
    tool.add_argument('--wavenumbers', type=float, nargs='+', metavar='K',
                      help='Only plot these k values in h/Mpc (default: all)')
    common.add_a_range(tool)
    args = common.parse(tool, argv)
    common.check_a_range(tool, args)

    def chosen(found):
        if args.wavenumbers is None:
            return found
        return {k: path for k, path in found.items()
                if any(abs(float(k)-value) <= 1e-6*max(value, 1e-12) for value in args.wavenumbers)}

    runs = tables(args.input, tool)
    args.label = args.label or common.run_name(args.input[0])
    runs = chosen(runs)
    if not runs:
        tool.error('None of the input files is at a k given by --wavenumbers')
    with common.style() as plt:
        if args.reference:
            references = tables(args.reference, tool, '--reference')
            args.reference_label = args.reference_label or common.run_name(args.reference[0])
            references = chosen(references)
            shared = [k for k in runs if k in references]
            if not shared:
                tool.error('The --reference files have no growth tables at the k values of the input files')
            for k in sorted(set(runs)-set(shared), key=float):
                logging.warning('No reference growth table at k = %s; it is not plotted', k)
            figure = compared(plt, runs, references, shared, args)
        else:
            figure = single(plt, runs, args)
        common.save(figure, args, 'growth')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
