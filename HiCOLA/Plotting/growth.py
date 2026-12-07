"""hicola_plot_growth: linear growth D1(a, k) and G_eff/G of one or more runs, for each k.

Each input argument is one run: its gravitymodel_*_k<k>.txt files, usually as a quoted
wildcard that the tool expands. One run alone is drawn on two axes, one line per k.
Otherwise each k gets its own panels, overlaying the runs (solid; several runs in
shades of blue, light to dark in input order) and the reference (dashed): D1, then,
with --reference, D1/D1_ref with up to two fractional bands around 1, then G_eff/G.
"""
import logging
import re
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


def panels(plt, runs, reference, shared, labels, colors, args):
    """One column of D1, (D1 ratio,) and G_eff/G panels per shared k, with every run."""
    shape = ((2, 1, 1.4), (3.8, 6.5)) if reference else ((2, 1.4), (3.8, 5))
    figure, cells, ncolumns, spare = common.grid(plt, len(shared), len(shape[0]), *shape, max_columns=4)
    for index, (k, cell) in enumerate(zip(shared, cells)):
        top, bottom = cell[0], cell[-1]
        first = index % ncolumns == 0
        last_row = index+ncolumns >= len(shared)
        reference_table = read(reference[k], args.a_range) if reference else None
        for run, color in zip(runs, colors):
            table = read(run[k], args.a_range)
            top.loglog(table['a'], table[D1], color=color)
            bottom.semilogx(table['a'], table[GEFF], color=color)
            if reference:
                cell[1].semilogx(table['a'], table[D1]/common.interpolate_on(
                    table['a'], reference_table['a'], reference_table[D1]), color=color)
        if reference:
            top.loglog(reference_table['a'], reference_table[D1], color=common.REFERENCE_COLOR, ls='--')
            bottom.semilogx(reference_table['a'], reference_table[GEFF], color=common.REFERENCE_COLOR, ls='--')
            common.ratio_axis(cell[1], args.bands,
                              f'D$_1$ / D$_{{1,{common.subscript(args.reference_label)}}}$' if first else '')
        top.text(.05, .92, f'k = {float(k):g} h/Mpc', transform=top.transAxes, va='top')
        if first:
            top.set_ylabel('D$_1$(a, k)')
            bottom.set_ylabel('G$_{\\rm eff}$ / G')
        if last_row:
            bottom.set_xlabel('a')
    if reference:
        common.match_ylims([cell[1] for cell in cells])
    common.legend(spare[0][0] if spare else cells[0][0], labels, colors, args, reference=bool(reference),
                  spare=bool(spare))
    against = f' and {args.reference_label}' if reference else ''
    common.title(figure, args, f'{args.label}{against}: linear growth')
    return figure


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0], several_runs=True)
    tool.add_argument('input', nargs='+', metavar='FILES',
                      help='One run per argument: its gravitymodel_*_k<k>.txt files as a quoted wildcard, '
                           'for example "run/gravitymodel_*_k*.txt", or a single file')
    tool.add_argument('--reference', nargs='+', metavar='FILES',
                      help='The same files from a reference run (for example GR), as a quoted wildcard '
                           'or a list of files; adds ratio panels')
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

    files = common.runs_of(args.input, WAVENUMBER, tool)
    labels = common.run_labels(tool, args, files)
    runs = [chosen(tables(paths, tool)) for paths in files]
    args.label = ', '.join(labels)
    if not all(runs):
        tool.error('An input run has no file at a k given by --wavenumbers')
    reference = None
    if args.reference:
        reference_paths = common.reference_files(args.reference, tool)
        reference = chosen(tables(reference_paths, tool, '--reference'))
        args.reference_label = args.reference_label or common.run_name(reference_paths[0])
    # k values every run (and the reference) has, in increasing k.
    shared = [k for k in runs[0] if all(k in run for run in runs[1:]) and (reference is None or k in reference)]
    if not shared:
        tool.error('The runs (and --reference) have no growth table at a k in common')
    for k in sorted({k for run in runs for k in run}-set(shared), key=float):
        logging.warning('Not every run has a growth table at k = %s; it is not plotted', k)
    with common.style() as plt:
        if len(runs) == 1 and reference is None:
            figure = single(plt, runs[0], args)
        else:
            colors = list(common.sequential(len(runs))) if len(runs) > 1 else [common.RUN_COLOR]
            figure = panels(plt, runs, reference, shared, labels, colors, args)
        common.save(figure, args, 'growth')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
