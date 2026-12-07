"""hicola_plot_pofk: the matter power spectrum of one or more runs at their output redshifts.

Each input argument is one run: its pofk_*_z<z>.txt files, usually as a quoted
wildcard that the tool expands. One run is drawn on one axis, coloured by redshift;
with --reference the reference is dashed in the same colours and a panel below shows
the boost P(k)/P_ref(k) for every redshift. Several runs get one panel per redshift,
each run in a shade of blue (light to dark in input order) against the dashed
reference, with the boosts below. Ratio panels carry up to two fractional bands.
"""
import logging
import re
import sys

from HiCOLA.Plotting import common

REDSHIFT = re.compile(r'_z(\d+\.\d+)\.txt$')
K_LABEL = 'k  [h/Mpc]'
P_LABEL = 'P(k)  [(Mpc/h)$^3$]'


def spectra(paths, tool, redshifts=None, option='the input'):
    """Map redshift to its power spectrum file, latest output last."""
    found = common.keyed(paths, REDSHIFT, tool, option)
    found = {z: path for z, path in found.items()
             if redshifts is None or any(abs(float(z)-value) < 5e-4 for value in redshifts)}
    return dict(sorted(found.items(), key=lambda item: -float(item[0])))


def columns(path):
    table = list(common.read_table(path).values())
    return table[0], table[1]


def single(plt, runs, args):
    """All redshifts of one run on one axis, darker for later outputs."""
    figure, axis = plt.subplots(figsize=(7, 5))
    for (z, path), color in zip(runs.items(), common.sequential(len(runs))):
        axis.loglog(*columns(path), color=color, label=common.redshift(z))
    axis.set(xlabel=K_LABEL, ylabel=P_LABEL)
    axis.legend(loc='lower left')
    common.title(figure, args, f'{args.label}: matter power spectrum')
    return figure


def combined(plt, run, reference, shared, args):
    """One run and its reference at every shared redshift on one axis, boosts below.

    Colour marks the redshift; the run is solid and the reference dashed.
    """
    from matplotlib.lines import Line2D
    figure, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(7, 6.5), height_ratios=(2.2, 1))
    colors = common.sequential(len(shared))
    for z, color in zip(shared, colors):
        k, power = columns(run[z])
        reference_k, reference_power = columns(reference[z])
        top.loglog(k, power, color=color)
        top.loglog(reference_k, reference_power, color=color, ls='--')
        bottom.semilogx(k, power/common.interpolate_on(k, reference_k, reference_power), color=color)
    common.ratio_axis(bottom, args.bands, f'P / P$_{common.subscript(args.reference_label)}$')
    top.set_ylabel(P_LABEL)
    bottom.set_xlabel(K_LABEL)
    styles = [Line2D([], [], color=common.INK, label=args.label),
              Line2D([], [], color=common.INK, ls='--', label=args.reference_label)]
    common.legend(top, [common.redshift(z) for z in shared], colors, args, reference=False,
                  extra=styles, bands=True)
    common.title(figure, args, f'{args.label} and {args.reference_label}: matter power spectrum')
    return figure


def panels(plt, runs, reference, shared, labels, args):
    """One panel per shared redshift with every run, and their boosts below with a reference."""
    rows = 2 if reference else 1
    figure, cells, ncolumns, spare = common.grid(plt, len(shared), rows, (2.2, 1)[:rows], (3.8, 4.2 if reference else 3))
    colors = common.sequential(len(runs))
    for index, (z, cell) in enumerate(zip(shared, cells)):
        top = cell[0]
        first = index % ncolumns == 0
        last_row = index+ncolumns >= len(shared)
        if reference:
            reference_k, reference_power = columns(reference[z])
        for run, color in zip(runs, colors):
            k, power = columns(run[z])
            top.loglog(k, power, color=color)
            if reference:
                cell[1].semilogx(k, power/common.interpolate_on(k, reference_k, reference_power), color=color)
        if reference:
            top.loglog(reference_k, reference_power, color=common.REFERENCE_COLOR, ls='--')
            common.ratio_axis(cell[1], args.bands, f'P / P$_{common.subscript(args.reference_label)}$' if first else '')
        top.text(.95, .92, common.redshift(z), transform=top.transAxes, ha='right', va='top')
        if first:
            top.set_ylabel(P_LABEL)
        if last_row:
            cell[-1].set_xlabel(K_LABEL)
    if reference:
        common.match_ylims([cell[1] for cell in cells])
    common.legend(spare[0][0] if spare else cells[0][0], labels, colors, args, reference=bool(reference),
                  spare=bool(spare))
    against = f' and {args.reference_label}' if reference else ''
    common.title(figure, args, f'{args.label}{against}: matter power spectrum')
    return figure


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0], several_runs=True)
    tool.add_argument('input', nargs='+', metavar='FILES',
                      help='One run per argument: its pofk_*_z<z>.txt files as a quoted wildcard, '
                           'for example "run/pofk_*_z*.txt", or a single file')
    tool.add_argument('--reference', nargs='+', metavar='FILES',
                      help='The same files from a reference run (for example GR), as a quoted wildcard '
                           'or a list of files; adds ratio panels')
    tool.add_argument('--redshifts', type=float, nargs='+', metavar='Z',
                      help='Only plot these output redshifts (default: all)')
    args = common.parse(tool, argv)
    files = common.runs_of(args.input, REDSHIFT, tool)
    labels = common.run_labels(tool, args, files)
    runs = [spectra(paths, tool, args.redshifts) for paths in files]
    args.label = ', '.join(labels)
    if not all(runs):
        tool.error('An input run has no file at a redshift given by --redshifts')
    reference = None
    if args.reference:
        reference_paths = common.reference_files(args.reference, tool)
        reference = spectra(reference_paths, tool, args.redshifts, '--reference')
        args.reference_label = args.reference_label or common.run_name(reference_paths[0])
    # Redshifts every run (and the reference) has, latest output last.
    shared = [z for z in runs[0] if all(z in run for run in runs[1:]) and (reference is None or z in reference)]
    if not shared:
        tool.error('The runs (and --reference) have no output redshift in common')
    for z in sorted({z for run in runs for z in run}-set(shared)):
        logging.warning('Not every run has a power spectrum at z = %s; it is not plotted', z)
    with common.style() as plt:
        if len(runs) > 1:
            figure = panels(plt, runs, reference, shared, labels, args)
        elif reference:
            figure = combined(plt, runs[0], reference, shared, args)
        else:
            figure = single(plt, runs[0], args)
        common.save(figure, args, 'pofk')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
