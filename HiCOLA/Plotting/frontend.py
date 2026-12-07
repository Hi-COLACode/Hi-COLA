"""hicola_plot_frontend: the expansion and force tables written by the Hi-COLA frontend.

Each model is given as EXPANSION:FORCE, its <model>_*_expansion.txt (a, E, E'/E) and
<model>_*_force.txt (a, screening coefficient, coupling and, for Horndeski models,
G_G4/G_N). Several models are drawn in shades of blue, light to dark in input order.
With --reference, every panel overlays the models (solid) and the reference model
(dashed), and a panel under E shows E/E_ref with up to two fractional bands around 1.
"""
from pathlib import Path
import sys

from HiCOLA.Plotting import common

# The frontend writes these tables without headers; the column order is fixed by its writers.
EXPANSION = ('a', 'E', "E'/E")
FORCE = ('a', 'screening coefficient', 'coupling', 'G$_{G4}$ / G$_N$')


def pair(text, tool):
    """Split EXPANSION:FORCE at the colon that leaves an existing file on each side.

    Trying every colon lets Windows paths with drive letters (C:\\...) work: only the
    colon between the two files gives two existing files.
    """
    splits = [(text[:index], text[index+1:]) for index, char in enumerate(text) if char == ':']
    found = [(Path(expansion), Path(force)) for expansion, force in splits
             if Path(expansion).is_file() and Path(force).is_file()]
    if len(found) == 1:
        return found[0]
    if not splits:
        tool.error(f'{text} should be EXPANSION:FORCE, the two files joined by a colon')
    if not found:
        tool.error(f'{text} does not name an existing expansion file and force file joined by a colon')
    tool.error(f'{text} can be split into existing files at more than one colon; use paths without colons')


def tables(expansion, force, tool, a_range=None):
    """Read a model's expansion and force tables, keeping rows inside ``a_range``."""
    return (common.within(common.read_table(common.existing(expansion, tool), EXPANSION), a_range),
            common.within(common.read_table(common.existing(force, tool), FORCE), a_range))


def model_name(expansion):
    """Name a model after its expansion file, without the _expansion.txt ending."""
    return Path(expansion).name.removesuffix('.txt').removesuffix('_expansion')


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0], several_runs=True)
    tool.add_argument('input', nargs='+', metavar='EXPANSION:FORCE',
                      help='A model\'s expansion and force files joined by a colon, '
                           'or one such pair for each of several models')
    tool.add_argument('--reference', metavar='EXPANSION:FORCE',
                      help='The expansion and force files of a reference model, joined by a colon')
    common.add_a_range(tool)
    args = common.parse(tool, argv)
    common.check_a_range(tool, args)
    pairs = [pair(text, tool) for text in args.input]
    labels = args.label or [model_name(expansion) for expansion, _ in pairs]
    if len(labels) != len(pairs):
        tool.error(f'--label gives {len(labels)} names for {len(pairs)} models')
    models = [tables(expansion, force, tool, args.a_range) for expansion, force in pairs]
    several = len(models) > 1
    colors = list(common.sequential(len(models))) if several else [common.RUN_COLOR]
    args.label = ', '.join(labels)
    reference_expansion = reference_force = None
    if args.reference:
        reference_pair = pair(args.reference, tool)
        reference_expansion, reference_force = tables(*reference_pair, tool, args.a_range)
        args.reference_label = args.reference_label or model_name(reference_pair[0])
    force_names = [name for name in FORCE[1:] if any(name in force for _, force in models)]
    with common.style() as plt:
        layout = [['E', 'dE', *force_names]]
        if args.reference:
            layout.append(['ratio', 'dE', *force_names])
        figure, axes = plt.subplot_mosaic(layout, figsize=(4.2*len(layout[0]), 6 if args.reference else 4.5),
                                          height_ratios=(2, 1) if args.reference else None)
        panels = (('E', 'loglog', 0, 'E'), ('dE', 'semilogx', 0, "E'/E"),
                  *((name, 'semilogx', 1, name) for name in force_names))
        references = (reference_expansion, reference_force)
        for panel, method, which, column in panels:
            values = []
            for model, color in zip(models, colors):
                if column in model[which]:
                    getattr(axes[panel], method)(model[which]['a'], model[which][column], color=color)
                    values += list(model[which][column])
            reference = references[which]
            if reference is not None and column in reference:
                getattr(axes[panel], method)(reference['a'], reference[column], color=common.REFERENCE_COLOR, ls='--')
                values += list(reference[column])
            if which == 1:
                common.log_if_wide(axes[panel], values)
            axes[panel].set_ylabel(column)
        axes['E'].set_ylabel('E = H / H$_0$')
        axes['dE'].set_ylabel("E' / E")
        if args.reference:
            for (expansion, _), color in zip(models, colors):
                a = expansion['a']
                axes['ratio'].semilogx(a, expansion['E']/common.interpolate_on(
                    a, reference_expansion['a'], reference_expansion['E']), color=color)
            common.ratio_axis(axes['ratio'], args.bands, f'E / E$_{common.subscript(args.reference_label)}$')
            axes['E'].sharex(axes['ratio'])
            axes['E'].tick_params(labelbottom=False)
            common.comparison_legend(axes['E'], args, runs=list(zip(labels, colors)))
            common.title(figure, args, f'{args.label} and {args.reference_label}: frontend expansion and force tables')
        else:
            if several:
                from matplotlib.lines import Line2D
                axes['E'].legend(handles=[Line2D([], [], color=color, label=label)
                                          for label, color in zip(labels, colors)])
            common.title(figure, args, f'{args.label}: frontend expansion and force tables')
        for name in ('ratio' if args.reference else 'E', 'dE', *force_names):
            axes[name].set_xlabel('a')
        common.save(figure, args, 'frontend')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
