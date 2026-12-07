"""hicola_plot_frontend: the expansion and force tables written by the Hi-COLA frontend.

Reads <model>_*_expansion.txt (a, E, E'/E) and <model>_*_force.txt (a, screening
coefficient, coupling and, for Horndeski models, G_G4/G_N), given with --expansion and
--force. With --reference-expansion and --reference-force, every panel overlays this model (solid) and the reference model (dashed), and a panel under
E shows E/E_ref with up to two fractional bands around 1.
"""
from pathlib import Path
import sys

from HiCOLA.Plotting import common

# The frontend writes these tables without headers; the column order is fixed by its writers.
EXPANSION = ('a', 'E', "E'/E")
FORCE = ('a', 'screening coefficient', 'coupling', 'G$_{G4}$ / G$_N$')


def tables(expansion, force, tool, a_range=None):
    """Read a model's expansion and force tables, keeping rows inside ``a_range``."""
    return (common.within(common.read_table(common.existing(expansion, tool), EXPANSION), a_range),
            common.within(common.read_table(common.existing(force, tool), FORCE), a_range))


def model_name(expansion):
    """Name a model after its expansion file, without the _expansion.txt ending."""
    return Path(expansion).name.removesuffix('.txt').removesuffix('_expansion')


def draw(axis, method, run, reference, column):
    """Plot one column of this run, overlaid on the reference when it has that column."""
    if reference is not None and column in reference:
        common.overlay(axis, method, run['a'], run[column], reference['a'], reference[column])
    else:
        getattr(axis, method)(run['a'], run[column], color=common.RUN_COLOR)


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0])
    tool.add_argument('--expansion', type=Path, required=True, metavar='FILE',
                      help="The model's *_expansion.txt (a, E, E'/E)")
    tool.add_argument('--force', type=Path, required=True, metavar='FILE',
                      help="The model's *_force.txt (a, screening coefficient, coupling[, G_G4/G_N])")
    tool.add_argument('--reference-expansion', type=Path, metavar='FILE',
                      help='The *_expansion.txt of a reference model; needs --reference-force')
    tool.add_argument('--reference-force', type=Path, metavar='FILE',
                      help='The *_force.txt of a reference model; needs --reference-expansion')
    common.add_a_range(tool)
    args = common.parse(tool, argv)
    common.check_a_range(tool, args)
    if (args.reference_expansion is None) != (args.reference_force is None):
        tool.error('--reference-expansion and --reference-force must be given together')
    args.reference = args.reference_expansion is not None
    expansion, force = tables(args.expansion, args.force, tool, args.a_range)
    args.label = args.label or model_name(args.expansion)
    reference_expansion = reference_force = None
    if args.reference:
        reference_expansion, reference_force = tables(args.reference_expansion, args.reference_force, tool, args.a_range)
        args.reference_label = args.reference_label or model_name(args.reference_expansion)
    force_names = [name for name in FORCE[1:] if name in force]
    with common.style() as plt:
        layout = [['E', 'dE', *force_names]]
        if args.reference:
            layout.append(['ratio', 'dE', *force_names])
        figure, axes = plt.subplot_mosaic(layout, figsize=(4.2*len(layout[0]), 6 if args.reference else 4.5),
                                          height_ratios=(2, 1) if args.reference else None)
        draw(axes['E'], 'loglog', expansion, reference_expansion, 'E')
        axes['E'].set_ylabel('E = H / H$_0$')
        draw(axes['dE'], 'semilogx', expansion, reference_expansion, "E'/E")
        axes['dE'].set_ylabel("E' / E")
        for name in force_names:
            draw(axes[name], 'semilogx', force, reference_force, name)
            values = force[name] if reference_force is None or name not in reference_force else \
                [*force[name], *reference_force[name]]
            common.log_if_wide(axes[name], values)
            axes[name].set_ylabel(name)
        if args.reference:
            a = expansion['a']
            axes['ratio'].semilogx(a, expansion['E']/common.interpolate_on(
                a, reference_expansion['a'], reference_expansion['E']), color=common.RUN_COLOR)
            common.ratio_axis(axes['ratio'], args.bands, f'E / E$_{common.subscript(args.reference_label)}$')
            axes['E'].sharex(axes['ratio'])
            axes['E'].tick_params(labelbottom=False)
            common.comparison_legend(axes['E'], args)
            common.title(figure, args, f'{args.label} and {args.reference_label}: frontend expansion and force tables')
        else:
            common.title(figure, args, f'{args.label}: frontend expansion and force tables')
        for name in ('ratio' if args.reference else 'E', 'dE', *force_names):
            axes[name].set_xlabel('a')
        common.save(figure, args, 'frontend')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
