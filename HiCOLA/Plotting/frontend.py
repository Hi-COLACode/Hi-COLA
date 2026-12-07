"""hicola_plot_frontend: the expansion and force tables written by the Hi-COLA frontend.

Reads <model>_*_expansion.txt (a, E, E'/E) and <model>_*_force.txt (a, screening
coefficient, coupling and, for Horndeski models, G_G4/G_N). With --reference, every
panel overlays this model (solid) and the reference model (dashed), and a panel under
E shows E/E_ref with up to two fractional bands around 1.
"""
import re
import sys

from HiCOLA.Plotting import common

# The frontend writes these tables without headers; the column order is fixed by its writers.
EXPANSION = ('a', 'E', "E'/E")
FILE = re.compile(r'^(?P<name>.+)_(?P<key>expansion|force)\.txt$')
FORCE = ('a', 'screening coefficient', 'coupling', 'G$_{G4}$ / G$_N$')


def tables(paths, tool, option='input'):
    """Return the model name and its expansion and force tables."""
    name, found = common.outputs(paths, FILE, tool, option)
    for kind in ('expansion', 'force'):
        if kind not in found:
            tool.error(f'The {option} needs a *_{kind}.txt file')
    return name, common.read_table(found['expansion'], EXPANSION), common.read_table(found['force'], FORCE)


def draw(axis, method, run, reference, column):
    """Plot one column of this run, overlaid on the reference when it has that column."""
    if reference is not None and column in reference:
        common.overlay(axis, method, run['a'], run[column], reference['a'], reference[column])
    else:
        getattr(axis, method)(run['a'], run[column], color=common.RUN_COLOR)


def main(argv=None):
    tool = common.parser(__doc__.splitlines()[0], 'The <model>_*_expansion.txt and <model>_*_force.txt files of a model')
    args = common.parse(tool, argv)
    name, expansion, force = tables(args.input, tool)
    args.label = args.label or name
    reference_expansion = reference_force = None
    if args.reference:
        reference_name, reference_expansion, reference_force = tables(args.reference, tool, '--reference')
        args.reference_label = args.reference_label or reference_name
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
            common.ratio_axis(axes['ratio'], args.bands, f'E / E$_{{\\rm {args.reference_label}}}$')
            axes['E'].sharex(axes['ratio'])
            axes['E'].tick_params(labelbottom=False)
            common.comparison_legend(figure, args)
            figure.suptitle(f'{args.label} and {args.reference_label}: frontend expansion and force tables')
        else:
            figure.suptitle(f'{args.label}: frontend expansion and force tables')
        for name in ('ratio' if args.reference else 'E', 'dE', *force_names):
            axes[name].set_xlabel('a')
        common.save(figure, args, 'frontend')
        plt.close(figure)
    return 0


if __name__ == '__main__':
    sys.exit(main())
