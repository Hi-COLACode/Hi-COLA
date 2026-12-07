"""Run the hicola_plot_* tools on small synthetic Hi-COLA output folders."""
import contextlib
import io
import os
from pathlib import Path
import tempfile
import unittest
import unittest.mock

import numpy as np

from HiCOLA.Plotting import background, common, frontend, growth, pofk
from HiCOLA.Plotting.common import read_table


def write(path, header, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, np.column_stack(columns), header=header)


def make_output(folder, name, scale=1.):
    """Write the backend tables the tools read, for redshifts 0 and 1 and two k values."""
    k = np.logspace(-1, 0, 8)
    for z in (0., 1.):
        write(folder/f'pofk_{name}_cb_z{z:.3f}.txt',
              'k  (h/Mpc)    Pcb(k)  (Mpc/h)^3    Pcb_linear(k) (Mpc/h)^3    Pcb_NL(k) (Mpc/h)^3   '
              'ShotnoiseSubtracted = true', (k, scale*1e3/k/(1+z), 1e3/k, 1e3/k))
    a = np.geomspace(1e-4, 10, 50)
    H = np.sqrt(.3/a**3+.7)
    write(folder/f'cosmology_{name}.txt', 'a H/H0 dlogH/dloga OmegaM OmegaR OmegaNu OmegaMNu OmegaNu_exact OmegaLambda',
          (a, scale*H, -1.5+0*a, .3/a**3/H**2, 0*a, 0*a, 0*a, 0*a, .7/H**2))
    for wavenumber in ('0.1', '1.0'):
        write(folder/f'gravitymodel_{name}_k{wavenumber}.txt', 'a GeffG(a,k) GG4_GN(a) D1(a,k)',
              (a, 1+0*a, 1+0*a, scale*a))


def make_frontend(folder, name, force_columns=4):
    a = np.geomspace(1e-4, 1, 40)
    folder.mkdir(parents=True)
    np.savetxt(folder/f'{name}_test_expansion.txt', np.c_[a, np.sqrt(.3/a**3+.7), -1.5+0*a])
    np.savetxt(folder/f'{name}_test_force.txt', np.c_[a, a, .1*a, 1+0*a][:, :force_columns])


PATTERNS = {'pofk': 'pofk_*_z*.txt', 'background': 'cosmology_*.txt', 'growth': 'gravitymodel_*_k*.txt'}


def run(tool, *argv):
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return tool.main([str(value) for value in argv])


class PlottingToolTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        make_output(self.root/'gr'/'output', 'gr')
        make_output(self.root/'cubic'/'output', 'cubic', scale=1.02)

    def assert_png(self, path):
        self.assertTrue(path.read_bytes().startswith(b'\x89PNG'), path)

    def paths(self, run, tool):
        return sorted((self.root/run/'output').glob(PATTERNS[tool]))

    def files(self, run, tool):
        """The arguments naming one run: one background file, or a quoted wildcard."""
        if tool == 'background':
            return self.paths(run, tool)[:1]
        return [str(self.root/run/'output'/PATTERNS[tool])]

    def test_single_run_figures_are_labelled_from_the_run_folder(self):
        for tool, name in ((pofk, 'pofk'), (background, 'background'), (growth, 'growth')):
            with self.subTest(tool=name):
                self.assertEqual(run(tool, *self.files('gr', name), '--out', self.root/'plots'), 0)
                self.assert_png(self.root/'plots'/f'{name}.png')
        self.assertEqual(common.run_name(self.paths('gr', 'pofk')[0]), 'gr')

    def test_reference_runs_add_ratio_panels(self):
        for tool, name in ((pofk, 'pofk'), (background, 'background'), (growth, 'growth')):
            with self.subTest(tool=name):
                self.assertEqual(run(tool, *self.files('cubic', name), '--reference', *self.files('gr', name),
                                     '--bands', '0.01', '--out', self.root/'boost'), 0)
                self.assert_png(self.root/'boost'/f'{name}.png')

    def test_frontend_tables_with_three_or_four_force_columns(self):
        make_frontend(self.root/'frontend'/'cubic', 'cubic')
        make_frontend(self.root/'frontend'/'kmouflage', 'kmouflage', force_columns=3)

        def tables(model):
            folder = self.root/'frontend'/model
            return f'{folder/f"{model}_test_expansion.txt"}:{folder/f"{model}_test_force.txt"}'

        self.assertEqual(run(frontend, tables('kmouflage'), '--out', self.root/'k'), 0)
        self.assertEqual(run(frontend, tables('cubic'), '--reference', tables('kmouflage'), '--format', 'pdf',
                             '--out', self.root/'c'), 0)
        self.assert_png(self.root/'k'/'frontend.png')
        self.assertTrue((self.root/'c'/'frontend.pdf').is_file())
        self.assertEqual(frontend.model_name(self.root/'cubic_test_expansion.txt'), 'cubic_test')
        # Several models against one reference, with one label each.
        self.assertEqual(run(frontend, tables('cubic'), tables('kmouflage'), '--reference', tables('cubic'),
                             '--label', 'a', 'b', '--out', self.root/'both.png'), 0)
        expansion = self.root/'frontend'/'cubic'/'cubic_test_expansion.txt'
        for argv in ([str(expansion)], [f'{expansion}:{self.root/"absent.txt"}'],
                     [tables('cubic'), tables('kmouflage'), '--label', 'one']):
            with self.subTest(argv=argv), self.assertRaises(SystemExit):
                run(frontend, *argv, '--out', self.root/'c')

    def test_pairs_split_at_the_colon_between_existing_files(self):
        make_frontend(self.root/'pair', 'pair')
        expansion, force = self.root/'pair'/'pair_test_expansion.txt', self.root/'pair'/'pair_test_force.txt'
        tool = frontend.common.parser('test')
        # On Windows these absolute paths start with a drive letter (C:), so the pair holds
        # three colons and only the middle one leaves an existing file on each side.
        if os.name == 'nt':
            self.assertEqual(f'{expansion}:{force}'.count(':'), 3)
        self.assertEqual(frontend.pair(f'{expansion}:{force}', tool), (expansion, force))

    @unittest.skipIf(os.name == 'nt', 'Windows does not allow colons in folder names')
    def test_pairs_skip_colons_inside_paths(self):
        make_frontend(self.root/'pair', 'pair')
        expansion, force = self.root/'pair'/'pair_test_expansion.txt', self.root/'pair'/'pair_test_force.txt'
        tool = frontend.common.parser('test')
        odd = self.root/'drive:x'
        odd.mkdir()
        (odd/'e.txt').write_text(expansion.read_text())
        (odd/'f.txt').write_text(force.read_text())
        self.assertEqual(frontend.pair(f'{odd/"e.txt"}:{odd/"f.txt"}', tool), (odd/'e.txt', odd/'f.txt'))

    def test_at_most_two_bands(self):
        for bands in (['0.01', '0.02', '0.03'], ['-0.01']):
            with self.subTest(bands=bands), self.assertRaises(SystemExit):
                run(pofk, *self.files('gr', 'pofk'), '--bands', *bands)
        run(pofk, *self.files('cubic', 'pofk'), '--reference', *self.files('gr', 'pofk'), '--bands',
            '--out', self.root/'none')
        self.assert_png(self.root/'none'/'pofk.png')

    def test_missing_or_wrong_files_are_reported(self):
        for tool, name in ((pofk, 'pofk'), (background, 'background'), (growth, 'growth')):
            with self.subTest(tool=name):
                other = self.paths('gr', 'pofk' if name == 'background' else 'background')[0]
                for argv in ([self.root/'absent.txt'], [self.root/'gr'/'output'], [other]):
                    with self.assertRaises(SystemExit):
                        run(tool, *argv, '--out', self.root/'plots')

    def test_unquoted_wildcards_and_duplicate_tables_are_refused(self):
        for tool, name in ((pofk, 'pofk'), (growth, 'growth')):
            with self.subTest(tool=name):
                # A wildcard the shell expanded: one run's files arriving as separate arguments.
                with self.assertRaises(SystemExit):
                    run(tool, *self.paths('cubic', name), '--out', self.root/'plots')
                # Two runs' files at the same redshift or k given as one reference.
                with self.assertRaises(SystemExit):
                    run(tool, *self.files('cubic', name), '--reference', *self.paths('cubic', name),
                        *self.paths('gr', name), '--out', self.root/'plots')
                with self.assertRaises(SystemExit):
                    run(tool, str(self.root/'nothing'/'*.txt'), '--out', self.root/'plots')

    def test_redshift_selection(self):
        files = self.paths('gr', 'pofk')
        self.assertEqual(list(pofk.spectra(files, None, [0.])), ['0.000'])
        self.assertEqual(list(pofk.spectra(files, None)), ['1.000', '0.000'])

    def test_selected_wavenumbers_and_unmatched_reference(self):
        run(growth, *self.files('cubic', 'growth'), '--reference', *self.files('gr', 'growth'),
            '--wavenumbers', '0.1', '--out', self.root/'one-k')
        self.assert_png(self.root/'one-k'/'growth.png')
        with self.assertRaises(SystemExit):
            run(growth, *self.files('cubic', 'growth'), '--wavenumbers', '5', '--out', self.root/'one-k')

    def test_spare_panel_holds_the_legend_and_titles_are_optional(self):
        for z in (2., 3., 4.):
            write(self.root/'gr'/'output'/f'pofk_gr_cb_z{z:.3f}.txt', 'k P', (np.logspace(-1, 0, 8), np.ones(8)))
            write(self.root/'cubic'/'output'/f'pofk_cubic_cb_z{z:.3f}.txt', 'k P', (np.logspace(-1, 0, 8), np.ones(8)))
        self.assertEqual(run(pofk, *self.files('cubic', 'pofk'), '--reference', *self.files('gr', 'pofk'),
                             '--label', '$f_\\phi$ = 1', '--reference-label', '$\\Lambda$CDM', '--no-title',
                             '--out', self.root/'five'), 0)
        self.assert_png(self.root/'five'/'pofk.png')

    def test_reference_labels_become_safe_subscripts(self):
        self.assertEqual(common.subscript('LCDM'), r'{\mathrm{LCDM}}')
        self.assertEqual(common.subscript(r'$\Lambda$CDM'), r'{\Lambda\mathrm{CDM}}')
        self.assertEqual(common.subscript('f_phi 1'), r'{\mathrm{f\_phi\ 1}}')

    def test_out_can_name_the_figure_file(self):
        gr = self.files('gr', 'background')
        self.assertEqual(run(background, *gr, '--out', self.root/'flat'/'background-gr.pdf'), 0)
        self.assertTrue((self.root/'flat'/'background-gr.pdf').read_bytes().startswith(b'%PDF'))
        self.assertEqual(run(background, *gr, '--out', self.root/'flat'/'b.png', '--format', 'png'), 0)
        self.assert_png(self.root/'flat'/'b.png')
        for out, extra in ((self.root/'flat'/'b.png', ['--format', 'pdf']), (self.root/'flat'/'b.jpg', [])):
            with self.subTest(out=out.name), self.assertRaises(SystemExit):
                run(background, *gr, '--out', out, *extra)

    def test_unmatched_redshifts_and_wavenumbers(self):
        cubic_pofk, gr_pofk = self.paths('cubic', 'pofk'), self.paths('gr', 'pofk')
        cubic_growth, gr_growth = self.paths('cubic', 'growth'), self.paths('gr', 'growth')
        with self.assertRaises(SystemExit):
            run(pofk, *self.files('cubic', 'pofk'), '--redshifts', '5', '--out', self.root/'none.png')
        # A reference sharing no redshift or k with the run cannot be compared.
        for tool, files, reference in ((pofk, cubic_pofk[:1], gr_pofk[1:]), (growth, cubic_growth[:1], gr_growth[1:])):
            with self.subTest(tool=tool.__name__), self.assertRaises(SystemExit):
                run(tool, *files, '--reference', *reference, '--out', self.root/'none.png')
        # A reference missing some of them is plotted where it overlaps, with a warning.
        for tool, files, reference in ((pofk, self.files('cubic', 'pofk'), gr_pofk[:1]),
                                       (growth, self.files('cubic', 'growth'), gr_growth[:1])):
            with self.subTest(tool=tool.__name__), self.assertLogs(level='WARNING'):
                self.assertEqual(run(tool, *files, '--reference', *reference,
                                     '--out', self.root/f'{tool.__name__}.png'), 0)

    def test_growth_grid_with_several_rows(self):
        k = ('0.01', '0.05', '0.1', '0.5', '1.0')
        a = np.geomspace(1e-3, 1, 20)
        for name in ('gr', 'cubic'):
            for wavenumber in k:
                write(self.root/'many'/name/f'gravitymodel_{name}_k{wavenumber}.txt', 'a GeffG(a,k) GG4_GN(a) D1(a,k)',
                      (a, 1+0*a, 1+0*a, a))
        files = {name: str(self.root/'many'/name/'*.txt') for name in ('gr', 'cubic')}
        self.assertEqual(run(growth, files['cubic'], '--reference', files['gr'],
                             '--out', self.root/'many.png'), 0)
        self.assert_png(self.root/'many.png')

    def test_ratios_only_where_the_reference_has_data(self):
        a = np.geomspace(1e-4, 1, 9)
        reference = np.geomspace(1e-3, 1, 7)
        ratio = common.interpolate_on(a, reference, reference**-2)
        self.assertTrue(np.all(np.isnan(ratio[a < 1e-3*(1-1e-12)])))
        np.testing.assert_allclose(ratio[a >= 1e-3*(1-1e-12)], a[a >= 1e-3*(1-1e-12)]**-2, rtol=1e-12)
        late = np.geomspace(1e-3, 1, 50)
        write(self.root/'late'/'cosmology_late.txt', 'a H/H0 dlogH/dloga OmegaM OmegaLambda',
              (late, np.sqrt(.3/late**3+.7), -1.5+0*late, .3/late**3/(.3/late**3+.7), .7/(.3/late**3+.7)))
        self.assertEqual(run(background, *self.files('cubic', 'background'), '--reference',
                             self.root/'late'/'cosmology_late.txt', '--out', self.root/'late.png'), 0)
        self.assert_png(self.root/'late.png')

    def test_density_fractions_keep_the_physical_range(self):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        a = np.geomspace(1e-4, 1, 30)
        # Fractions far above 1 at early times, as when H is held below its table.
        write(self.root/'held'/'cosmology_held.txt', 'a H/H0 dlogH/dloga OmegaM OmegaLambda',
              (a, 1/a, -1+0*a, np.where(a < 1e-3, 3000., .7), .3+0*a))
        with unittest.mock.patch.object(plt, 'close'):
            self.assertEqual(run(background, self.root/'held'/'cosmology_held.txt', '--out', self.root/'held.png'), 0)
        omega = plt.gcf().axes[2]
        self.assertEqual(omega.get_ylim(), background.FRACTION_RANGE)
        self.assertIn(0., omega.get_yticks())
        self.assertIn(1., omega.get_yticks())
        plt.close('all')

    def test_a_range_limits_the_plotted_scale_factors(self):
        table = {'a': np.array([1e-4, 1e-3, 1e-2, 1.]), 'H/H0': np.arange(4.)}
        np.testing.assert_array_equal(common.within(table, (1e-3, 1e-2))['a'], [1e-3, 1e-2])
        self.assertIs(common.within(table, None), table)
        make_frontend(self.root/'frontend'/'cubic', 'cubic')
        folder = self.root/'frontend'/'cubic'
        for tool, argv in ((background, self.files('cubic', 'background')),
                           (growth, self.files('cubic', 'growth')),
                           (frontend, [f"{folder/'cubic_test_expansion.txt'}:{folder/'cubic_test_force.txt'}"])):
            with self.subTest(tool=tool.__name__):
                self.assertEqual(run(tool, *argv, '--a-range', '1e-3', '1', '--out', self.root/'r.png'), 0)
                self.assertEqual(run(tool, *argv, '--a-range', '1e-3', '--out', self.root/'r.png'), 0)
                for bad in (['1', '1e-3'], ['0', '1'], ['2'], ['1e-3', '0.1', '1']):
                    with self.assertRaises(SystemExit):
                        run(tool, *argv, '--a-range', *bad, '--out', self.root/'r.png')
        with self.assertRaises(SystemExit):
            run(background, *self.files('cubic', 'background'), '--a-range', '2', '3', '--out', self.root/'r.png')

    def test_background_with_several_runs(self):
        make_output(self.root/'more'/'output', 'more', scale=1.05)
        runs = [*self.files('cubic', 'background'), *sorted((self.root/'more'/'output').glob('cosmology_*.txt'))]
        self.assertEqual(run(background, *runs, '--reference', *self.files('gr', 'background'),
                             '--label', '$f_\\phi=0.5$', '$f_\\phi=1$', '--out', self.root/'several.png'), 0)
        self.assertEqual(run(background, *runs, '--out', self.root/'several-alone.png'), 0)
        self.assert_png(self.root/'several.png')
        with self.assertRaises(SystemExit):
            run(background, *runs, '--label', 'only one', '--out', self.root/'several.png')

    def test_several_runs_of_pofk_and_growth(self):
        make_output(self.root/'more'/'output', 'more', scale=1.05)
        for tool, name in ((pofk, 'pofk'), (growth, 'growth')):
            with self.subTest(tool=name):
                both = [*self.files('cubic', name), *self.files('more', name)]
                self.assertEqual(run(tool, *both, '--reference', *self.files('gr', name),
                                     '--label', 'a', 'b', '--out', self.root/f'{name}-both.png'), 0)
                self.assertEqual(run(tool, *both, '--out', self.root/f'{name}-alone.png'), 0)
                with self.assertRaises(SystemExit):
                    run(tool, *both, '--label', 'one', '--out', self.root/f'{name}-both.png')
        # The reference may also be given as a list of files.
        self.assertEqual(run(pofk, *self.files('cubic', 'pofk'), '--reference', *self.paths('gr', 'pofk'),
                             '--out', self.root/'list.png'), 0)

    def test_single_file_runs_from_different_folders(self):
        # One file per run at the same redshift is a legitimate comparison, not an expanded wildcard.
        z0 = [self.paths(name, 'pofk')[-1] for name in ('cubic', 'gr')]
        self.assertEqual(run(pofk, *z0, '--out', self.root/'z0.png'), 0)

    def test_frontend_several_models_without_reference(self):
        for model in ('one', 'two'):
            make_frontend(self.root/'fe'/model, model)
        pairs = [f"{self.root/'fe'/m/f'{m}_test_expansion.txt'}:{self.root/'fe'/m/f'{m}_test_force.txt'}"
                 for m in ('one', 'two')]
        self.assertEqual(run(frontend, *pairs, '--out', self.root/'fe.png'), 0)

    @unittest.skipIf(os.name == 'nt', 'Windows does not allow colons in file names')
    def test_ambiguous_pairs_are_refused(self):
        # x:y:z splits into existing files at both colons: x + y:z, and x:y + z.
        for name in ('x', 'y:z', 'x:y', 'z'):
            (self.root/name).write_text('1 1 1\n')
        with contextlib.chdir(self.root), self.assertRaises(SystemExit):
            frontend.pair('x:y:z', frontend.common.parser('test'))

    def test_ratios_of_columns_that_cross_zero(self):
        x = np.array([1., 2., 4.])
        np.testing.assert_allclose(common.interpolate_on(x, np.array([1., 4.]), np.array([-1., 1.])), [-1., 0., 1.], atol=1e-12)

    def test_several_runs_over_two_grid_rows_and_missing_components(self):
        k = np.logspace(-1, 0, 8)
        for name in ('cubic', 'gr'):
            for z in (2., 3., 4.):
                write(self.root/name/'output'/f'pofk_{name}_cb_z{z:.3f}.txt', 'k P', (k, np.ones(8)))
        self.assertEqual(run(pofk, *self.files('cubic', 'pofk'), *self.files('gr', 'pofk'),
                             '--out', self.root/'rows.png'), 0)
        # A second run without the first run's Lambda column still plots its other fractions.
        a = np.geomspace(1e-3, 1, 20)
        write(self.root/'nolambda'/'cosmology_nolambda.txt', 'a H/H0 dlogH/dloga OmegaM',
              (a, a**-1.5, -1.5+0*a, 1+0*a))
        self.assertEqual(run(background, *self.files('gr', 'background'), self.root/'nolambda'/'cosmology_nolambda.txt',
                             '--out', self.root/'nolambda.png'), 0)

    def test_header_names_keep_units(self):
        table = read_table(self.root/'gr'/'output'/'pofk_gr_cb_z0.000.txt')
        self.assertEqual(list(table), ['k (h/Mpc)', 'Pcb(k) (Mpc/h)^3',
                                       'Pcb_linear(k) (Mpc/h)^3', 'Pcb_NL(k) (Mpc/h)^3'])


if __name__ == '__main__':
    unittest.main()
