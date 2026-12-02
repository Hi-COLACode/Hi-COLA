"""Install the built wheel and run a frontend calculation against the installed package."""
import os
from pathlib import Path
import subprocess
import sys
import textwrap

# The calculation runs in a fresh interpreter so it imports the
# installed wheel.
calculation = textwrap.dedent('''\
import os, pathlib, sys
assert os.environ.get("MPLBACKEND") == "Agg"
from HiCOLA.Frontend import expression_builder as eb
# Imported module must resolve beneath the active sys.prefix,
# i.e. it is the installed package, not a stray source copy.
prefix = pathlib.Path(sys.prefix).resolve()
pathlib.Path(eb.__file__).resolve().relative_to(prefix)
# Frontend symbolic calculation exercise:
# d/dX (X^3 * phi^2) == 3 X^2 phi^2
import sympy as sym
expr = eb.K_func(eb.X**3 * eb.phi**2, "X")
assert sym.expand(expr - 3*eb.X**2*eb.phi**2) == 0, \
    "unexpected derivative: " + str(expr)
print("smoke OK:", eb.__file__)
''')

artifact_directory = Path(os.environ['ARTIFACT_DIRECTORY']).resolve()
wheels = list((artifact_directory / 'original').glob('*.whl'))
if len(wheels) != 1:
    raise RuntimeError(f'Expected one built wheel, found {wheels}')
subprocess.run([
    # Dependencies come from the wheel's metadata, as for a user install;
    # --only-binary stops pip compiling them from source.
    sys.executable, '-m', 'pip', 'install', '--only-binary', ':all:', str(wheels[0]),
], check=True)
subprocess.run([sys.executable, '-c', calculation], check=True)
