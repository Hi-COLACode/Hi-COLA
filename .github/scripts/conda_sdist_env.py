"""Export the tested sdist version, URL and SHA-256 to GITHUB_ENV for the conda recipe."""
from email.parser import Parser
import hashlib
import os
from pathlib import Path
import zipfile
from packaging.version import Version

wheels = list(Path('dist').glob('*.whl'))
archives = list(Path('dist').glob('*.tar.gz'))
if len(wheels) != 1 or len(archives) != 1:
    raise RuntimeError('Expected exactly one tested wheel and source archive')
with zipfile.ZipFile(wheels[0]) as wheel:
    metadata = [name for name in wheel.namelist() if name.endswith('.dist-info/METADATA')]
    if len(metadata) != 1:
        raise RuntimeError('Expected exactly one distribution metadata file')
    version = str(Version(Parser().parsestr(wheel.read(metadata[0]).decode())['Version']))
archive = archives[0].resolve()
settings = {
    'HICOLA_VERSION': version,
    'HICOLA_SDIST_URL': archive.as_uri(),
    'HICOLA_SDIST_SHA256': hashlib.sha256(archive.read_bytes()).hexdigest(),
}
with open(os.environ['GITHUB_ENV'], 'a', encoding='utf-8') as stream:
    for key, value in settings.items():
        stream.write(f'{key}={value}\n')
