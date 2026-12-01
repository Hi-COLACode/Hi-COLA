"""Hi-COLA frontend."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("hicola-frontend")
except PackageNotFoundError:
    # Imported from a source tree that has not been installed.
    __version__ = "0.0.0"

__all__ = ["__version__"]
