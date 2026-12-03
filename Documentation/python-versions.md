# Python versions

CI tests every version listed in `python-versions` in `.github/actions/each-python/action.yml`, on Linux, macOS, and Windows. One job per operating system runs all of the versions and reports each result in its job summary. The supported minimum and the version used for builds are set separately.

## Add or drop a tested version

| File | Update |
| --- | --- |
| `.github/actions/each-python/action.yml` | `python-versions` |
| `Documentation/development.md` | Version range under [Tests](development.md#tests) |
| `README.md` | Python version badge |

Before adding a version, check that the dependencies publish wheels for it on Linux, macOS, and Windows; the wheel checks do not build dependencies from source.

When dropping the **oldest** version, also update:

| File | Update |
| --- | --- |
| `pyproject.toml` | `requires-python` |
| `.github/conda/meta.yaml` | `skip` selector, such as `py<311` |
| `Documentation/installation.md` | Minimum version |

Choose the next release number under the [versioning policy](versioning.md). Required checks do not need updating, because job names contain the operating system and not the Python version.

## Change the build version

The build version is the Python that CI uses to build the packages, collect coverage, and run the regression jobs. It is not the only version that users can install with:

- **pip:** the wheel is pure Python (`py3-none-any`), so the one file installs on every version allowed by `requires-python`, whichever version built it.
- **conda-forge:** conda-forge builds a separate stable package for each Python version it supports, independently of this repository's build version.
- **Development conda packages:** these are built for the build version only. The package contains a compiled solver and installs the frontend for one Python version, so other versions need separate builds.

The build version need not be the oldest or newest supported version, but must change before that version is dropped.

| File | Update |
| --- | --- |
| `.github/workflows/pypi.yml` | `python-version` in the build job, and its step name |
| `.github/workflows/unit-tests.yml` | `python-version` in the coverage job |
| `.github/workflows/conda.yml` | `BUILD_PYTHON`, the only version the development conda packages are built for |
| `.github/workflows/regression-tests.yml` | `python-version` in the summary and particle jobs |
| `Dockerfile` | Base image, such as `python:3.11-bookworm` |
| `RELEASING.md` | Version in the conda-forge verification command |

The documentation has its own version: `python-version` in `.github/workflows/documentation.yml` (two places) and `.github/workflows/links.yml`. Changing its minor version also needs `requirements-docs.lock` recompiled with the matching `--python-version`, and the version on the [documentation page](documentation.md) updated.

Find any remaining references, replacing 3.11 with the version being changed:

```sh
git grep -nE '3\.11|py<?311' -- .github Dockerfile pyproject.toml '*.md'
```
