# Versioning

Hi-COLA aims to follow [Semantic Versioning](https://semver.org/) (`MAJOR.MINOR.PATCH`) on a best-effort basis:

- **MAJOR**: breaking changes to the public Python API or to parameter-file
  formats that existing runs rely on.
- **MINOR**: new features added in a backwards-compatible way.
- **PATCH**: bug fixes and documentation corrections with no behavioural change.

Packaged releases start at `2.0.0`, following the 2023 release `Hi-COLA_v1.0.0`
(tag `first_release`), which predates this policy. Hi-COLA is research software
maintained by a small team, so this is an intention, not a guarantee.

It covers the Python frontend (`HiCOLA.Frontend`), the `hicola-frontend` pip
package, the COLASolver backend (`hi-cola-nbody`) in the `hi-cola` conda packages
and native CMake builds, `HiCOLA.backend`, and the frontend and backend
parameter-file formats. Internal Python functions may have breaking changes in any release.
