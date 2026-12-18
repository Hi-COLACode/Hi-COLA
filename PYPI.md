# Hi-COLA frontend

Hi-COLA runs fast, approximate N-body simulations of non-linear structure formation in reduced Horndeski gravity (Horndeski theories with luminal gravitational waves).

This package is the Python frontend. Given a Lagrangian, it solves for the cosmological background, linear growth and screened fifth force, and writes the tables used by the simulation backend. It also provides plotting tools.

```sh
pip install hicola-frontend
```

Import it as `HiCOLA`. The compiled simulation backend, COLASolver, is not included; see the [documentation](https://hi-colacode.github.io/Hi-COLA/) for how to install it with conda or build it.

If you use Hi-COLA in your research, please cite [the paper introducing it](https://iopscience.iop.org/article/10.1088/1475-7516/2023/03/040) ([preprint](https://arxiv.org/abs/2209.01666)).

Hi-COLA is licensed under the [GNU General Public License, version 3](https://github.com/Hi-COLACode/Hi-COLA/blob/Hi-COLA_public/LICENSE).
