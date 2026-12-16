# Citation, licence, and references

## Licence

Hi-COLA is licensed under the [GNU General Public License, version 3](repo:LICENSE) (`GPL-3.0-only`). Bundled third-party code under `HiCOLA/FML` keeps its own licence and notices, including `KDTree` (BSD 3-Clause) and `Plotting` (MIT).

## Citation

Cite the presentation paper when using the code in research:

Bill S. Wright, Ashim Sen Gupta, Tessa Baker, Georgios Valogiannis, Bartolomeo Fiorini, and The LSST Dark Energy Science Collaboration, *Hi-COLA: fast, approximate simulations of structure formation in Horndeski gravity*, JCAP **03** (2023) 040. [Published article](https://iopscience.iop.org/article/10.1088/1475-7516/2023/03/040), [arXiv version](https://arxiv.org/abs/2209.01666).

```bibtex
@article{Wright_2023,
  doi = {10.1088/1475-7516/2023/03/040},
  url = {https://doi.org/10.1088/1475-7516/2023/03/040},
  year = {2023},
  month = {mar},
  volume = {2023},
  number = {03},
  pages = {040},
  author = {Bill S. Wright and Ashim Sen Gupta and Tessa Baker and
            Georgios Valogiannis and Bartolomeo Fiorini and
            The LSST Dark Energy Science Collaboration},
  title = {Hi-COLA: fast, approximate simulations of structure formation
           in Horndeski gravity},
  journal = {Journal of Cosmology and Astroparticle Physics}
}
```

## Hi-COLA applications and validation

- [K-mouflage applications](https://arxiv.org/abs/2407.00855): model-specific use of Hi-COLA beyond its native Vainshtein settings.
- [Comparison of approximate large-scale-structure methods](https://arxiv.org/abs/2406.13667): the comparison exercise linked by the project README.

## COLA, growth, and simulation choices

- [Original COLA method](https://arxiv.org/abs/1301.0322).
- [Modified-gravity COLA and LPT](https://arxiv.org/abs/1703.00879), [related modified-gravity implementation](https://arxiv.org/abs/1705.08165).
- [COLA mesh and time-stepping accuracy study](https://arxiv.org/abs/1509.04685).
- [FML COLA solver documentation](https://fml.wintherscoming.no/nbodycode.php).

## Initial-condition statistics

- [Paired simulations](https://arxiv.org/abs/1511.04090).
- [Fixed-and-paired initial conditions](https://arxiv.org/abs/1603.05253).
- [Covariance considerations for fixed-and-paired simulations](https://arxiv.org/abs/1903.08518).
- [FML random-field documentation](https://fml.wintherscoming.no/randomfield.php).

## Feedback

Report reproducible problems through the repository's issue tracker. Include the source revision, a minimal input file that reproduces the problem (it need not be your research model), the exact command and working directory, environment, and relevant log excerpt. The team can be contacted at [team.hicola@gmail.com](mailto:team.hicola@gmail.com); individual researcher contact details are in the papers.
