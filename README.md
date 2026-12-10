# nwsbm

<!--version-->**Version 1.4.1** (released 10 December 2026)<!--/version-->

Stochastic block models for networks in Stata, fitted by variational EM in a native C plugin. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwsbm` sorts the actors of a network into blocks of actors that tie to the others in the same way, and estimates how likely ties are within and between the blocks. The number of blocks is chosen by the integrated classification likelihood (ICL). It follows the R packages `sbm` and `blockmodels` (objective, ICL, model names) and `greed` (degree-corrected model, exact ICL).

- Stochastic block models for undirected and directed one-mode networks, and the latent block model for two-mode networks; Bernoulli, Poisson and Gaussian ties; missing ties are left out.
- Degree-corrected Poisson model, dyadic covariates (networks and differences of node variables) with standard errors, node covariates of the block memberships, zero-inflated models.
- Multiplex (several networks on the same actors, also two-mode layers), multipartite and dynamic block models.
- `icl(exact)`, `greedy` search, spectral, split, merge and random starts evaluated in parallel threads.
- `estat icl`, `estat blocks`, `estat fitted`, `estat simulate`, `estat gof`, `estat bootstrap`, memberships with `generate()`, plots (`nwsbmplot`) and dialogs (`db nwsbm`).

## Install

Install the core package first, then nwsbm (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwsbm, from(https://raw.githubusercontent.com/thomas-u-grund/nwsbm/main/) replace
```

`nwsbm` needs nwcommands (core) version 3.26.0 or later. `nwinstall, modelpkg(nwsbm)` installs it from within the core, and `nwinstall, everything` installs the core and all seven model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwsbm/vX.Y.Z/)` (the tags are listed under Releases). `nwsbm version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwsbm)` and `nwinstall, buildmata(nwsbm)` rebuild them.

## Example

Zachary's karate club (shipped with the core, loaded with `nwwebuse`): fit block models with one to four blocks and let the ICL choose.

```stata
. nwwebuse zachary, nwclear
. nwsbm zachary_bin, maxblocks(4) seed(1) generate(block) replace
. estat icl
```

```
Model selection by the integrated classification likelihood, bernoulli model
----------------------------------------------------------------------------
      Blocks |          ICL           J          PL           H  parameters
-------------+--------------------------------------------------------------
          1  |      -229.37     -226.20     -226.20        0.00           1
          2* |      -206.06     -193.95     -194.80        0.85           3
          3  |      -216.63     -189.07     -194.11        5.05           6
          4  |      -218.32     -177.58     -181.38        3.80          10
----------------------------------------------------------------------------
* selected by the largest ICL (ties within 1e-9: fewest blocks)
```

The two selected blocks are a small, dense core (5 actors) and a sparse periphery (29 actors). `generate(block)` stores the memberships; `nwsbmplot, type(matrix)` draws the blocked adjacency matrix.

## Compared with the R packages

`nwsbm` fits the model configurations of R `sbm` 1.0.0 and `blockmodels` 1.2.1, and the degree-corrected model of `greed` 0.6.2. On the test networks the number of blocks, the memberships (adjusted Rand index 1) and the ICL agree with `sbm` and `blockmodels` for Bernoulli, Poisson, Gaussian and two-mode networks, with and without covariates, and for multiplex fits; the exact ICL and the degree-corrected model agree with `greed`. It is not a full replacement for the R packages. The limits are named in the manual and on the website: for example, degree correction is Poisson-only (as in R), the exact ICL is not available for the Bernoulli and Poisson covariate models, and covariates and degree correction are not available in multiplex and dynamic fits. `greed` can find a partition a node or two better than the variational partition at which `icl(exact)` is evaluated. The package is young: use it alongside the R packages where the result matters, and report what you find.

## Documentation

- Manual (PDF with the worked examples): `manual/nwsbm_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.24398296>.
- Help in Stata: `help nwsbm` once installed.
- Website: <https://nwcommands.org/nwsbm/> (what it is, install, tutorials, how to cite), [speed compared with sbm and blockmodels](https://nwcommands.org/nwsbm/speed/)
- Tutorials: <https://nwcommands.org/tutorials/nwsbm/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.24398296>, together with the package version printed by `nwsbm version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with R `sbm`, `blockmodels` and `greed` are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwsbm/issues). Please include the output of `nwsbm version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
