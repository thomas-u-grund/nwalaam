# nwalaam

<!--version-->**Version 1.6.0** (released 12 December 2026)<!--/version-->

Autologistic actor attribute models (ALAAMs) for Stata: a binary outcome on the nodes of a fixed network, explained by the network around the nodes. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

An ERGM models the ties of a network; an ALAAM models an *outcome of the actors* (who smokes, who adopts, who is on which side of a split) given a network that is taken as observed. The statistics count the outcome on the network: how many actors have it (`density`), how many ties join two actors who both have it (`contagion`), whether actors with the outcome have many ties (`activity`), triangles, stars, covariates, and more. `nwalaam` follows ALAAMEE (Stivala, Wang and Lomi) and MPNet.

- Undirected, directed and two-mode networks; setting-network, geographic and distance effects; covariates.
- Estimation by stochastic approximation (default, maximum likelihood) or the equilibrium-expectation update of ALAAMEE (`method(ee)`); maximum pseudo-likelihood (`mple`); exact maximum likelihood for up to 24 actors (`method(exact)`); Bayesian estimation (`method(bayes)`).
- Toggle, zero-or-one and snowball-conditional samplers.
- Several outcomes in one model (`nwalaam multi`).
- `predict`, `estat ic`, `estat gof`, `estat mcmcdiag`, `nwalaam simulate`.

## Install

Install the core package first, then nwalaam (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwalaam, from(https://raw.githubusercontent.com/thomas-u-grund/nwalaam/main/) replace
```

`nwalaam` needs nwcommands (core) version 3.29.0 or later. `nwinstall, modelpkg(nwalaam)` installs it from within the core, and `nwinstall, everything` installs the core and all seven model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwalaam/vX.Y.Z/)` (the tags are listed under Releases). `nwalaam version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwalaam)` and `nwinstall, buildmata(nwalaam)` rebuild them.

## Example

The karate club (shipped with the core): which members joined the officer's side of the split, given who is tied to whom?

```stata
. nwwebuse zachary, nwclear
. generate byte faction = (group == 2)
. nwalaam faction zachary_bin, effects(density activity contagion) seed(1)
```

```
-----------------------------------------------------
     faction | Coefficient  Std. err.      z    P>|z|
-------------+---------------------------------------
     density |   .5229171   .9619026     0.54   0.587
    activity |  -.8403725   .3031262    -2.77   0.006
   contagion |   1.484008   .4122756     3.60   0.000
-----------------------------------------------------
All convergence t-ratios are within .1 in absolute value.
```

(Table abridged: the header lines of the output are left out.) Members tend to be on the same side as their neighbours (`contagion`). More examples, on the Glasgow and Lazega data, are in `examples/`.

## Compared with ALAAMEE

Every change statistic agrees with ALAAMEE's to rounding error on random undirected, directed and two-mode networks, with missing values. Where the exact maximum likelihood estimate can be computed by enumeration (the karate club, 2^34 outcome vectors, and a network of 16 actors), the default estimator reproduces it, while the equilibrium-expectation update stops at slightly different values; `method(ee)` is the choice when results are to be compared with ALAAMEE. ALAAMEE is the more complete and the more widely used program. Not available in `nwalaam`: continuous or categorical outcomes and multilevel networks (MPNet has them), and `predict`, `simulate` and `estat gof` after `nwalaam multi`.

## Documentation

- Manual (PDF with the worked examples): `manual/nwalaam_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.24397901>.
- Help in Stata: `help nwalaam` once installed.
- Website: <https://nwcommands.org/nwalaam/> (what it is, install, tutorials, how to cite)
- Tutorials: <https://nwcommands.org/tutorials/nwalaam/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.24397901>, together with the package version printed by `nwalaam version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with ALAAMEE are in `cscripts/` and `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwalaam/issues). Please include the output of `nwalaam version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
