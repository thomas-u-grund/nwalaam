# TODO (nwalaam)

Done: undirected (33) and directed (43) effects in the plugin, checked against their definitions; maximum pseudo-likelihood (= logit);
stochastic approximation (default; agrees with the exact maximum likelihood) and the EE update of ALAAMEE; `nwalaam simulate`, `estat gof`,
`estat mcmcdiag`; tests (see `RELEASING.md`); examples on Glasgow and Lazega.

Done in 0.3.0: two-mode networks and effects, setting / geographic / contagion-distance effects, zero-or-one and snowball-conditional samplers, change statistics tested against ALAAMEE, better SA standard errors.

Open
1. Check ALAAMEE's zero-or-one acceptance ratio against the exact distribution (by reading, it uses Dy / (Dmax - Dy) with Dy counted after the toggle, which differs from the exact ratio by one actor); nwalaam uses the exact ratio.
2. ALAAMEE's outcome-start and simulation conventions in `estat gof` (it starts from random outcomes; nwalaam from the observed ones); ALAAMEE's input and output files and R scripts are not reproduced (deliberate: Stata datasets and `e()` instead).
3. Deliberate non-matches: continuous covariates are not centred (as ALAAMEE); the MPNet change-statistics file of ALAAMEE's `tiny` bipartite example lists C4X-1 values twice those of ALAAMEE's Python (we follow the Python, which agrees with the MPNet observed statistic).
4. EE standard errors on larger networks (documented in the help under the limits of `method(ee)`): on ALAAMEE's simulated 500-node example the EE standard errors for density and activity are too small (EE 0.43 and 0.038 against bootstrap 0.70 and 0.110; SA 0.82 and 0.117). Advise SA or `nwalaam bootstrap` for standard errors.
