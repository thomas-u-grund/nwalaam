# nwalaam against ALAAMEE and MPNet: effects and features (checked 2026-12-05)

## ALAAMEE (Stivala, Wang, Lomi; python/ of https://github.com/stivalaa/ALAAMEE, read on 2026-12-05)
Every change-statistic function of the three modules has an nwalaam effect (names in `manual/app_translation.tex`):
- `changeStatisticsALAAM.py` (undirected, 30 functions: density, activity, two-star, three-star, partner-activity two-path,
  T1/T2/T3, contagion, indirect-partner attribute, partner-attribute activity, partner-partner attribute, the attribute effects
  oOb/o_Ob/oOc/o_Oc/oO_Osame/oO_OsameContagion/oO_Odiff, setting homophily, GW activity, geographic homophily, contagion distance,
  same/diff partner activity and indirect, alter binary two-stars, GW/log/power contagion);
- `changeStatisticsALAAMdirected.py` (36 functions, listed in the help under directed networks);
- `changeStatisticsALAAMbipartite.py` (20 functions, listed in the help under two-mode networks).
nwalaam has more: threshold, fraction and share contagion and exposure effects, `zone()` snowball conditional sampler (ALAAMEE has it too).
ALAAMEE's two-mode support is for undirected networks only; so is nwalaam's.

## MPNet (Wang, Robins, Pattison, Koskinen; Windows program, closed source)
The manual (melnet.org.au/s/MPNetManual.pdf) could not be fetched from this machine, so MPNet's own effect list was NOT checked.
What the comparison table of Stivala, Wang and Lomi (2024, Table 6) says that MPNet has and ALAAMEE does not: **multilevel networks**.
nwalaam has no multilevel networks either. Effects of MPNet that ALAAMEE lacks: unknown without the manual (the manual of nwalaam
says so); someone with MPNet should list them against `help nwalaam`.

## Added in this batch (against the gap report of 2026-12-05)
exact likelihood (`method(exact)`), information criteria (`estat ic`), `predict`, Bayesian estimation (`method(bayes)`, exchange
algorithm), `cutoff()` for valued ties. Checked against independent enumerations and the exact posterior, not against another program
(neither ALAAMEE nor MPNet offers them).

## Not implemented, with the reason
- **Continuous or categorical outcome.** Neither ALAAMEE nor MPNet has statistics for them (both are binary-outcome programs);
  there is nothing to match, and a made-up model would be unchecked. A categorical outcome with K levels is not K-1 binary ALAAMs
  (the conditional distribution is multinomial). Needs a published specification first.
- **Several outcomes in one model (multivariate ALAAM).** NOW AVAILABLE as `nwalaam multi` (added 2026-12-05); see its help. Realised as one ALAAM on a stacked network: R copies of the actors
  (block-diagonal network), one setting network linking the copies of the same actor (co-occurrence of outcomes), one linking the
  copy of an actor to the copies of its neighbours (cross-contagion), outcome-specific densities through indicator covariates
  (`ego()`), and `settinghomophily()` on the block of one outcome for outcome-specific contagion.
  Not reproduced: outcome-specific coefficients for effects other than the listed ones, directed and two-mode networks, post-estimation (predict, simulate, gof).
- **Several (multilevel) networks.** MPNet only. Not available.
- **Bayes: other priors, several chains.** One normal prior; run `nwalaam` with different `seed()` for several chains.
