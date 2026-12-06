* Predicted probabilities, information criteria, Bayesian estimation, exact likelihood and several outcomes
clear all
set linesize 90
log using out/new_predict.txt, text replace
nwwebuse glasgow, nwclear
generate byte smoker1 = (smoke1 > 1)
nwalaam smoker1 glasgow1, effects(density contagion) seed(20261118)
predict double psmoke, pr
summarize psmoke
estat ic
log close
log using out/new_bayes.txt, text replace
nwalaam smoker1 glasgow1, effects(density contagion) method(bayes) bayesiter(2000) bayesburn(1000) seed(20261118)
estat ic
log close
log using out/new_exact.txt, text replace
clear
set seed 20261118
nwrandom 12, prob(.3) undirected name(small)
generate byte yy = (_n <= 5)
nwalaam yy small, effects(density contagion) method(exact)
estat ic
log close
log using out/new_multi.txt, text replace
clear
import delimited "data/karate_edges.csv", clear
nwfromedge from to, undirected name(karate)
import delimited "data/karate_nodes.csv", clear
quietly nwdegree karate, generate(deg)
quietly summarize deg, detail
generate byte hub = (deg > r(p50))
nwalaam multi faction hub karate, specific(contagion) cross(cooccur) seed(20261118)
log close
