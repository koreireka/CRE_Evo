# Main figures: panel layout (own summary of the preprint captions)

Source: bioRxiv 10.1101/2025.06.10.658850 (v1 captions, condensed). Used to assign notebooks and exported plot files to panels.

| Fig | Panel | Content |
|---|---|---|
| 1 | A | occupancy of every possible site of a CRE (mismatches k, energy eps, concentration); total input = sum over sites |
| 1 | B | cognate / noncognate input -> expression via GP map (slope delta, threshold mu); fitness favours high ON, low OFF expression (alpha) |
| 2 | A | fitness trajectories of replicate runs at three thresholds mu, with averages |
| 2 | B | adapted / neutral mismatch-distribution ratios, cognate and noncognate TFs vs k |
| 2 | C | site composition of evolved CREs vs mu (mismatch make-up of the sites providing 90% of cognate input) |
| 2 | D | adaptation rate vs mu with and without crosstalk (n = 0). L=256, l=8, n=3, eps=3, alpha=1, N=100 |
| 3 | A-B | (rho_ON, rho_OFF) plane; Monte Carlo sampling of random sequences |
| 3 | C | information D(mu) with simulated rate vs mu |
| 3 | D | simulated vs IT-optimal threshold over eps, l |
| 3 | E | rates at IT-optimal thresholds over N, alpha |
| 3 | F | optimal D vs eps, l (approaching the IT bound) |
| 3 | G-I | site contributions (l = 6, 12); number of significant sites vs eps; fraction of mismatches in them |
| 3 | J | optimal D vs number of noncognate TFs n |
| 4 | A | information over (mu, cmax), sharp threshold; dotted low-concentration limit, star = IT optimum |
| 4 | B | adaptation rate over (mu, cmax): sharp threshold (left), smooth delta = 4 (right) |
| 4 | C | fractional contributions of binding sites at the optimum, sharp (top) and smooth (bottom) |
| 4 | D | adaptation rate for different l, eps and n (mu, cmax optimised per case) |
| 4 | E | optimal rate vs N and alpha; drift dominates at low N*alpha, scaling regime at N*alpha >> 1. Baseline L=256, l=6, n=8, R=2, eps=3, alpha=1 |
| 5 | A | adapted cognate / noncognate mismatch distributions vs binomial neutral distribution; D_mm = 16.5 bits |
| 5 | B | adapted vs neutral fitness distributions (neutral from 1e8 random sequences) |
| 5 | C | adaptation rate decays exponentially with mismatch information over regulatory parameters |
| 5 | D | D_mm and D_fit for smooth (delta = 4) and sharp thresholds at the optima; right axis: equivalent number of functional CREs per 1e6 random sequences |
| 6 | A | rates: synergy eta = 3, homodimer Ec = -4, non-cooperative l = 6 and 12 |
| 6 | B | optimal maximal concentrations normalised to the non-cooperative l = 6 reference |
| 6 | C | number of significant binding sites by mismatch count; percentages = share of input from sites with occupancy > 0.5 |
