# Erdős sprint 2: results and review
13 December 2026. “NEW-VERIFIED” means independently checked here and no exact earlier match found in the public screen described in NOVELTY_LOG.md. It does not mean peer-reviewed, Lean-formalized, or guaranteed first. No main Erdős conjecture is claimed fully solved.

## Strongest theorem: #1095

**Unconditional, internally audited.** Let g(k) be the first n > k+1 such that all prime factors of binomial(n,k) exceed k. The four-block Fourier sieve proves

    limsup [log g(k) / k] ≤ C < 0.587.

The rational certificate gives C < 0.586936, versus 0.664348810… in sprint 1. More strongly, for any fixed ε > 0, every sufficiently large k and every interval of length at least exp((C+ε)k) have the predicted relative density of admissible n. The proof uses exact Fourier moments of digit intervals and injective projections of the near-resonant vectors. [Yang and Davis](https://itsdavis.com/solved-conjectures/results/erdos-1095-uniform-lcm/proof/) already handled the LCM comparison; we do not claim that verdict. The conjectural k/log k scale remains open. Held out of the strict tally because of close recent work. Read 1095/1095_packing.md and 1095/1095_referee.md.

## Six scoped results

| Problem | Result | Label | Located frontier | Independent check |
|---|---|---|---|---|
| [#1093](https://www.erdosproblems.com/1093) | Sharp log-LCM constants for three and four Pascal-row entries; unique asymptotic maximizing positions. | NEW-VERIFIED | [Jarosz](https://isitsolved.com/journal/2611.00189/erdos-1093-nine-new-deficiency-1-pairs-for-126-k-200-two) concerns deficiency and finite search; no matching fixed-row extrema found. | Two exact finite optimizers in C++/Python and a separate analytic tail audit. |
| [#404](https://www.erdosproblems.com/404) | 53 conservatively new exact even-start cases at p=2 and a stronger normalized periodicity theorem. | NEW-VERIFIED | [Kitamura's table and Appendix](https://github.com/KitaKen1/erdos-404-p2-landscape); named a=510 and potential periodic lifts excluded. | Separate paired normalization and direct modular decisions at K and K+1. |
| [#1063](https://www.erdosproblems.com/1063) | 19 additional exact minima, k=121–139; rechecked all earlier 76–120. | NEW-VERIFIED | [OEIS through 59](https://oeis.org/A389360), [Dream Walk through 75](https://stacker.news/c2dcad6034/all), private sprint 1 through 120. | Different local criteria and CRT wheel / meet-in-the-middle searches; direct integer witness checks. |
| [#1106](https://www.erdosproblems.com/1106) | F(n)>n exactly certified for 116≤n≤500,000. | NEW-VERIFIED | [Public frontier 10,100](https://www.erdosproblemaday.com/day/1106-partition-prime-frontier); private sprint 1 through 250,000. | Independent partition recurrences and two distinct gcd/remainder tests. |
| [#1204](https://www.erdosproblems.com/1204) | 39 further minimum sums, exact through k=189. | NEW-VERIFIED | [Public minimum-sum table through 22](https://www.erdosproblemaday.com/report/1204), private sprint 1 through 150. | Batched and separate branch-and-bound implementations. |
| [#393](https://www.erdosproblems.com/393) | 70 further dual-discovery exact widths, n=801–870. | NEW-VERIFIED | [Finite public table through 100](https://www.erdosproblemaday.com/report/393); the [December asymptotic work](https://www.erdosproblemaday.com/day/393-abc-in-lean-factorial-span-rebuilt) is a different statement. | GMP subset search versus integer separating certificates. |

- **#1093.** For three entries, the log-LCM maximum has leading coefficient 0.975658185510…, at sorted reflected index ratios (1/3, 2/5, 1/2). For four, it is 0.987618554351…, at (1/7, 1/3, 2/5, 1/2). These imply upper coefficients 0.32521939517… and 0.24690463859… on log(n)/k for deficiency at least three and four. The sharpness applies to the LCM problems, not to the admissible pairs themselves. The previous two-entry theorem also passed independent review.
- **#404.** Exact for all 128 even starts 258–512, but only 53 enter the strict tally. Examples: f(286,2)=668 and f(512,2)=524. With even a, t=v₂(a+2), and finite g=f(a,2)−v₂(a!), the normalized depth g is constant on a modulo 2^(g+1−t). This improves the old 2^g period when t>1, without settling finiteness for all a.
- **#1063.** At k=139 the exact minimum is 7,179,634,687,138,597,002. The primary algorithm extends through 150 with direct witness and negative-cap checks; only the consecutively dual-checked block through 139 counts.
- **#1106.** Both programs certify a new prime at every step after p(116) within the checked range; the base count is F(116)=117. This is not a table of exact F values or a proof of the eventual inequality.
- **#1204.** At 189, the optimum sum is 106,078 versus greedy’s 107,492. First greedy failure at 93 is now independently confirmed, along with 100 and 150. One batch solver extends through 220, but only rows through 189 enter the tally.
- **#393.** The width at 870 is 864. Exact certificate checking extends through 1027, but only 801–870 is counted as dual discovery. Nothing here depends on abc. Six additional first-sprint sample minima passed the independent audit.

## Corrections and other work
- **#1103 — INDEPENDENT-DERIVATION.** The novelty implication in sprint 1 is withdrawn. [The December 1 Zenodo record](https://zenodo.org/records/24711180) already gives one infinite squarefree-sum set at the Konyagin scale. See 1103/PRIORITY.md for the method overlap and short-window distinction.
- **#1084 — INDEPENDENT-DERIVATION.** Integer-only certificates give the unrestricted maximum 33 for 12 balls. [Reid already asserted that value](https://arxiv.org/abs/1603.08201). The additional 13-ball check gives 36≤c₃(13)≤38, weaker than Reid's asserted exact 36. No numerical novelty credit.
- **#1056 — documentation only.** Singleton-convention minima removed from the tally. Draft issue included, not filed.
- **#1184 and the sprint-one abc refinement — CONDITIONAL.** Not counted.

The package includes certificates, source, logs, checksum manifest, offline replay, b-file drafts and forum drafts. Nothing was posted or submitted.
