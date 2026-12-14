# Priority screen | 13 December 2026
Cutoff for new exact subquestions: 14 October 2026. No search proves absolute priority. Public sources sometimes disagree; distinctions below matter. No platform was contacted.

For each term below I ran grouped indexed searches against erdosproblems.com (problem page and forum), erdosproblems.ai (claim and wiki), teorth/erdosproblems, GitHub, Zenodo, arXiv, Google Scholar indexed domain, OEIS, Erdos Problem a Day, itsdavis and isitsolved. The suffix "after:2026-10-13" was also searched independently. Individual agents read narrower sources alongside these. Some direct Bloom paths returned 403 and Scholar endpoints 429; their snippets and alternate source links are not equivalent to a live authoritative search. GitHub source trees and known primary papers were checked directly when accessible. No claim of exhaustive coverage, especially for unindexed repos, October/December forum comments and Scholar.

| Problem | Keywords | Query pattern |
|---|---|---|
| #404 | Kitamura factorial 256 512 | "404" "Erdős" + key phrase; after:2026-10-13 |
| #1063 | A389360 exactly one binomial 75 150 | "1063" "Erdős" + key phrase; after:2026-10-13 |
| #1093 | Pascal row maximum least common multiple three four binomial coefficients | "1093" "Erdős" + key phrase; after:2026-10-13 |
| #1106 | partition prime frontier 500000 250000 | "1106" "Erdős" + key phrase; after:2026-10-13 |
| #1204 | admissible minimum mean exact 150 200 220 | "1204" "Erdős" + key phrase; after:2026-10-13 |
| #1095 | Erdos Selfridge exponent .664 Fourier Yang Davis | "1095" "Erdős" + key phrase; after:2026-10-13 |
| #1084 | contact number twelve thirteen spheres 33 38 | "1084" "Erdős" + key phrase; after:2026-10-13 |
| #393 | factorial span exact table 800 900 | "393" "Erdős" + key phrase; after:2026-10-13 |

The [raw OpenAI Math manuscript index](https://raw.githubusercontent.com/openai/math/main/CONTENTS.md) was also screened by numbers and phrases, and the [teorth contribution wiki](https://github.com/teorth/erdosproblems/wiki/AI-contributions) checked for names/phrases. Distinguish the index from formal-conjectures, which often contains just a statement and not a proof.

## Load-bearing prior sources and decisions
- **404:** [Kitamura's July exact-table record](https://erdosproblems.ai/wiki/problems/factorials_binomials/E0404/claims/2026_07_07_kitamura) and the [live code and Appendix](https://github.com/KitaKen1/erdos-404-p2-landscape). The latter also reports named outliers/shadow values including a=510. The selected 53 cases exclude this and possible periodic lifts from the older table. The strengthened period lemma is not identical to the earlier stated period. Larger producer-only rows not counted.
- **1063:** [OEIS](https://oeis.org/A389360) links the table through 59; [Dream Walk's July public CRT report](https://stacker.news/c2dcad6034/all) reaches 75. Recent general asymptotic claims are not exact table reports at k≥76. No conflicting exact frontier surfaced in the indexed passes.
- **1093:** [Jarosz](https://isitsolved.com/journal/2611.00189/erdos-1093-nine-new-deficiency-1-pairs-for-126-k-200-two) handles deficiency search and the prior simple exponential bound. [Huber](https://arxiv.org/abs/2609.23024) studies a minimum involving varying rows/growing support, not fixed-row 3/4-entry maximum LCM. No matching extrema at 1/3,2/5,1/2 or 1/7,1/3,2/5,1/2 located.
- **1106:** [Finite public frontier 10,100](https://www.erdosproblemaday.com/day/1106-partition-prime-frontier), August. [OEIS A194259](https://oeis.org/A194259), and [historical results](https://erdosproblems.ai/wiki/problems/arithmetic_functions/E1106) address related tables and asymptotics, not an exact prefix certificate through 500,000.
- **1204:** [Working report](https://www.erdosproblemaday.com/report/1204) gives exact minimum sums through 22. [A135311](https://oeis.org/A135311) tracks the greedy sequence only; [A008407](https://oeis.org/A008407) and [A023193](https://oeis.org/A023193) track diameter quantities. [Claims catalogue](https://erdosproblems.ai/problems/1204): asymptotics and diameter not treated as minimum-sum tables.
- **1095:** [Ecklund–Erdős–Selfridge](https://users.renyi.hu/~p_erdos/1974-01.pdf) gave exponent 1; compare [Yang](https://github.com/ethn-y/erdos-1095-lean) and the recent [Davis exception work](https://itsdavis.com/solved-conjectures/results/erdos-1095-uniform-lcm/proof/). The latter gives explicit eventual LCM comparison; its proof also already gives a modest exponent saving if its multiplier cutoff is tightened. No .587 result found. The new proof does not claim novelty for the LCM verdict. Held out of the strict novelty tally because of closely adjacent recent work.
- **393:** [July finite report](https://www.erdosproblemaday.com/report/393) reaches 100. [December report](https://www.erdosproblemaday.com/day/393-abc-in-lean-factorial-span-rebuilt) treats asymptotic consequences, not the displayed finite table. We count only the exact unconditional finite subquestion, not any abc result.
- **1084:** [Reid](https://arxiv.org/abs/1603.08201) asserted the values through 13, while publishing detailed proofs through 8 in that paper. [Strachan](https://arxiv.org/abs/2609.31331) provides a separate written proof through 9. The 12 certificate is for a previously claimed value; no new numerical-value credit. The 13 bound is weaker than Reid's announced value.
- **1103:** [Zenodo December 1](https://zenodo.org/records/24711180) already gives the headline infinite construction. Independent derivation only.
- **1056:** [October wiki](https://raw.githubusercontent.com/plasma-ai/erdos/main/wiki/problems/diophantine_problems/E1056/_index.md) already documents the singleton convention. The issue draft is a documentation clarification only. No submissions.

Direct exact-phrase scan of the raw OpenAI index (zero is only a phrase-level negative): Erdős #404=0, Erdős #1063=0, Erdős #1093=0, Erdős #1095=0, Erdős #1106=0, Erdős #1204=0, Erdős #393=0, Erdős #1084=0, squarefree pairwise sums=0, Pascal row=0, factorial span=0.
