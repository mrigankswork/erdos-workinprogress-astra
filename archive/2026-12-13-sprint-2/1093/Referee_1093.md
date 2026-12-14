# Referee report: Pascal-row LCM, smooth-term exclusion, and finite checks

13 December 2026. This is an internal mathematical review, not external peer review or a machine-checked proof.

## Verdict

**No unresolved mathematical defect found in the original two-entry argument.** Its exact exponential constant concerns the row LCM, not the attainable size of good binomial pairs. The unrestricted-$n$ calculation over $201\le k\le225$ reproduced exactly. The full calculation was a fresh build and rerun of the same algorithm, not a second implementation over the whole range. Independent checks are described below.

The companion three- and four-entry extensions have two different exact prefix checks each. They are unconditional proof candidates for fixed-row extremal problems. They do not answer either infinitude or finiteness question of [Erdős #1093](https://www.erdosproblems.com/1093).

## Precise domain and analytic audit

* $k,n$ and indices are integers; $k\ge1$, $0\le i<k$, $n\ge2k$. Only pairs with $\gcd(\binom nk, k!)=1$ have a deficiency. A smooth term may have prime factors equal to $k$; using the strict cutoff $<k$ is a different definition. Distinct numerator terms have distinct indices, but reflected indices or row entries can coincide; the extremal upper bound allows those coincidences.
* For $q=p^a$ the indicator $i\bmod q\ge k\bmod q$ also holds when $q\mid k$. This is correct for $k\binom{k-1}i$ rather than just the binomial coefficient. Goodness means the reverse violation never occurs in the corresponding Legendre expansion for $\binom nk$. A smooth $n-i$ therefore divides the scaled row entry, without an assumption on radical or squarefreeness. The common scaling contributes only $\log k$. GCDs of two distinct smooth terms divide their index difference. For more terms one compares prime valuations to bound the product by the LCM times the product of all pairwise GCDs.
* Band endpoints can change a first-power indicator, but for fixed truncation each missing interval has at most two endpoints and the lost log weight is $O_H(\log k)$. First powers below $k/H$ cost at most $k/H+o(k)$, and all higher powers cost $O(\sqrt k\log k)$. Thus the prime number theorem gives the needed uniform convergence in the index choices. Density of reflected ratios and uniqueness of the continuous minimizer characterize leading-order equality; exact finite maximizers need not be the obvious rounded indices.
* On a grid cell between consecutive multiples of $1/h$, the coordinate cost is the minimum of affine functions, so the *minimum* over coordinates remains concave, as does that sum minus a positive multiple of a norm. Clipping by coordinate order at adjacent-grid leaves does not produce nongrid vertices. No interpolation of unrelated vertex criteria is allowed.
* The six-term tail proof is sound. The two frozen samples at displacement three have equal first heights and complementary second heights. Three equally spaced first heights sum to $3/2$. Peak moves cost at most $3e$, including a peak at zero. The weight derivative comparison uses the total $\sum c_j=12$ and the bound $45+72(1+7/103)<122$. The cumulative loss is at most $6649/31827<1/4$.
* The closed-form two-entry value follows from the two positive residue classes modulo 6. The partial-fraction identity was also checked as a polynomial identity after clearing denominators: 30 rational tests at points $j/31$ suffice because the numerator degree is at most 25. The arctangent term is evaluated by a one-sided limit at 1.

## Independent checks

**Prefix.** `verify_prefix_exact.py` uses $L=\operatorname{lcm}(1,\ldots,103)$, the common exact scale $L^2$, and a direct minimum over every $1\le a<h$. It uses neither the tent formula nor the rounded lower sums in the original checker. All 1,345,619 noncentral sorted grid pairs pass. The best normalized prefix gain occurs at $(1/5,1/2)$, exactly
$$
\frac{322193989629817809460135099441}{1007481727543067838089732932800}>1/4.
$$
The log is `prefix_exact.txt`. Early stopping is used only once the partial sum already proves that a pair cannot improve the best lower ratio.

**Full search.** The C++17 source was rebuilt with assertions and warnings enabled. The regression at $k=190$ and all four output files for $201\ldots225$ matched the originals byte-for-byte. The latter files have 5,325 indexed rows, 64,751,325,132,278 divisor candidates, 7,845 prefilter survivors and zero accepted indices. Both $k=190$ regression indices matched. Running `audit.py` additionally checks coverage, divisor counts and positive-hit arithmetic. It would not independently prove the absence of omitted hits, which is why the actual search was rerun.

**Safety of the pruning.** Every candidate exponent $a$ must satisfy the low-digit inequalities through position $a-1$, since $n\equiv i\pmod {p^a}$. The two disjoint factor lists enumerate each permitted exponent vector precisely once. Every bucket and bit mask checks a necessary modular identity, not a probabilistic filter. Pad bits are never set. The low modulus is at most 700, the final modulus at most $k^2$, and a single pre-reduction product at most $\max(700^2,k^3)$ over these runs. Narrowing to 16-bit residues or signed list indices is safe at the enforced memory limits. The count multiplication is checked before use. Higher digits of $k$ vanish above the final modulus. Saturating a candidate product at $2k$ preserves the lower-threshold test exactly.

**Independent small-row search.** `independent_search_checks.py` reconstructs the scaled row entry from prime valuations on all 5,325 indices and directly compares it with the exact integer $k\binom{k-1}i$. Whenever that larger integer has at most 100,000 divisors, the script enumerates **all** divisors of it without the original digit-prefix pruning or meet-in-the-middle machinery. It independently rejects all 10,621,572 candidates with $n\ge2k$ across 712 rows. The unrestricted count before that size test was 10,663,542. See `independent_search_checks.log`.

## Corrections made before accepting the extensions

* A reference corner can be marked as equality only if the **retained** lower sum equals the full baseline. When a whole box drops kink bands this is not automatic. The C++ checks force such boxes to an adjacent-grid leaf; the independent Python checks require any omitted terms to vanish there.
* A proposed four-entry global finite slope of $1/100$ fails, e.g. at $(1/7,1/5,1/3,1/2)$. The accepted proof uses one common criterion over an entire box: a relative slope near the candidate, or an absolute target beyond it. It never interpolates two different tests across vertices. The final Python certificate actually gives global gain at least $e/1000$ after the tail estimate. The independent C++ test verifies uniqueness using a weaker absolute target. Only the corrected runs count.
* The underlying tuple counts concern indices, not numbers of distinct LCM values or good binomial pairs. The numerical cone code checks local slopes and exact polyhedral volumes; it does not test the analytic prime-number-theorem estimate.

## Priority and the 60-day filter

Public search through 13 December 2026 included the problem page and reports, arXiv, indexed GitHub and MathOverflow pages, OEIS, isitsolved, AI-preprint results and exact decimal/terminology searches for fixed-row maxima, three or four selected entries and near-maximal locations. The search did not find the same fixed-support maximum, limiting ratios or near-maximal counts, nor an accepted or pending solution to those exact tasks. Search coverage is incomplete and unpublished work cannot be ruled out. No priority claim follows.

* [0kwas and Jan Jarosz, 29 November](https://isitsolved.com/journal/2611.00189/erdos-1093-nine-new-deficiency-1-pairs-for-126-k-200-two) is recent work on the *original deficiency problem*, divisibility bounds and enumeration through $k=200$. This rules out treating a fresh enumeration or the general full-LCM bound as a clean 60-day target. This review only reran the previous search. The new question is the separate fixed-row sharp maximum, not the original deficiency conjecture. Its consequence for smooth factors is reported as a corollary only.
* [Felix Huber, arXiv:2609.23024v2](https://arxiv.org/abs/2609.23024) was revised 1 October 2026, outside the 60-day period. The paper concerns a *minimum*, a growing number of entries and a variable row. Its prime-power exclusion framework is relevant background. The fixed-row maxima problem differs both in quantifiers and direction of optimization.
* [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=2) supplies the unconditional short-interval prime number theorem used only for the supplementary quantitative stability and near-maxima counts. The leading extremal constants do not require that input.
