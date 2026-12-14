STATUS: PARTIAL

# Erdős #734: finite-plane and Wilson barriers, plus a quotient experiment

**Bottom line.** No full construction or disproof for all large orders. The classical plane restriction gives O(n^(3/4)), not the requested O(sqrt(n)). We give a self-contained exact-order proof and extend the dense-plane barrier to arbitrary Wilson weights and ingredients. The non-plane direction has checked finite witnesses at p=3, 5 and 7 but no asymptotic family.

## 0. Novelty gate (2026-12-13)

- [Bloom's problem](https://www.erdosproblems.com/734) asks for a proper nontrivial PBD for every sufficiently large n. Every unordered pair must occur exactly once. Blocks of size 0 or 1 can be discarded. The [forum](https://www.erdosproblems.com/forum/thread/734) had indexed excerpts but the direct page did not render in the lookup; no conclusive claim found there. The [community research page](https://erdosproblems.ai/wiki/problems/set_systems/E0734), [formal problem registry](https://openproofnetwork.org/nodes/erdos-734/erdos-734/), and [Lean reductions](https://lefttosolve.com/p/Erdos734.erdos_734) list open steps, not a full proof.
- The [teorth database entry](https://github.com/teorth/erdosproblems/blob/main/data/problems.yaml#L13131-L13147) lists #734 open. No full #734 result located in the [teorth AI-contributions index](https://github.com/teorth/erdosproblems/wiki/AI-contributions-to-Erd%C5%91s-problems), the [OpenAI manuscript map](https://github.com/openai/math/blob/main/CONTENTS.md), or focused web/arXiv searches. This is not an exhaustive literature claim.
- [Erdős–Purdy 1978, Theorem 2](https://users.renyi.hu/~p_erdos/1978-42.pdf) already gives the O(n^(3/4)) upper bound. [Gyárfás, §2](https://www.renyi.hu/~gyarfas/Cikkek/101_Gyarfas_ErdosProblemsOnIrregularitiesOfLineSizesAndPointDegrees.pdf#page=3) credits Blokhuis–Szőnyi–Wilbrink with the dense restriction obstruction. [Erdős–Purdy research record](https://itsdavis.com/solved-conjectures/results/erdos-block-size-multiplicity/proof/) reports broader field obstructions, partial shifted-code work, and order-smoothing reductions. [December 12 polynomial-layer result](https://itsdavis.com/solved-conjectures/results/erdos-block-size-multiplicity/polynomial-layers/) is explicitly partial. We reproduce rather than claim novelty for known bounds, and do not claim publication priority for the extensions below. No reason to switch to #1056.

## 1. Verified classical upper bound, all n >= 9

Choose a prime q with floor(sqrt(2n)) < q < 2 floor(sqrt(2n)) by Bertrand, and use AG(2,q). Retain n points. Intersect each affine line with the retained set and keep blocks of size at least 2. Every retained pair determines one affine line. All blocks have size at most q < n, so the design is proper.

For the proof of existence, first keep points independently with probability p=n/q² in [1/8,1/2]. A line count X has Bin(q,p) law and max_t Pr(X=t) < 2/sqrt(q). Direct proof: Fourier inversion bounds the atom by the integral of |1-p+p exp(iu)|^q over [-pi,pi], divided by 2pi; use |1-p+p exp(iu)|^q <= exp(-2qp(1-p)sin²(u/2)), sin(|u|/2)>=|u|/pi, and extend the Gaussian integral to the real line. This gives sqrt(pi)/(2 sqrt(2qp(1-p))) < 2/sqrt(q).

Inside each parallel class the q lines are disjoint. For a fixed size t, its frequency Y in that class is binomial, with E[Y] <= 2sqrt(q). Therefore Pr(Y >= 8sqrt(q)) <= exp([2(e-1)-8]sqrt(q)), by applying Markov to exp(Y). Take a union bound over (q+1)² class-and-size choices. The probability of exactly n retained points is at least 1/(q²+1): n is a mode of Bin(q²,n/q²). After conditioning on n, total failure probability is at most (q²+1)(q+1)² exp([2(e-1)-8]sqrt(q)) < 1, using log(q+1) <= sqrt(q). A good exact-size set therefore exists. Summing class bounds gives M < 8(q+1)sqrt(q) <= 12q^(3/2) < 58 n^(3/4). The proof also permits sampling uniform n-sets and rejecting if any class fails. The recorded sweep used a fixed seed and best of two draws, not repeated rejection.

## 2. Why deletion, line splitting, and dense-plane Wilson weighting fail

**Concentration.** Take v surviving points in an affine or projective plane with N points and order q, v>=alpha*N for a fixed alpha>0. If x_L is the intersection size and L is a uniformly chosen line, E[x_L] is v/q (affine) or v(q+1)/N (projective). Since each pair contributes on exactly one line, Var(x_L)=v(q²-v)/(q²(q+1)) (affine) or qv(N-v)/N² (projective). Both are at most q/4. At least 3/4 of all lines have counts within sqrt(q) of their mean, and those counts are at least 2 once q is sufficiently large in terms of alpha. This window contains at most 3sqrt(q) integer sizes. With at least q² lines, one size occurs at least q^(3/2)/4 times. This holds for every dense choice of points, not merely random choices.

**Transfer lemma.** Start with an arbitrary master PBD on positive-weight fibers, each of size w_x. Zero-weight fibers may be discarded first, along with induced blocks of size below 2. Each master block of size t is replaced by a group-divisible design covering exactly its inter-fiber pairs, with each ingredient block meeting each fiber at most once. Complete within-fiber pairs however desired. If a_t master blocks have size t, the final peak multiplicity M is at least a_t*t/(2t-2) >= a_t/2. Proof: if X of those ingredients have a full transversal, they already give X actual size-t blocks. In each other ingredient choose a representative per fiber; restriction gives a proper PBD on t points, which has at least t blocks by de Bruijn–Erdős. Hence t(a_t−X) <= (t−2)M; also X<=M. For t=2 all ingredients have a full transversal. In particular arbitrary line-by-line refinement cannot reduce the original peak by more than a factor of two.

**Rank lemma.** For an ingredient on k>=2 active fibers with weights w_i, let A be its point-by-block incidence matrix and r_z the ingredient replication at point z. For any vector u with separate zero sums in each fiber,
u^T AA^T u=sum_z r_z u_z²:
off-diagonal entries of AA^T are 1 between fibers and 0 within each fiber. Since r_z>=1, A^T is injective on this subspace of dimension sum_i(w_i−1). Thus each ingredient has at least sum_i(w_i−1) blocks.

**Dense-plane obstruction with arbitrary weights.** Write E=n−v for total excess weight. Each active point lies on at least (v−1)/q master secants by counting the other active points. Rank, summed over secants, gives at least E(v−1)/q cross blocks. Their sizes are in [2,q+1], so M>=E(v−1)/q²=Omega_alpha(E). The transfer lemma and concentration also give M>=q^(3/2)/8. For E<=v we have n<=2v=O(q²), so M=Omega_alpha(n^(3/4)); for E>v we have M=Omega_alpha(n). This covers arbitrary linewise ingredients and all within-fiber completions, but not constructions with blocks mixing master lines or with sparse support.

**Uniform Wilson inflation of any proper master cannot solve #734.** For v active master points and uniform weight w>=2, bin the master blocks by (K/2,K] for successive powers of two K. Every ingredient in such a bin gives more than (w−1)K/2 cross blocks, and the count across that entire bin is at most KM because all sizes are at most K. Thus each bin contains at most 2M/(w−1) master blocks. Since a nontrivial master has at least v blocks, M >= (w−1)v/(2 ceil(log_2(v))) = Omega(n/log n), where n=wv. A single full master block is excluded: it amounts to constructing one large ingredient directly.

**Further result for general uneven weights.** WILSON_APPENDIX.md proves that any Wilson output satisfying even the square-window average cap must have n−v=o(n). Thus a nontrivial active master must already supply essentially the whole order and have a good square-window profile. This is a draft proof; check publication priority separately.

**Corrections to the starting notes.** In the projective inverse-count criterion, also impose sum_L c(L)=(q+1)s, where s is the proposed cardinality. Then A^T c=s*1+q*x for a Boolean x implies sum x=s by summing, and A^T(c−Ax)=0 implies c=Ax because the square incidence matrix is nonsingular. Without the sum constraint, c identically 1 and s=q+1 is a counterexample to the criterion. Also the heuristic for exactly sqrt(n) blocks per size through c sqrt(n) predicts c³=3 and about c*n blocks, not 2n; a heuristic cannot guarantee such a profile.

## 3. Actual verification

The independent checker validates block propriety, exact pair count, and that every pair was seen. Together, the last two exclude duplicate pairs. A triangle was accepted; duplicate-pair, whole-block, repeated-vertex, and out-of-range controls were rejected. All 1,951 integer orders 50–2,000 passed with fixed seeds. These are upper-bound examples, not minima. The small-q search compared coordinate triangles/disks, parallel cosets, quadratic bands/forms, and 96 random masks per prime q=5,...,31. It did not use annealing: the proven barrier made additional densish-plane optimization unproductive. No projective-plane computations were needed; the simulations use the allowed affine alternative.

| n | q | M | M/sqrt(n) |
|---:|---:|---:|---:|
| 50 | 11 | 33 | 4.6669 |
| 100 | 17 | 64 | 6.4000 |
| 250 | 23 | 96 | 6.0716 |
| 500 | 37 | 187 | 8.3629 |
| 1000 | 47 | 258 | 8.1587 |
| 1500 | 59 | 370 | 9.5534 |
| 2000 | 67 | 457 | 10.2188 |

Worst M/sqrt(n) was 11.085705944, at n=1867 (M=479). Worst M/n^(3/4) was 2.514111359, at n=86 (M=71). See verification.csv, small_search.csv and multiplicity.png. The q=31 example is included as witness_q31.json.

## 4. Non-plane direction: vertical translations

Points are F_p × F_p. A template is a function on a subset of horizontal coordinates. Develop it by adding each constant to its vertical coordinate. Add one full vertical block in each fiber. The exact certificate is that for every x<y the differences f(y)−f(x) of templates supported on both x,y give every residue once. This produces a proper PBD and each size gets p times its template count, plus p extra blocks for size p. A bounded template count per size would thus give M=O(sqrt(n)) on these square orders. This is a known shifted-correlation-code direction, not a claim of novelty.

**One affine slope scheme cannot work.** A q-fold support cover that is partitionable into q ordinary PBD layers has the same obstruction, independently of the assigned differences. If every template is a restriction of g(x)+a*h(x)+b with common g and injective h, the supports at each slope a separately form a PBD of the p fibers. If at least half the slopes are unsplit, full blocks alone give M>=p²/2. Otherwise at least p/2 slopes split, each requiring >=p proper templates; that gives >=p³/2 actual blocks over at most p sizes, hence M>=p²/2. Search genuinely nonlinear differences instead.

**Tight coefficient experiment.** Let M<=3p including vertical blocks. The largest possible total number of unordered pair certificates is 3*sum_{k=2}^p binom(k,2)−binom(p,2)=p*binom(p,2), exactly what is needed. Thus all caps saturate: three templates of each size 2,...,p−1 and two full templates. If the full templates are f,g, then g−f is injective by the difference condition. Subtract f from every template and relabel each x by g(x)−f(x), so the two full templates become 0 and x. Every remaining template has f and f−x injective on its support; fix additive translation by f(min support)=0. The exact-cover model enumerates all such templates up to translation and uses binary variables. For p=3 a witness verifies in both checkers. For p=5 and 7 the solver reported infeasible; p=7 is a solver result, not an independent unsatisfiability certificate. The support-only model by itself is feasible at p=5, 7 and 11, suggesting the real obstruction is differences, not simply support counts. Neither small-prime solver result excludes any larger constant or asymptotic family.

**Relaxed exact witness.** At p=5, raising the allowed peak ratio to 4, gives a genuine nonlinear witness at n=25 with histograms m_2=m_3=m_4=20 and m_5=10. Both the exact difference checker and full point-pair verifier pass. It has one full template and is included as shift_cap4_p5.json. Thus the restricted model has exact optimum M/sqrt(n)=4 at p=5. At p=7, a ratio-5 witness is in shift_one_full_cap5_p7.json; the full-design checker and modular checker agree on M=35. Both ratio-4 searches (one or two prescribed normalized full templates) reached their time limits without a witness, not a proof of impossibility.

**Independent p=5 impossibility at 3p.** A size-4 template extends to a full orthomorphism: the missing value of f minus the missing value of f−x is the missing x by field sums. On F_5, any full permutation F with F−x also a permutation is affine. Represent F by its unique polynomial of degree at most 4. The sum of F gives zero x^4 coefficient; summing squares of F−x gives sum xF(x)=0, hence zero x^3 coefficient. A nonconstant quadratic cannot permute an odd field, so F is affine. The three 4-templates therefore have distinct slopes 2,3,4, because any two of their supports overlap in at least two points. After using them, each slope has only a star left, centered at its omitted point. Each triangle must use all three slopes: if two edges share a slope then so does the third, which a star cannot accommodate. If the centers are all distinct, every triangle uses those same three vertices, and there are only two assignments of edges to incident centers. If two centers coincide at A and the other is B, each triangle uses edge AB in one of the two slope slots centered at A; again at most two triangles. If all centers coincide no triangle is possible. Three triangles are required, contradiction.

## 5. Three uncertainties and single best next step

1. Literature priority for the Wilson transfer/rank consequences has not been fully checked. The unweighted dense-plane obstruction is known.
2. The p=7 infeasibility has no external proof certificate. The shift-code experiment at cap 3 is only a stringent diagnostic, not a necessary condition for the general conjecture.
3. No nonlinear shifted-code family with bounded size counts or bounded average window counts was constructed. Finite statistics cannot justify any asymptotic conclusion.

**Next step:** Relax the cap beyond 3 in the nonlinear quotient and seek explicit bounded-count witnesses on growing primes. Keep the support-only and exact-difference stages separate; test the same supports for assignability, not merely pair coverage. Prefer a symmetry-reduced exact-cover encoding with proof certificates. Only after a parametric family exists invoke an order-smoothing lemma, not independent random padding.

## Reproduce and resume

Requires Python 3 and NumPy for the pair verifier and plane experiments, Matplotlib for the figure, and SciPy/HiGHS only for MILP exploration.

    python check_pbd.py witness_q31.json
    python plane_experiments.py small small_search.csv witness_q31.json
    python plane_experiments.py sweep 50 2000 verification.csv
    python plot_results.py verification.csv multiplicity.png
    python search_shift_c3.py 3
    python search_shift_c3.py 5
    python search_shift_c3.py 7 --seconds 150
    python check_shift_code.py shift_c3_p3.json --expand replay_p3.json
    python check_pbd.py replay_p3.json
    python check_support_relaxation.py 7
    python search_shift_p5.py 4
    python check_shift_code.py shift_cap4_p5.json --expand replay_p5.json
    python check_pbd.py replay_p5.json
    python search_shift_one_full.py 7 5 --seconds 55
    python check_shift_code.py shift_one_full_cap5_p7.json --expand replay_p7.json
    python check_pbd.py replay_p7.json

