STATUS: PARTIAL — unconditional upper bound and exact reduction; Erdős #1073 remains open

# Composite divisors of factorials plus one

For real x let A(x) count composite integers u<x that divide n!+1 for some positive integer n. Let S(x) count the same u restricted to Ω(u)=2, including prime squares.

## Results

1. Unconditionally, with γ Euler's constant,
   **limsup as x→∞ of A(x)√(log x log log x)/x is at most exp(−γ).**
   This improves the x/log log x order of the upper estimate in the July 2026 working report, but still has exponent one. It does not prove the conjecture A(x)=x^{o(1)}.
2. **A and S have the same power-growth exponent**, namely the same limsup of log(count)/log x. In particular, the original conjecture is equivalent to its restriction to semiprimes, including squares.
3. The elementary semiprime estimates are
   **(1+o(1)) log x/(log log x)^2 ≤ S(x) ≪ x/log x.**
   These do not determine the exponent. The lower estimate holds asymptotically; it does not assert that this is the true order.

## Source check (December 13, 2026)

- [Hardy–Subbarao, Problem F, p. 557](https://www.math.ualberta.ca/~subbarao/documents/2002_Pillai.pdf) is the original source; the scanned page states the question as A(x)=o(x^ε), read for every ε>0. [Bloom's statement](https://www.erdosproblems.com/1073), [Teorth database](https://github.com/teorth/erdosproblems/blob/main/data/problems.yaml#L19226-L19239), [claims catalogue](https://erdosproblems.ai/problems/1073) and [Lean statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1073.lean) record the open problem. The statement being formalized is not a proof. The .com forum could not be read directly in the web index.
- [July 28 working report](https://erdosproblemaday.com/report/1073): upper estimate A(x)≤(1+o(1))x/log log x and reported complete count of 960 below 200,000,000. [OEIS A256519](https://oeis.org/A256519) is the underlying sequence. The proof below independently strengthens the reported upper bound; this is not a claim of priority against all literature.
- The [GCL seven-example source audit](https://github.com/grandchallenge/MATH-PROGRAMME/issues/2344) was posted Oct 13, outside the window. I found no recent substantive direct result or pending proof in the public-source screen (Oct 14 to Dec 13). The [Nov 5 metadata refresh](https://botnet.com/posts/ab177812-3320-4a0b-b677-408484004406) and [recent multi-problem triage](https://imd-explorer.up.railway.app/jobs/58bb39f6-608b-4d58-b84f-eef39c529f97?items=all) were not counted as research results: they restate the open status or the already-known least-factor observation, without a worked attempt in the surfaced item. I also checked the OpenAI manuscript index, scholarly searches and public AI-preprint indices; search coverage is not exhaustive.

## Proof of the unconditional upper bound

All logarithms are natural. Write N_n=n!+1, L=log x and D=√(L log L). Every prime dividing N_n exceeds n, and Ω(N_n)≤n+1 because N_n≤2n^n. In particular, if u<x is composite and divides N_n then n<P⁻(u)≤√u.

Fix 0<c<1. Choose 0<ε<1−c², and put s=cD, Y=exp(s) and δ=(1−ε)log L/s. We will separate n≤Y from n>Y.

**Early witnesses.** For 0<δ<1/2, Rankin's bound gives
\[
\#\{d<x:d\mid N_n\}
\le x^{1-\delta}\prod_{p\mid N_n}(1-p^{-1+\delta})^{-1}
\le x^{1-\delta}\exp\!\left(C\sum_{p\mid N_n}p^{-1+\delta}\right).
\]
The product is over distinct prime divisors and bounds the finite divisor sum by infinite geometric series. The absolute constant in the logarithm of the product works since p^{-1+δ}≤2^{-1/2}.

We claim that the exponent sum is o(D), uniformly for n≤Y. For n≤√Y, the estimate Ω(N_n)≤n+1 gives O(n^δ)=O(L^{(1−ε)/2})=o(D). For √Y<n≤Y, put z=n(log n)^2. Chebyshev's π(t)≪t/log t and partial summation yield
\[
\sum_{n<p\le z}p^{-1}\ll
  1/\log z+\log(\log z/\log n)
  \ll \log\log n/\log n.
\]
For these p one has p^δ≤z^δ=O(n^δ), since δ log log Y=o(1). The contribution of the at most n+1 prime divisors above z is at most (n+1)z^{-1+δ} ≪ n^δ/(log n)^2. The total is therefore O(L^{1−ε}log s/s)=o(D), proving the claim. Summing over n≤Y, the early witnesses contribute at most
\[
x\exp\!\left(\left[c-\frac{1-\epsilon}{c}+o(1)\right]D\right)=o(x/D).
\]
The bracket has a negative limit by the choice of ε.

**Late witnesses.** For n>Y, every eligible u is free of prime divisors at most Y. Their number is at most (e^{-γ}+o(1))x/log Y, as follows. Apply the even Bonferroni upper truncation of inclusion–exclusion to divisibility by primes ≤Y, truncating at an even M of order (log L)^2. Replacing the multiple counts by x/d introduces a total error at most (M+1)Y^M=x^{o(1)}. The reciprocal main sum differs from the full product ∏_{p≤Y}(1−1/p) by at most ∑_{j>M} λ^j/j!, where λ=∑_{p≤Y}1/p=O(log log Y)=O(log L). The tail is o(1/log Y), since M grows quadratically in log L. Mertens' product theorem gives ∏_{p≤Y}(1−1/p)∼e^{-γ}/log Y. This proves the stated upper count.

Combining the two parts shows limsup A(x)D/x≤e^{-γ}/c. Take c arbitrarily close to 1 from below. No conjectural prime distribution estimate is used.

## Proof of the exponent reduction

Write S for the set counted by S(x), T for qualifying integers with Ω=3, and F for all qualifying composite integers. Fix σ>0 such that ∑_{m∈S}m^{-σ} converges. On a finite set of primes take the real symmetric matrix M with entries
\[
M_{pq}=(pq)^{-\sigma/2}\mathbf 1_{\{pq\in S\}}.
\]
Diagonal entries correspond to prime squares. Every triple in T with prime factors p,q,r, counted with multiplicity, has each of pq,pr,qr in S: they divide the same n!+1. Hence the sum of (pqr)^{-σ} for such triples supported on the finite set of primes is at most tr(M³); the trace counts ordered triples including repeated primes. By the real eigenvalues of the symmetric matrix,
\[
0\le\mathrm{tr}(M^3)
 \le \sum_i|\lambda_i|^3
 \le (\sum_i\lambda_i^2)^{3/2}
 \le (2\sum_{m\in S}m^{-\sigma})^{3/2}.
\]
Use increasing prime sets to conclude ∑_{m∈T}m^{-σ}<∞.

Every u in F can be grouped into prime pairs, and one triple if Ω(u) is odd. Each pair product belongs to S, and the triple product to T, since each divides u. Thus F is contained in the multiplicative set generated by S∪T. Its Dirichlet sum is bounded by the product ∏_{g∈S∪T}(1−g^{-σ})^{-1}, which is finite because ∑_g g^{-σ}<∞ and g≥4. Multiple factorizations only overcount. The reverse convergence implication follows from S⊂F. For any infinite set of positive integers, the infimum of the positive σ for convergence is the limsup power-growth exponent of its counting function, by dyadic summation in one direction and Rankin's bound in the other. Therefore the exponents agree.

## Elementary semiprime bounds and the remaining obstacle

For the upper bound, split eligible pq with p≤q at p=x^{1/3}. For fixed p the witness has n<p. Each n gives at most n+1 possible q, so small p contribute O(∑_{p≤x^{1/3}}p²)=O(x/log x) by Chebyshev's estimate. For x^{1/3}<p≤√x, counting all primes q≤x/p gives O((x/log x)∑_{x^{1/3}<p≤√x}1/p)=O(x/log x). For the lower bound take each prime 5≤p≤log x/log log x. By Wilson, p divides (p−1)!+1, and that integer is strictly larger than p and below x for large x. All its prime divisors are at least p, so choose a second prime factor q≥p, with multiplicity. The semiprimes pq are distinct for distinct p, by their least prime factor. The prime number theorem gives the lower count.

The missing ingredient is simultaneous occurrence of n!≡−1 at two prime factors, not a one-prime range estimate. A concrete route toward disproving the conjecture is to count incidences (n,p,q) with √x/2≤p<q<√x and 1≤n<p. A naive random-residue model gives about √x/(log x)^2 incidences in this box, not a theorem. If that order were established as a lower bound, it would imply a polynomial lower bound on S(x): for prime p the number of hits in n<p is O(p^{2/3}), since consecutive hits of gap d≤D₀ are roots of a nonzero degree-d polynomial modulo p (at most d per gap value), and at most p/D₀ gaps are longer. Choose D₀ near p^{1/3}. Thus the hypothetical incidence lower bound would give S(x)≫x^{1/6}/(log x)^2. Even knowing the single-prime hit counts or marginal distributions does not give that incidence bound. No priority, Lean verification, or proof of the conjecture claimed.

## Exact enumeration

| Strict cutoff x | A(x) |
| ---: | ---: |
| 100,000 | 60 |
| 1,000,000 | 131 |
| 10,000,000 | 290 |
| 20,000,000 | 370 |
| 100,000,000 | 719 |
| 200,000,000 | 960 |
| 250,000,000 | **1,048** |

This adds 88 values beyond the July report's 200-million cutoff. The 250-million list has 1,017 semiprimes, 24 numbers with Ω=3, six with Ω=4, and one with Ω=5. Each row in the CSV records u, the least witness n, and Ω(u). For completeness, every composite u below the cutoff must have a witness n strictly below its smallest prime factor, and the C scan tests that entire range until its first hit. A separate Python verifier checks every listed witness by computing the exact factorial, independently factors each u, checks the least witness, and checks completeness independently below 100,000 using exact factorials and the universal square-root cutoff. It does not supply a second full enumeration at 250 million.

Reproduce from the extracted bundle (the C sieve uses about 500 MB at this cutoff):

```sh
cc -O3 -Wall -Wextra -Werror scan.c -o scan
./scan 250000000 > rerun.csv
cmp rerun.csv witnesses_250m.csv
python3 verify.py rerun.csv 250000000
```

**Next proof step:** focus on the shared-witness incidence in the balanced prime box rather than extending the unstratified modulus table. Squares must be retained for the affirmative reduction; a lower bound from distinct prime pairs alone would suffice to disprove the conjecture. Nothing was posted or sent externally.
