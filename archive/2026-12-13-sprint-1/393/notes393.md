# Erdős #393: exact factorial widths and a dyadic formula

Let f(n) be the least diameter of a set of at least two distinct positive integers whose product is n!, and write D(n)=n−f(n).

## Exact finite result (no conjectural input)

The included data give every f(n) for 3 ≤ n ≤ 800. The calculation reproduces the earlier exact extension through [n=100](https://www.erdosproblemaday.com/report/393), including f(80)=76 and f(100)=96. Examples beyond it: f(101)=96, f(223)=213, f(699)=688 and f(800)=796. The longest deficit in this range is 11, attained at 699.

To reproduce, use a C++17 compiler and GMP with C++ headers:

    g++ -std=c++17 -O3 f393.cpp -lgmpxx -lgmp -o f393
    ./f393 3 800 > check.csv
    cmp check.csv f393_800.csv
    python3 check_witnesses.py f393_800.csv

The Python check certifies the exhibiting products and widths, not minimality. Minimality uses the exact exhaustive C++ computation below. The CSV's two work counters are the number of candidate intervals passed to factor selection and the number of recursive calls, not a list of all feasible intervals.

**Completeness proof.** Start with the valid width B=n−2 from {2,…,n}; always retain a witness and only search for a strict improvement. A minimal set cannot contain 1: delete it, or in the two-factor case observe that {1,n!} is worse. For each candidate minimum a ≤ 16n, include a and search all subsets of the divisors of n! in [a+1,a+B−1]. Whenever the width improves, search the same minimum again under the tighter bound. Passing over an interval already excluded for a larger bound is safe.

For a remaining possible improvement of size t, the integers are distinct, so 2 ≤ t ≤ B. Write R=floor((n!)^(1/t)), computed by integral GMP root. The geometric mean lies between the endpoints, so the minimum is ≤ R and every factor lies in [R−B,R+B]. The code enumerates all divisors in this window above 16n and all possible minima through R, discarding windows containing fewer than t candidates or whose combined 2-adic valuation falls short of v₂(n!). The two-pointer filter tests the maximal interval of diameter < B starting at every candidate. The same necessary tests are repeated at each retained minimum. The subset search may find a different factor count, which is harmless because it accepts only strict improvements with the exact product. Stopping when R ≤ 16n is valid because R is nonincreasing in t.

The subset algorithm uses the residual exponent of each prime in n! after selected factors are deducted. A candidate exceeding any residual cannot be used. A residual greater than the entire available exponent supply excludes a branch. A candidate whose removal makes some supply insufficient must be included. In the absence of forced moves, the solver explores both excluding and including one candidate. Every surviving branch either reaches all-zero residual and has its product checked exactly or terminates by one of the necessary tests. There is no solver timeout, floating-point comparison or unproved pruning rule.

## An exact local theorem at powers of two

**Theorem assuming abc.** For sufficiently large k, with X=2^k,

    (f(X), f(X+1), f(X+2), f(X+3)) = (X−2, X−2, X, X).

More generally, if 2 ≤ r < X/19, then f(X+r) ≥ X for all sufficiently large k. Only the endpoint estimate below uses abc. The assertion for representations whose largest factor is < 2X follows without it. This is a separate refinement, not a claim to the earlier asymptotic solution. See the [December 13 report](https://www.erdosproblemaday.com/day/393-abc-in-lean-factorial-span-rebuilt) on Peilin Liu's Lean proof using the announced OpenAI abc theorem. This note takes classical abc as an explicit input and does not audit the formalization.

**Endpoint estimate.** Suppose S has width ≤ n−2, product n!, cardinality t and largest element b. Necessarily b ≥ n. We prove b < 1.9n for all large n.

First exclude b ≥ 2^(n/4). Otherwise each element is ≥ b/2, so t=O(log n). Apply abc with exponent 2 to each pair u<v in S after dividing u+(v−u)=v by gcd(u,v) ≤ n. Since v−u ≤ n,

    log b ≤ 3 log n + O(1) + 2 log rad(u) + 2 log rad(v).

Here rad denotes the product of distinct prime divisors. Averaging over pairs and multiplying by t gives

    t log b ≤ O(t log n) + 4 Σ_{u∈S} log rad(u).

The last sum is ≤ Σ_{j=1}^t θ(n/j+1) = O(n log(t+1)), where θ(y)=Σ_{p≤y} log p: a prime dividing at least j selected factors has j ≤ v_p(n!) ≤ n/(p−1). This uses only the elementary Chebyshev bound. The resulting o(n log n) upper bound contradicts t log b ≥ log(n!).

Now b < 2^(n/4). Counting powers of two in the length-n interval I=[b−n+1,b] yields

    n−O(log n) = v₂(n!) ≤ t + Σ_{j=2}^{floor(log₂ b)} (n/2^j + 1) ≤ t + 3n/4.

Hence t ≫ n and b ≤ n+(n!)^(1/t) is polynomial in n. The discarded integers I minus S have product binom(b,n). For every prime p, v_p(binom(b,n)) ≤ floor(log_p b) by Legendre's formula. Thus only O(log n) discarded integers are divisible by any fixed prime p. For a fixed finite set of primes P, the count of integers in I coprime to their product is n·∏_{p∈P}(1−1/p)+O_P(1), by inclusion-exclusion. Letting P grow proves t=n−o(n), and b ≤ n+(n!)^(1/t) ≤ n^1.05 for large n.

Suppose now x=b/n ≥ 1.9. Choose d=2 for 1.9 ≤ x ≤ 2.4, and d=floor(1.5x) for x>2.4. The interval

    max(1/2,(x−1)/d) < p/n < x/(d+1)

lies inside (1/2,1) and has length ≥ 0.01/x. Indeed the untruncated width is (d+1−x)/(d(d+1)); in the second range this is at least 0.5x/[1.5x(1.5x+1)], and the upper endpoint exceeds 1/2 by at least 2.4/4.6−1/2. The first range follows by substitution. Thus the p-interval has length ≫ n^0.95. By [Baker–Harman–Pintz, Theorem 1](https://doi.org/10.1112/plms/83.3.532), every sufficiently large interval of length 2n^0.6 in this region contains a prime (their exponent is 0.525). Disjoint such intervals give ≫ n^0.35 primes p.

For each of them dp and (d+1)p belong to I. Since p>n/2 has valuation one in n!, at least one of those multiples is discarded. These discarded integers are distinct for distinct primes p, as b ≤ n^1.05 < (n/2)^2. Each has a prime factor ≤ d+1 ≤ 2n^0.05. But the binomial valuation bound permits at most O(n^0.05 log n) discarded integers with such a small prime divisor. This contradiction proves the endpoint estimate.

**Binary step.** Set n=X+r with 0 ≤ r < X/19. A minimizing set has largest element b=X+h with h≥r and b<2X. Write a for its smallest element. Because v₂(X+j)=v₂(j) for 0<j<X, comparing v₂(n!) to v₂(b!/(a−1)!) gives

    v₂(h!) − v₂((a−1)!) ≥ v₂(r!).

For r≥2 this forces a−1<h, hence b−a≥X. For r=0,1 it forces a−1≤h+1, since two consecutive positive integers include an even one. Thus b−a≥X−2. At r=0 and r=2 the trivial representation {2,…,n} attains these bounds.

**Explicit witnesses for the two odd offsets.** For r=1 with k even, or r=3 with k odd, take [4,n+1] and omit (n+1)/6. It is an integer since n+1 is divisible by 6. For r=1 with k odd, start with [6,X+4] and omit the three numbers (X+j)/c_j for j=2,3,4. Use (c₂,c₃,c₄)=(2,5,12) if X≡2 mod 5, and (10,1,12) if X≡3 mod 5. For r=3 with k even, start with [6,X+6] and omit (X+j)/c_j for j=4,5,6. Use (c₄,c₅,c₆)=(20,3,2) if X≡1 mod 5, and (4,3,10) if X≡4 mod 5. The parity of k gives X≡1 mod 3 for even k and X≡2 mod 3 for odd k, so each quotient is integral. All omitted terms are distinct and inside the indicated intervals for large k. In each three-term case the denominators multiply to 5!=120, giving product n! exactly. The displayed interval widths are X−2 and X respectively. This completes the proof.

