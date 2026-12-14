# Ten Erdős problems: results and reproducibility
13 December 2026

The results were checked independently within the project. I compared the claims below with problem pages, papers, source code, and public working reports without a date cutoff. “Prior frontier” means the strongest relevant public result I located, not an exhaustive priority search. The analytic proofs are research drafts, not peer-reviewed or Lean-formalized. Finite certificates and exact search results are distinguished from proofs of an infinite assertion.

## 1. Strongest proof results

### [#1103](https://www.erdosproblems.com/1103): an infinite set at the finite construction scale

There is a single infinite set of positive integers with all pairwise sums, including doubles, squarefree, and counting function asymptotic to $10^{-12}(\log X)^2\log\log X$. This attains the infinite-set construction suggested by [van Doorn and Tao, §1.3](https://arxiv.org/pdf/2512.01087v2#page=4) at Konyagin’s finite lower-bound scale. The optimal order of growth is not determined. Stronger: one can extend any finite valid prefix and hit a prescribed sparse list of target windows of length $x^\theta$, for fixed $\theta>1/3$, with a sufficiently small constant in the target-count hypothesis.

The proof makes one global random selection of opposite residue classes modulo odd prime squares. CRT causes the signed terms in the variance calculation to cancel, giving a simultaneous distribution estimate on the target windows. A sieve removes conflicts at small and medium primes; writing a large-square multiple as $hq^2$ handles the tail. Start with `1103/squarefree1103_short.pdf`; the TeX is included.

### [#1095](https://www.erdosproblems.com/1095): smaller exponential upper bound for the first admissible binomial

For every fixed $A>0$,
$$
 \log g(k)\le (1-\gamma+\log(4/\pi))k+O_A(k/(\log k)^A)
             =(0.664348810\ldots+o(1))k.
$$
The theorem actually gives an asymptotic count in every interval of the stated exponential length. A weighted low-degree sieve on the independent Lucas digit conditions reduces the logarithmic cost from the original [Ecklund–Erdős–Selfridge](https://users.renyi.hu/~p_erdos/1974-01.pdf) coefficient of 1. [Yang and Davis](https://itsdavis.com/solved-conjectures/results/erdos-1095-uniform-lcm/proof/) had already treated the inequality against `lcm(1,...,k)`; that verdict is not claimed here. The conjectural order $k/\log k$ remains out of reach. See `1095/1095.md`. The adjacent note gives the same exponential coefficient for a single common witness across any band of $o(K)$ lower indices ending at $K$, with no prime factor at most $K$.

### [#1093](https://www.erdosproblems.com/1093): sharp Pascal-row LCM and a new exclusion bound

A good binomial pair with at least two $k$-smooth numerator terms satisfies
$$
 \log n\le ((\log54+\pi/2)/12+o(1))k=(0.4633150311\ldots+o(1))k,
$$
down from coefficient $1/2$ in [Jarosz’s work](https://isitsolved.com/journal/2611.00189/erdos-1093-nine-new-deficiency-1-pairs-for-126-k-200-two). For the auxiliary maximum LCM of two entries in one Pascal row, the proof gives a sharp log coefficient of $0.926630062\ldots$, with limiting positions $1/3,1/2$ after reflection. Its optimization uses a finite exact rational certificate and a bound on the infinite tail. This does not show sharpness for the binomial problem itself.

Separately, exhaustive search rules out *any* positive deficiency for $201\le k\le225$, with no cutoff on $n$, extending Jarosz’s range through 200. See `1093/Pascal1093.pdf` and the search and rational-checking code next to it.

## 2. Exact finite advances

| Problem | Result | Prior work and what remains |
|---|---|---|
| [#1063](https://www.erdosproblems.com/1063), binomial divisibility | 45 exact new minima for $k=76,\ldots,120$. At $k=120$, the least $n$ is **349,159,236,017,505,408,068**. Each witness was checked directly with the full integer binomial; minimality is by exhaustive CRT search. | [OEIS](https://oeis.org/A389360) and the [Dream Walk report](https://stacker.news/c2dcad6034/all). We reproduced the reported values through 75. No asymptotic claim. |
| [#1204](https://www.erdosproblems.com/1204), minimum mean of admissible sets | Exact optimum through $k=150$; greedy is optimal through 92 and first fails at 93. The explicit swap `{282,530} → {366,440}` lowers the sum from **22,480 to 22,474**. At 150, the optimum is 63,976 vs. greedy’s 64,816. An asymmetric signed-prime construction also gives a linear saving of $1.012062k$ from the leading $k(\log k+\log\log k)/2$, improving the symmetric construction. This is not claimed to beat all announced diameter bounds. | [Working report through 22](https://www.erdosproblemaday.com/report/1204). The asymptotic questions remain open. |
| [#1106](https://www.erdosproblems.com/1106), partition prime factors | Precisely certified $F(n)>n$ for every $116\le n\le250{,}000$. Also, each $p(i)$ for $482\le i\le250{,}000$ has a prime divisor absent from all *other* partition numbers in the full range $1\le j\le250{,}000$. | [Working report through 10,100](https://www.erdosproblemaday.com/day/1106-partition-prime-frontier). No eventual claim. Here $F(n)$ counts distinct primes dividing $p(1)\cdots p(n)$. |
| [#393](https://www.erdosproblems.com/393), minimum span of distinct factors of $n!$ | Exact minima for every $3\le n\le800$. The largest deficit $n-f(n)$ in this table is 11, attained at 699. **Assuming abc**, the enclosed note also proves the eventual exact quadruple $(X-2,X-2,X,X)$ at $X,X+1,X+2,X+3$ for $X=2^j$. | [Prior table through 100](https://www.erdosproblemaday.com/report/393); see the [separate December report](https://www.erdosproblemaday.com/day/393-abc-in-lean-factorial-span-rebuilt) for the broader asymptotic work. Not a claim to that work or to abc. |
| [#1084](https://www.erdosproblems.com/1084), sphere contact numbers | Exact integer certificates for at most **25 contacts among 10 balls** and **29 among 11**, with explicit matching packings. They apply to all packings, with no rigidity or general-position hypothesis. | These numbers were already observed in [Holmes-Cerfon’s catalogue](https://personal.math.ubc.ca/~holmescerfon/packings.html). The contribution is the exact upper-bound argument, extending the scope of [Strachan’s proof through 9](https://arxiv.org/abs/2609.31331). No priority claim for the values. |

## 3. Short intervals and factorials

### [#1184](https://www.erdosproblems.com/1184): conditional short-interval theorem

**Assuming the Riemann hypothesis**, the draft proves the Dickman asymptotic uniformly for $k\ge\sqrt n(\log n)^{1/4+\varepsilon}$ when $\log n/\log k\to2$. It also bounds the number of starts in $[X,2X]$ that fail at a fixed tolerance, simultaneously across lengths $k\ge X^\theta/2$, by $O_{\theta,b,\eta}(X^{1-\theta}(\log X)^{1+\eta})$. [Younis](https://arxiv.org/abs/2409.05761) gives an all-start result at fixed power distance above the square-root scale under RH. This does not settle $k=\lfloor\sqrt n\rfloor$ for every start. See `1184/1184.md`. The accompanying finite checks verify algebraic identities, not the analytic argument or RH.

### [#1056](https://www.erdosproblems.com/1056): consecutive product-one intervals

**Exact literal minima:** for 15 and 16 intervals, the least primes are **26,927,543** and **156,821,579** when the singleton $\{1\}$ is allowed. The stricter [Paul J. Lee/OEIS convention](https://github.com/Paulee314/erdos1056) excludes the singleton and has different minima. The literal minimality certificate uses Lee's complete public maximum-multiplicity scan; the new witnesses were independently checked prime and interval by interval.

**Infinite quantitative partial:** the unrefereed proof gives at least $(5/4-o(1))N$ distinct primes at most $N!$ supporting three literal intervals. At least $(1/2-o(1))N$ of these support four literal intervals, or three non-singleton intervals. The second constant was already known for three strict intervals in the [December 12 shifted-factorials note](https://github.com/convarianceco-create/erdos-1056-shifted-factorials). This does not establish arbitrarily many intervals for a single prime. See the two notes and programs in 1056/.

## Reproduction

Each numbered directory contains the corresponding proof or notes, with the tables, code, and verification logs where applicable. Compilers and commands are described in the notes. The supplied SHA-256 manifest covers the packaged source and result files; run `sha256sum -c SHA256SUMS.txt` from this directory. Keep the conditional claims separate from the unconditional ones when sharing these results. Nothing was posted or submitted.
