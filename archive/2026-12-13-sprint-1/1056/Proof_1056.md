STATUS: PARTIAL for Erdős #1056. Unrefereed quantitative extension for **three intervals under the literal, singleton-allowed wording**. No all-$k$ proof or new record for $k$.

# Distinct primes for three adjacent products

## Baseline and interpretation

- The [problem](https://erdosproblems.ai/problems/1056) remains open. [Formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1056.lean#L32-L43) uses strictly increasing natural boundaries and nonempty half-open intervals, hence allows the singleton $\{1\}$. The union avoids multiples of $p$ and translates into $[1,p-1]$ by a multiple of $p$. Then $k$ adjacent intervals are equivalent to $k+1$ equal factorials at increasing cuts in $[0,p-1]$. Excluding $\{1\}$ is equivalent to using only cuts $1,\ldots,p-1$ as far as simultaneous existence is concerned: a zero cut can be changed to one if the next cut exceeds one. Only the residue $1$ admits consecutive equal cuts, at 0 and 1. The all-$k$ questions agree because dropping the singleton costs at most one interval.
- [A060427 source](https://raw.githubusercontent.com/oeis/oeisdata/main/seq/A060/A060427.seq) and [Paul J. Lee's repository](https://github.com/Paulee314/erdos1056) give the non-singleton table through **16**, superseding the older 14-interval record: $34\,614\,961$ and $169\,916\,011$ for 15 and 16, respectively. These minima are source reports, not re-proved here.
- [Agustín-Aquino and Hernández Santiago](https://github.com/octavioalberto/tetrads/blob/main/tetrads.tex) obtain infinitely many tetrad primes. The [12 December shifted-factorials note, §§1–6](https://github.com/convarianceco-create/erdos-1056-shifted-factorials) develops the phase, truncation and counting argument and deduces $N/2-o(N)$ distinct primes at most $N!$ giving three non-singleton intervals. This adaptation extends the matching argument to simultaneous opposite signs on part of the range. The distinction between a strict tetrad and a literal tetrad matters: the larger count below **does not** improve the strict three-interval constant. No priority claim is made.

## Proposition

For integers $N\to\infty$, match all but $o(N)$ of the following **labelled rows** to mutually distinct prime divisors $4N<p\le N!$ of their entries:

1. $n!-1$ for $3\le n<N$;
2. $n!+1$ for even $N/2<n<N$.

In particular at least $(5/4-o(1))N$ such primes have three adjacent nonempty intervals of product one when the singleton is allowed. In this same choice of primes, at least $(1/2-o(1))N$ have **four** such intervals, or three with no singleton.

Indeed for the minus rows use cuts $0,1,n,p-2$. For plus rows use $0,1,p-1-n,p-2$. In the latter case $n$ is even and $n!(p-1-n)!\equiv(-1)^{n+1}$ gives residue one at the reflected cut. For an odd minus row both $n$ and $p-1-n$ have residue one, giving the five cuts $0,1,n,p-1-n,p-2$. All displayed lists are strict since $p>4N$. This is about **many primes**, not many rows at one prime.

## Proof of the matching assertion

Fix $K\ge1$ integral and $0<\epsilon<1/10$, and write $L=\log N$. Divide each entry by $n!$ to get $X_n=1-1/n!$ or $Y_n=1+1/n!$. For indices with both labels, replace $Y_n$ in a multiplicative relation using $X_n Y_n=1-1/(n!)^2$. Thus the distinct effective levels and bases are
$$\lambda=n,\quad b_\lambda=1/n!;\qquad
\lambda=2n>N,\quad b_\lambda=1/(n!)^2.$$
The second type occurs only for the even indices in row family 2. This is the key reason the additional rows need not collide with the original levels. We prove there are no nonzero relations $\prod_\lambda(1-b_\lambda)^{e_\lambda}=1$ of height $|e_\lambda|\le 2N^K$ after removing $O(\epsilon N)+o_{K,\epsilon}(N)$ indices. If either level for a paired index must be dropped, discard both of its rows. The exponent change $(u,v)\mapsto(u-v,v)$ is invertible, so this suffices for relations in the original rows of height $N^K$.

**Phase choice.** Choose a fixed prime $q>K+3$ so large that $q^2>H=\lceil4q/\epsilon\rceil$. There are fixed $\tau>0$ and $\eta>0$ with
$$\eta<\{\tau\log(q/j)\}<\epsilon/2\quad(1\le j\le H,\ j\ne q).$$
To see this, prescribe phases $-\delta\log p+(\epsilon/4)\mathbf1_{p=q}$ at primes $p\le H$ with $\delta=\epsilon/(20\log(2H))$. For $q\nmid j$ the induced difference lies between $\epsilon/5$ and $3\epsilon/10$; for $j=qa$, $a>1$, it is $\delta\log a>0$ since $q^2>H$. The real flow $(\tau\log p\bmod1)_{p\le H}$ is dense: every nonconstant Fourier character averages to zero by unique factorization, and approximation of continuous functions by trigonometric polynomials gives the claim. Approximate the finitely many phases sufficiently closely and take a positive lower margin.

**Deletions.** Drop levels below $\epsilon N$. By averaging a common shift $\beta\bmod1$, at most $2\epsilon N$ further levels need be discarded to ensure
$$\phi(\lambda)=\{\tau\log(\lambda/N)+\beta\}\le1-\epsilon.$$
Choose a fixed small $c>0$ so $|j\lambda-q\mu|\le cN$ for remaining levels implies $j\le H$ and $|\tau\log(j\lambda/(q\mu))|<\eta/2$ (reduce $\eta$ if needed). Partition $[0,2N]$ into fixed equal cells of width below $cN/(3q)$ with $N$ a boundary. Delete every level within $w=N/\sqrt L$ of any boundary, at cost $o_{K,\epsilon}(N)$. Deleting both rows of an affected pair at most doubles these costs.

**Isolated band.** Suppose a nonzero relation survives. Let $\mu$ maximize $\phi$ on its nonzero support. If $|j\lambda-q\mu|\le cN$ on that support and $j\ne q$, then
$$\phi(\lambda)\equiv\phi(\mu)+\tau\log(q/j)+\tau\log(j\lambda/(q\mu))\pmod1.$$
The last two terms together have representative strictly between zero and $\epsilon$, so there is no wrap and maximality fails. Thus only $j=q$ contributes near $q\mu$. For the cell $(a,b)$ containing $\mu$, this covers $[qa-qw,qb+qw]$ for large $N$, and neither endpoint $qa,qb$ has any contributing levels within $qw$.

**Exact truncation.** Taking real logs gives $\sum_\lambda e_\lambda\sum_{j\ge1} b_\lambda^j/j=0$. At either cutoff $u=qa,qb$ keep terms with $j\lambda\le u$. All included $j$ are at most $H$. The denominator divides $\lfloor u\rfloor!\operatorname{lcm}(1,\ldots,H)$: for $\lambda=rn$ with $r=1,2$, $(n!)^{rj}$ divides $(rjn)!$ by the multinomial coefficient. The log of that common denominator is at most $uL+O_{K,\epsilon}(N)$. Uniformly $\log(1/b_\lambda)=\lambda L+O_\epsilon(N)$. The first omitted power for each supported level has $j\le H+1$ and $j\lambda\ge u+qw$; the later terms decay at least geometrically. Hence even after summing all coefficients, the tail has modulus at most $\exp(-(u+qw)L+O_{K,\epsilon}(N))$. Multiplying the prefix by its denominator gives an integer of absolute value below one. Both prefixes vanish.

Subtract and multiply by $q$ to get $\sum_{a<\lambda<b}e_\lambda b_\lambda^q=0$. Every level in that cell is of the same type because $N$ was a boundary. Successive bases decrease by a factor at most $1/(\epsilon N)$ for large $N$. Dividing by the first nonzero base to power $q$, the remaining terms together have absolute value $O_{K,\epsilon}(N^{K+1-q})<1$, impossible for the leading nonzero integer coefficient.

**Counting.** For any subset $S$ of the retained labelled rows, write $s=|S|$, and let $d$ count the distinct prime divisors above $4N$ of its entries. Independent exponents $0,\ldots,N^K$ on the original normalized rows give at least $N^{Ks}$ distinct products. Small-prime signed valuations have magnitude $O_K(N^{K+2}L)$ each and total logarithmic coding cost $O_K(N)$ by $\pi(4N)=O(N/L)$. The $d$ larger valuations are nonnegative and sum to $O(N^{K+2})$ since each prime exceeds $4N$. For $d\le 2N$, stars and bars bounds the remaining log count by
$$\log\binom{\lfloor C N^{K+2}\rfloor+d}{d}\le (K+1)dL+O_K(N),$$
using $d\log(N/d)=O(N)$, with $d=0$ interpreted separately. Larger $d$ already exceeds $s$. Thus $s-d\le 2N/(K+1)+O_K(N/L)$ uniformly. Restoring deleted rows adds at most $O(\epsilon N)+o_{K,\epsilon}(N)$ to the worst deficit. First let $N\to\infty$, then take $K$ arbitrarily large and $\epsilon$ arbitrarily small. Hall's theorem after adjoining the worst deficit in universal dummy neighbors gives the matching. Finally $n<N$ makes each prime divisor at most $N!$.

**Limits.** The disjoint-level trick breaks down upon adding even plus rows with $2n\le N$, since the original level $2n$ is already present. More importantly the matching intentionally spreads rows over different primes. To tackle unbounded $k$, one would need to force many independent odd minus seeds at a *single* prime, or a different mechanism entirely.

