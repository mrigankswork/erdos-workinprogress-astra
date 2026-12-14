# Erdős #393: exact factorial widths, 801–1027

**Finite result.** For \(N=n!\), let \(f(n)\) be the least positive width \(\max F-\min F\) of a set \(F\) of distinct positive integers with product \(N\). The supplied records certify every value for \(801\le n\le1027\) and separately check \(n=100,512,699,798,799,800\).

| n | f(n) | n | f(n) |
|---:|---:|---:|---:|
| 100 | 96 | 801 | 796 |
| 512 | 510 | 850 | 845 |
| 699 | 688 | 871 | 865 |
| 798 | 792 | 900 | 896 |
| 799 | 792 | 950 | 942 |
| 800 | 796 | 1000 | 995 |

The last four values are \((1022,1022,1024,1024)\) at \(n=1024,1025,1026,1027\). Over the 227 consecutive cases the maximum \(n-f(n)\) is 10, attained at \(941,942,959,1021,1022\). Only \(1024,1026\) attain the trivial width \(n-2\). These are exact finite facts, not claims about larger \(n\).

## Independent evidence

The two main scripts were frozen before comparing against older output. All six specified audits and all 70 overlapping widths from 801 through 870 agree with the earlier private calculations. The present files include witnesses and checkable **lower bounds**. No floating-point optimization result is accepted as proof.

The public [July working report](https://www.erdosproblemaday.com/report/393) extended [OEIS A388302](https://oeis.org/A388302) through 100 and used the geometric-mean restriction. A search on 13 December 2026 did not locate a public exact table covering the extension here, including a targeted check of the prior 60 days. That is not a guarantee of priority. The [13 December Lean report](https://www.erdosproblemaday.com/day/393-abc-in-lean-factorial-span-rebuilt) concerns the separate asymptotic question; the computation below does not use abc or claim that result.

## Why the lower-bound check is complete

The verifier first checks that the supplied positive factors are strictly increasing, multiply to \(N\), and have recorded width \(w\le n-2\). It then rules out **every** factorization of width at most \(W=w-1\). In particular it does not presume monotonicity of \(f(n)\) in \(n\), or require that a smaller factorization have as many factors as the witness.

### 1. All possible starting values

A factorization of smaller positive width can be taken to have minimum \(x\ge2\). If 1 occurs with at least two further factors, dropping 1 decreases width. The two-factor case \(\{1,N\}\) is too wide for \(n\ge3\). With \(t\) distinct factors in \([x,x+W]\),
\[
 2\le t\le W+1,\qquad x\le N^{1/t}\le x+W.
\]
Consequently, for \(r=\lfloor N^{1/t}\rfloor\), it suffices to check \(\max(2,r-W)\le x\le r\). The checker proves \(r^t\le N<(r+1)^t\) with integer exponentiation for every \(t\). A floating-point seed makes this faster; failure of that seed triggers exact bisection.

### 2. An exact group exclusion using powers of two

Group consecutive possible starts \(l\le x\le h\) with \(h-l\le W\). Every possible factor is in \([l,h+W]\). For \(q=2^j\), if this outer interval contains no multiple of \(q\), neither it nor any higher power contributes. Otherwise any individual window \([x,x+W]\) has at most \(1+\lfloor W/q\rfloor\) multiples. Summing these upper bounds gives an upper bound \(U\) for the 2-adic valuation of the entire window product.

Every such window includes \([h,l+W]\). A number \(y\) there not dividing \(N\) is unavailable, so subtract its \(v_2(y)\) from \(U\). If the result drops below \(v_2(N)\), the whole group is impossible. This test only removes impossible starts. The checker uses a different grouping from the discovery routine.

### 3. Omitted factors

For every surviving start \(x\), reject \(x\nmid N\). Form the set \(S\) of **all** divisors of \(N\) in \([x,x+W]\). If \(N\nmid\prod S\), no subset works. Otherwise set
\[
 Q=(\prod S)/N .
\]
A solution of minimum \(x\) exists exactly when a subset of \(S\setminus\{x\}\) has product \(Q\): that subset is what must be omitted. For this target, remove from consideration all numbers that do not divide \(Q\). Write \(L\) for the remaining candidates. The verifier accepts no exclusion for \(Q=1\), since then omitting nothing works. If \(Q\nmid\prod L\), exclusion is immediate and needs no saved data.

### 4. Integer separating weights and finite proof trees

When divisibility does not suffice, one certificate gives signed integer weights \(c_p\) at selected primes. Put \(g(z)=\sum_p c_p v_p(z)\). The verifier directly checks
\[
                    g(Q)>\sum_{y\in L}\max(0,g(y)).
\]
Indeed, if any subset had product \(Q\), its weights would add to \(g(Q)\), whereas the right side bounds the weight of every subset. The test is exact even if some weights are negative.

Alternatively a record names \(y\in L\) and proves **both** alternatives impossible. The first child forbids \(y\); the second selects it, changes \(Q\) to \(Q/y\), and removes \(y\). The children use the same rules on the smaller set. In the JSON proof trees, `weights` holds the nonzero prime-weight pairs, `div` requests the direct divisibility test, and `split` identifies a branch with `in` and `out` children. Absence of a stored tree authorizes only a direct rejection, not an assumption of infeasibility. Even redundant stored trees are checked.

## Files and replay

- `certificates.jsonl` contains 233 records, each with \(n\), width, factors, and proof trees keyed by the potential minimum \(x\). Search statistics are diagnostic and are not used to validate the result.
- `verified.csv` records widths and counts from the standalone checker. A weight rejection is a leaf of a proof tree, not necessarily a distinct starting value.
- `verify.py` uses only Python's standard library, version 3.10 or later. `parallel.py` optionally runs the same tests over several processes.
- `discover.py` searches for witnesses and integer weights with NumPy and SciPy. Discovery may return different valid witnesses or trees across versions. Optimality verification does not need either package.
- `frozen.sha256` records the two scripts' hashes from before comparison with the old results. `checksums.sha256` covers the packaged files.

From the folder, check and reproduce:

```sh
sha256sum -c checksums.sha256
python3 verify.py certificates.jsonl > replay.csv
cmp verified.csv replay.csv
```

Or use `python3 parallel.py 3 certificates.jsonl > replay.csv`. To rerun discovery with SciPy installed:

```sh
python3 discover.py rediscovered.jsonl 100 512 699 798-1027
python3 verify.py rediscovered.jsonl > rediscovered.csv
cut -d, -f1,2 verified.csv > expected.txt
cut -d, -f1,2 rediscovered.csv > observed.txt
cmp expected.txt observed.txt
```

