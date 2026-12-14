# Erdős #404: even starting values at p=2

For an integer $a\ge1$, let $f(a,2)$ be the greatest $K$ such that $2^K$ divides a finite sum of distinct factorials, whose first term is $a!$. Put $V(a)=a-s_2(a)=v_2(a!)$ and $g=f(a,2)-V(a)$. This result does not prove all pairs are finite.

The enclosed table gives exact $f(a,2)$ for all 128 even starts $258\le a\le512$. One checked case, $a=510$, appears explicitly in [Kitamura's prior repository](https://github.com/KitaKen1/erdos-404-p2-landscape) and is **not new**. The conservative novelty shortlist contains 53 exact entries, excluding lower-depth entries that may follow from the earlier $a\le256$ table by the known or newly proved lifting congruences. In particular the record is not “128 new values”. Example values: $f(278,2)=548$, $f(286,2)=668$, $f(448,2)=652$, and $f(466,2)=637$.

## Two exact decisions

* Producer: pair consecutive even/odd factorials $n!$ and $(n+1)!$ with common valuation $V(n)$. Divide the previous surviving sums and both terms by $2^{V(n)}$. Add all four choices (only two at the starting pair because $a!$ is compulsory). If a normalized sum is not divisible by $2^{V(n+2)-V(n)}$, no later term can raise its valuation. Retain only divisible sums and shift right by that gap. If none survive, the largest exact valuation among this pair's sums is the true finite optimum: older rejected sums had smaller valuation than the current surviving precision. Odd factorial parts can be kept modulo a fixed precision cap. If that cap is reached with survivors, report only a lower bound, not an exact value.
* Independent verifier `independent404.py`: no normalization or paired updates. It calculates the factorials modulo $2^K$ and tracks actual unnormalized subset sum residues one factorial at a time, with $a!$ compulsory. A partial sum that fails divisibility by the next factorial's valuation can be discarded, since no later factorial changes those low bits. Eventually all as-yet-unprocessed terms are already zero mod $2^K$. For each row the independent checker finds a solution at $K=f(a,2)$ and none at $K+1$. Input precision labels are assertions, not pruning bounds within a decision. All 128 pass.

## A stronger periodicity lemma

For even $a$, let $t=v_2(a+2)$. Then $g\ge3t$: the normalized sum of the terms at offsets 0, 1 and 3 is
$$1+(a+1)+(a+1)(a+2)(a+3)=(a+2)^3.$$
If $g$ is finite, then $f(b,2)-V(b)=g$ for all $b\equiv a\pmod{2^{g+1-t}}$.

To prove the periodicity, for every target extra exponent $G\ge1$, offset 1 is obligatory: normalized offset 0 is 1, offset 1 is odd, and all later offsets are even. With offset 1 present, the normalized sum for every fixed subset pattern is $(a+2)B(a)$ for an integer polynomial $B$. This follows because the sum of the first two offsets is $a+2$, and every later rising product contains $a+2$. If $G>2t$, then a shift of $a$ by a multiple of $2^{G-t}$ leaves $t$ unchanged and leaves the truth of $2^{G-t}\mid B(a)$ unchanged, for every pattern. Thus threshold success is invariant under the shift. Apply this separately at $G=g$ and $G=g+1$; both satisfy $G>2t$, and their congruences hold under the larger modulus claimed. For $t>1$ the modulus is smaller than the earlier $2^g$ period statement.

The 53 rows in `conservative_new.csv` exclude $a=510$ and require $g+1-t\ge9$. Their normalized depth is not obtained by a lift from a prior start $1\le b\le256$ via either modulus above: the difference of start values is strictly between zero and 512, and if an older value with the same depth could lift, its valuation $t$ would agree (the modulus preserves $t$), giving the same lower bound of 512 for the modulus. This novelty criterion is relative to the earlier cited table and explicitly identified outliers, not to unknown sources.

Replay: `python3 independent404.py even_258_512.csv`.
