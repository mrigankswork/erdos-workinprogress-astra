# Erdős #404: growing-block transfer and a near-one-third exponent

**Partial theorems only.** The transfer uses binary words at every height, not repeated-digit choices. Its average is over a variable starting parameter and primitive frequencies. This distinction is essential: it does not assert that a prescribed residue can be repaired at every jump of one integer orbit.

At the single explicit prime \(p=1009\), put
\[
 \delta=p^{-4}\left(1+\frac{2}{p-1}\right)<10^{-12},\qquad
 \beta=(1-\delta)/3,\qquad \gamma=1-\beta=(2+\delta)/3.
\]
There is a constant \(c>0\) for which the following hold.

1. For \(g_p(a)=f(a,p)-v_p(a!)\), and \(b_p\) the Haar probability of a successful p-adic parameter, the usual **binary** problem has
\[
 \frac1X\#\{1\le a\le X:g_p(a)\ge
    \lfloor X^\beta\exp(c\log X/\log\log X)\rfloor\}\longrightarrow b_p .
\]
This also holds uniformly on any arithmetic progression of length \(X\) and step prime to \(p\), using this same length-based threshold. The previous exponent in *Polynomial depth* at this prime was any fixed number below \(1007/3029\).
2. For one **ordinary integer start** with repetitions allowed, the deterministic caps giving full coverage of the normalized tail from \(p!\) can be chosen with
\[
 B_i=O(\log(2i)),\qquad
 \sum_{p\le i\le X}(B_i-1)
   \ll X^\gamma\exp(-c\log X/\log\log X).
\]
In particular the fixed-start zero beginning at \(1!\) with this repetition budget follows from Wilson. The rows triggering corrections satisfy the same count in every translated interval of length \(X\), uniformly. The translated bound counts triggers, not all extra individual copies.

Both require only the finite two-alphabet check below and the arguments given here and in the cited companion notes. For comparison, the [Davis collection](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/) gives the qualitative full-density statement at a large constant times logarithmic precision. No priority claim is made.

## 1. Two binary row alphabets

For \(P_i(x)=\prod_{a=1}^i(x+a)\), \(P_0=1\), write \(R(x)=\sum_{i=0}^{p-1}e_iP_i(x)\). Use two disjoint fixed sets of row positions, both avoiding the last two positions, such that each set alone gives every value of \(R(-p)\bmod p^9\) by its binary words. The reproducible verifier is

~~~sh
g++ -O3 -std=c++17 verify_404_nine_twice.cpp -o verify_404_nine_twice
./verify_404_nine_twice
~~~

Run with assertions enabled. Reversed indices are \(j=p-1-i\); the weights modulo \(p^9\) start with \(w_{p-1}=1\) and satisfy \(w_{j-1}=-j w_j\). The code uses the modulus \(p^{11}\) before projection. From \(2\le j<p\) it removes two disjoint ten-term first-digit patterns congruent up to individual signs to a common unit times \(1,2,4,\ldots,2^9\) in geometric order. Complementing a negatively signed bit translates the support, so each pattern covers the first digit. For each alphabet it then uses four disjoint trees of depths \(d=1,2,3,4\), consuming \(15\cdot2^d+4\) bits apiece, except the second alphabet's depth-one tree uses one extra bit. The same leaf-list and bucket-merge invariant as in *An explicit fixed-prime binary bridge* applies: at the first merge keep all child sums divisible by \(p\) and divide by \(p\); at later merges keep all divisible by \(p^2\) and divide by \(p^2\). Thus a depth-\(d\) root contains only values achieved by actual subsets after dividing by \(p^{2d-1}\); the code checks each residue modulo \(p^2\) occurs. All eight roots reported zero missing. Adding the trees in order fills all nine digits. The two alphabets consume \(20+933=953\) indices in total.

For each alphabet take one representative word for each of these \(p^9\) residues, uniformly; keep the laws fixed, independently sampled on every row. In particular **entire distinct words** have probability \(p^{-9}\), and when viewed as ordinary signed reciprocal factorials the offsets \(0,1\) are both unused.

## 2. Reverse steps and one large block

Use either law separately. With \(x\in p\mathbb Z_p\), let \(Z(x)=\sum_{i\ge0} e_iP_i(x)\) from independent rows. For \(e_k(u)=\exp(2\pi i(u\bmod p^k)/p^k)\) define
\[
 D_k(x)=\sum_{t\bmod p^k,\ p\nmid t}|\mathbb E e_k(tZ(x))|^2,
 \qquad T_k(x)=1+\sum_{j=1}^k D_j(x).
\]
A completed row ending just before a gate of height \(s\) costs at most \(p^{\tau(s)}\), \(\tau(s)=(2s-9)_+\), in the reverse sum over parameters and characters on a fixed valuation itinerary. A terminal digit \(g\le s\) costs at most \(p^{(g-9)_+}\). These are the single-step and terminal bounds in *Exact reverse transfer and small primitive phases*, with \(K=9\). At a terminal digit the parameter is fixed modulo \(p^g\) to \(-p\); at a completed step the bound holds separately for each fixed downstream parameter and primitive character. Thus these factors can be multiplied when summing backwards.

The following bound replaces an **entire block of \(R\) completed rows**, not a bounded-depth merge. Denote its length in positions by \(J=pR\), its last gate by \(y=x+J\), its last height by \(s=v_p(y)\), and put
\[
 d= v_p((J-1)!),\qquad b=\lfloor\log_p J\rfloor .
\]
Suppose \(b<s\) and \(3(J-1)!<p^{s-2b}\). Let the downstream precision be \(m\ge1\); fix the downstream state \(y_0\bmod p^m, u\bmod p^m\), with \(u\) a unit. Then the total squared block factor summed over all predecessor parameters and unit characters is at most
\[
                 p^{\min(2s,m+s)+2d-9R}.                              \tag{1}
\]
Since \(d\le pR/(p-1)\), this saves more than six base-\(p\) digits per row relative to the crude \(p^{2s}\) loss. The number of rows \(R\) can grow proportionally to \(s/\log s\) for a fixed prime.

**Proof.** Put \(k=m+s+d\). The conditions on \(x,t\bmod p^k\) are \(y\equiv y_0\bmod p^m,\ v_p(y)=s\) and \(tP_J(x)\equiv p^{s+d}u\bmod p^k\). In fact \(v_p(P_{J-1}(x))=d\), because \(v_p(y-i)=v_p(i)\) for \(1\le i<J\). Lift both \(x,t\) freely to residues modulo \(p^{k+b}\). This multiplies the sum by \(p^{2b}\) since all the original conditions and the block phases depend only on the projections modulo \(p^k\). Taking the integer representative \(0\le y<p^{k+b}\) first, define
\[
 \lambda=t\prod_{i=1}^{J-1}(y-i)/p^d\bmod p^{k+b},\qquad
 w=\lambda y\bmod p^{k+b}.
\]
The product divided by \(p^d\) is a unit. The pair \((\lambda,w)\) determines the lifted \(y\), hence the lifted \(x,t\). There are \(p^{d+b}\) possible \(w\)'s since \(w\equiv p^s u\bmod p^{m+s}\). For fixed \(w\), allowed \(\lambda\)'s are either empty or all units in a single class modulo \(p^{a_0}\), \(a_0=(m-s)_+\): this is just the constraint \(w/\lambda\equiv y_0\bmod p^m\).

At offset \(j\) from the end, \(0\le j<J\), the phase numerator is
\[
 tP_{J-1-j}(x)=p^d\lambda\prod_{i=1}^j(y-i)^{-1}
     =A_j\lambda+B_j w+\sum_{l\ge2} C_{jl} w^l\lambda^{1-l}\pmod{p^k},
 \qquad A_j=(-1)^j p^d/j!.
\]
The series converges because \(s>b\); coefficient valuations satisfy
\(v_p(C_{jl})\ge d-v_p(j!)-lb\ge-lb\) by expanding each factor. Although the formal coefficients can have denominators, the evaluated terms are integral. The extra \(b\) digits in \(w\) matter: a change by \(p^{k+b}\) gives valuation at least \(k+b+(l-1)s-lb\ge k\) for \(l\ge1\). Thus the expansion really is well defined at the needed precision.

For each such \(w\), further group \(\lambda\) into classes modulo \(p^a\), \(a=\max(0,k-2s+2b)\ge a_0\). Then all the terms of degree \(l\ge2\) are constant modulo \(p^k\) on each class, since \(a+l(s-b)\ge k\). Writing \(\lambda=\lambda_*+p^a z\), the dependence on \(z\) is the linear character at level \(k-a\) of the word sum of \(A_j\), times a fixed phase depending on the word. Extend that linear-character formula to all \(z\bmod p^{k+b-a}\) and bound the original nonnegative squared sum by the enlarged one. The word sums are distinct modulo \(p^{k-a}\). Indeed \(k-a=\min(k,2s-2b)\ge s-2b\), and multiplying by the unit \((J-1)!/p^d\) gives signed integer weights \((-1)^j(J-1)!/j!\). The permitted offsets omit \(0,1\); the first differing reciprocal factorial dominates all the later ones, and the absolute difference is below \(3(J-1)!\). Thus orthogonality, with \(p^b\) repetitions of each frequency, yields \(p^{k+b-a-9R}\) per class. There are at most \(p^{a-a_0}\) classes and \(p^{d+b}\) choices of \(w\). Dividing by the original \(p^{2b}\) lift multiplicity proves (1). The proof bounds each fixed downstream state separately and hence allows any independent downstream weighting.

## 3. A short suffix with small error, except on a sparse set

Number rows by \(r\), with first factorial index \(rp\), and let
\(s_r=1+v_p(r+1)\) be the jump at the end of that row. For \(t\) completed rows before row \(r\), define
\[
 d(r,t)=\max_{j=1,2;\ 1\le g\le s_r}
 D^{(j)}_{s_{r-t}+\cdots+s_{r-1}+g}((r-t)p).
\]
Here \(j\) chooses the alphabet. All quantities for positive integer rows are finite. For a large integer \(L\), put
\[
 R=\left\lfloor\frac{L}{100p\log_p L}\right\rfloor,\quad
 U=L+R,\qquad B=\beta L+R.
\]
For any list of rows \(r>U\) whose terminal starting parameters \(rp\) are distinct modulo \(p^L\), one has
\[
 \sum_r \min\left(1,\ s_r\min_{L\le t\le U}d(r,t)\right)
   \ \le\ p^{\gamma L-R+O_p(\log L)}.                              \tag{2}
\]
The same proof works for row windows on a list of p-adic parameters, with a term of one if any of the last \(U+1\) jumps is infinite, or if a jump exceeds \(B\).

**Proof.** Discard rows having any jump above \(B\) among the last \(U+1\), including the terminal jump. There are at most \((U+1)p^{L-\lfloor B\rfloor}\) discarded: at each offset it is a single class at depth \(\lfloor B\rfloor\) in the terminal parameter. This gives the right-hand order.

For the others take \(t=L\), except that if one of these \(L\) completed jumps has height \(s\ge L/5\), extend to the left as much as needed to include \(R\) completed rows ending at this jump. This keeps \(t\le U\). There is at most one jump over \(1+\log_p(U+1)\) in the entire window. There are only \(L^{O_p(1)}\) choices of the sequence of jump heights, \(t\), and terminal digit \(g\): specify the row residue modulo the least power of \(p\) exceeding \(U+1\), the possible single larger valuation, and \(g\). For each choice the depth \(k=s_{r-t}+\cdots+s_{r-1}+g\) is fixed and at least \(L+1\). The sampled parameters \((r-t)p\) are distinct modulo \(p^k\). Thus the reverse sums in Section 2 bound the entire sampled sum of \(D_k\) on that choice. No shortened suffix or repeated use of a residue at lower precision is involved.

For all the single steps other than the one possible large jump, the sum of their \(\tau\)'s is at most \(\delta(U+1)+O_p(\log L)\). Indeed
\[
 \tau(1+v_p(i))=1_{p^4\mid i}+2\sum_{a\ge5}1_{p^a\mid i}.
\]
After excluding a largest valuation, only \(O_p(\log L)\) powers can occur. Count multiples in an interval of \(U+1\) rows. This gives \(\delta=p^{-4}+2\sum_{a\ge5}p^{-a}\). The same upper bound holds with any additional steps deleted.

If no completed jump reaches \(L/5\) in the original \(L\) completed rows, the remaining exceptional cost in the exponent is at most \(\max(2L/5,B)\) by the single-step and terminal bounds. Together with the ordinary costs this is less than \(\gamma L-2R\) for large \(L\). In the other case apply (1) to the designated \(R\) completed rows. Its hypotheses hold since \(J=pR\) and \(\log_p(3(J-1)!)\le L/100+O_p(1)\), whereas \(s\ge L/5\) and \(b=O_p(\log L)\). The total exponent is at most
\[
 \delta(U+1)+2B+2pR/(p-1)-9R+O_p(\log L)
 \le \gamma L-4R+O_p(\log L).
\]
Here the terminal jump has only logarithmic size, and \(\delta+2\beta=\gamma\). Summing over the polynomially many choices, the two laws, and the outside factor \(s_r\le B\) proves (2).

## 4. The ordinary fixed-start relaxation

There is a single set of correction triggers, valid simultaneously in every translated interval. It is useful to choose the per-row tolerance recursively, rather than fixing a precision loss per row; this preserves the saving on the scale \(R\).

Fix \(a=10^{-3}\). Starting at \(r=1\), set
\[
 E_r=s_r\min_{0\le t<r}
   \left(d(r,t)\prod_{i=r-t}^{r-1}(1-a_i)^{-s_i}\right).
\]
If \(E_r>a/2\), mark the row, put \(a_r=0\), and charge \(\omega_r=a\). Otherwise put \(a_r=2E_r/s_r\) and \(\omega_r=2E_r\). Then \(s_ra_r\le\omega_r\le a\), and for any \(0\le t<r\)
\[
 \omega_r\le 2s_r d(r,t)
                 \exp\left(2\sum_{i=r-t}^{r-1}\omega_i\right).          \tag{3}
\]
These are deterministic definitions using only the binary laws.

To check validity, apply the independent correction variable of *Recursive corrections* (equivalently *Recursive carries*) to each marked row, with its variable attached at its earliest possible position. Apply the rolling normalization of *One fixed integer start with power-sparse repetitions*, Section 5, with these \(a_r\). At a marked row its correction is uniform through the endpoint, so every digit's discrepancy is zero even after previous reweightings, which are constant on each preceding class. At an unmarked row take the minimizing suffix in \(E_r\). Before reweightings within the suffix, the discrepancy of the new digit (for any \(1\le g\le s_r\)) is bounded by \(d(r,t)\): the product of the two binary Fourier factors is bounded in primitive \(\ell^1\) by Cauchy–Schwarz, earlier attachments form an independent uniform prefix at the cut, and independent correction summands cannot increase discrepancy. The reweightings of completed rows of the suffix cost the displayed product in \(E_r\); those of the current row cost at most \((1-a_r)^{-s_r}\le e^{2a}<2\). The discrepancy is therefore at most \(2E_r/s_r=a_r\), including if this vanishes. This justifies every renormalization and hence full coverage as in that proof.

Now take any interval of \(X\) consecutive row numbers, put \(L=\lceil\log_p X\rceil+1\), so their \(rp\)'s are distinct modulo \(p^L\). The at most \(U\) initial rows with \(r\le U\) cost \(O(U)\). For all others, (2) and (3) first give
\[
 \sum_{r\text{ in interval}}\omega_r
      \ll U+e^{2aU} p^{\gamma L-R+O_p(\log L)}\ll X^{0.7},
\]
uniformly in the interval. Apply this coarse result to each of the preceding intervals of length at most \(U\) in (3). Their total charge is \(O(U^{0.7})=o(R)\), so a second application of (2) and (3) gives
\[
 \#\{\text{marked rows in interval}\}\le a^{-1}\sum\omega_r
                \le p^{\gamma L-R+o(R)}.
\]
Because \(R\asymp_p\log X/\log\log X\), this proves the claimed trigger bound. The recursive correction lemma gives the logarithmic cap including all overlaps, at a polylogarithmic total cost per trigger. In a prefix through \(X\), any contributing trigger ends by \(X+O_p(\log X)\) in factorial indices. The polylogarithmic cost is absorbed by reducing the positive constant \(c\).

## 5. Higher genuinely binary precision on varying ordinary starts

Here there are no correction variables at all. Keep
\(W_l(z)=\sum_{k\le l}(D_k^{(1)}(z)+D_k^{(2)}(z))\)
for \(z\in p\mathbb Z_p\). For either alphabet the overlapping-window inequality of *Full dimension at every fixed start*, Section 2, is
\[
 \frac{T_k(z)}{T_{k-1}(z)}\le 1+D_{k-V_j(z)}(z+jp),\qquad
  V_j(z)=v_p(P_{jp}(z))<k.                                            \tag{4}
\]
This follows by grouping characters by their reduction to the suffix precision and using orthogonality for the squared prefix sums over each group.

Take \(L\) large and a list of starts \(z\in p\mathbb Z_p\) distinct modulo \(p^L\), of any size. Let \(N_L=\lfloor p^{\beta L+R/3}\rfloor\). We show that, apart from \(p^{L-\Omega_p(R)}\) starts in this list, the following implication holds:
\[
 W_L(z)\le 1/2\quad\Longrightarrow\quad
 \text{the binary tail at }z\text{ covers every class modulo }p^{N_L}.  \tag{5}
\]

For terminal rows numbered \(j=U,\ldots,N_L\) relative to the start, apply the p-adic version of (2) for each fixed \(j\) to the terminal parameters \(z+jp\), still distinct modulo \(p^L\). The sum of the capped costs over the list and all these rows is at most
\[
 (N_L+1)p^{\gamma L-R+O_p(\log L)}
        \le p^{L-2R/3+O_p(\log L)}.
\]
For clarity, use the version assigning cost one whenever a jump in the tested window exceeds \(B\). By Markov, outside the stated exceptional set the summed costs per start are at most \(1/20\), so no cap was active. For each row use the minimizing suffix in its cost and (4): the product of the ratios for all relevant digits in these rows is at most \(\exp(1/20)\) per alphabet.

For terminal rows \(0\le j<U\), we also need control over the digits \(k>L\) that occur before a full suffix is available. Discard starts with any jump above \(L/4\) in those first \(U\) rows; this costs \(p^{3L/4+O_p(\log L)}\) entries by divisibility. For the rest use the whole prefix starting at \(z\). For each valuation itinerary and terminal digit with \(k>L\), the parameters are distinct modulo \(p^k\) and the single-row reverse bounds apply to the sum of \(D_k(z)\). As above, all but one of the jumps cost together at most \(\delta U+O_p(\log L)\) in the exponent, and the remaining one costs at most \(L/2\). There are only polynomially many choices in \(L\). Thus, except at \(p^{(1/2+\delta)L+o(L)}\) additional starts, the sum of these early \(D_k\)'s is at most \(1/20\) per alphabet. Apply (4) with \(j=0\) there. This separate argument is needed: a shorter suffix whose precision is below \(L\) need not sample distinct parameter classes.

For all remaining starts with \(W_L(z)\le1/2\), we conclude
\(T_{N_L}^{(i)}(z)\le (3/2)e^{1/10}<2\)
for both laws. Orthogonality gives \(T_k=p^k\sum_b\Pr(Z=b\bmod p^k)^2\), so each support occupies over half the classes. Their sum is binary by disjointness and covers every class by pigeonhole. This proves (5).

Finally the count in (5) is uniform over all lists of representatives. Choose one offending lift in each residue class that has any; their union has Haar measure \(p^{-\Omega_p(R)}\), summable over the integer depths \(L\). Take \(G=\{z\in p\mathbb Z_p:W_\infty(z)\le1/2\}\). It has positive measure by the same argument as the explicit-prime check in *Uniformity and compatible integer starts*, Section 1: those estimates use only two disjoint laws uniform modulo \(p^2\), a property of both new laws. By Borel–Cantelli, for almost every \(z\in G\) every lift of \(z\bmod p^L\) has full tail coverage at depth \(N_L\) for all sufficiently large \(L\).

For completeness, let \(K\) be the set of parameters \(x\in\mathbb Z_p\) with a binary zero and first bit one, and \(E_l\) the corresponding success set through precision \(l\), so \(E_l\downarrow K\) by compactness. By ergodicity of translation by 1 on \(\mathbb Z_p\), almost every \(x\in K\) has a finite positive translate \(z=x+j\) in the full-measure subset of \(G\) just obtained. Exclude the countably many negative integer parameters. The prefix of a successful word before \(j\) vanishes modulo \(p^{v_p(P_j(x))}\), a fixed finite condition preserved at all sufficiently long lifts along with this valuation. The covered tail at \(z\) therefore supplies the remaining digits for any lift of \(x\bmod p^L\). Consequently the union \(H_L\) of depth-\(L\) classes wholly contained in \(E_{N_L}\) has measure tending to \(b_p=\mu(K)\): use eventual membership for almost every \(x\in K\), and \(H_L\subset E_l\) for any fixed \(l\) eventually.

For a progression of length \(X\) and step prime to \(p\), take \(L=\lceil\log_p X\rceil\). All entries are distinct modulo \(p^L\), and equidistributed to error \(O(p^l/X)\) at each fixed depth \(l\), uniformly in the progression. The sampled proportion in \(E_l\setminus H_L\) is at most \(p\mu(E_l\setminus H_L)\). Let \(X\to\infty\) and then \(l\to\infty\). This proves the asserted density at any threshold tending to infinity and at most \(N_L\), including that in the statement for sufficiently small \(c>0\).

The gain from (1) is an unbounded number of digits in an **averaged squared Fourier sum**. It is not a pointwise binary correction for a high jump. No single ordinary positive integer is proved to have unbounded binary valuation.
