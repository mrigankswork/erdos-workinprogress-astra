STATUS: PROVED — sharp theorem for a finite-field construction family; Erdős #1192 remains open for r ≥ 3

# How many signed cubic moment curves make a three-basis?

Let \(p\) be prime, \(V=\mathbb F_p^3\), and \(C=\{(t,t^2,t^3):t\in\mathbb F_p\}\). Allow a set \(B\) to be the union of translates \(v_i+\epsilon_iC\), with \(\epsilon_i\in\{1,-1\}\), and define \(K_{\min}(p)\) to be the least number of such curves for which \(3B=V\). Here repetitions of summands are allowed, as in the Erdős problem.

**Theorem.** As \(p\to\infty\) through primes,
\[
K_{\min}(p)=\Theta((\log p)^{1/3}).
\]
More precisely,
\[
(3^{1/3}-o(1))(\log_2 p)^{1/3}
\le K_{\min}(p)
\le ((81/2)^{1/3}+o(1))(\log_2 p)^{1/3}.
\]
The minimum three-fold additive energy among the covering unions in this family is \(\Theta(p^3(\log p)^2)\). Therefore this class cannot supply the \(O(p^3)\) finite blocks needed for the standard finite-field route to the order-three case. This is not a disproof of the Erdős problem; it does not rule out nontranslated affine images, differently weighted curves, thinner subsets of many curves, or entirely different constructions.

## Status and sources

- [Erdős #1192](https://www.erdosproblems.com/1192) asks whether, for every fixed \(r\ge2\), an asymptotic basis has \(\sum_{n\le x}f_r(n)^2=O_r(x)\), where \(f_r\) counts ordered representations. The [claims catalogue](https://erdosproblems.ai/problems/1192) credits only \(r=2\), settled by [Ruzsa, *A just basis* (1990)](https://doi.org/10.1007/BF01302934). [Cannold's Lean project](https://github.com/charliehcannold-ui/ruzsa-just-basis-lean#proof-outline) formalizes \(r=2\) and includes the general finite-to-infinite gluing framework. The [July working report](https://erdosproblemaday.com/report/1192) also investigates finite cyclic blocks at order three without settling the problem.
- The [Omega research log](https://github.com/the-omega-institute/trureturing/issues/8450) records the moment-curve energy certificate, gluing, an axis obstruction for the unshifted signed pair, and a counterexample for another small scalar family. The result here addresses **arbitrary translations of the two signed curves**, quantifies how many copies are necessary and sufficient for coverage, and proves the optimal energy scale in that class. Exact-number and topic searches found no earlier statement of this translation-count theorem; no comprehensive priority claim is made. No recency cutoff was used.
- The only substantive external theorem used in the explicit cubic proof is the classical [Weil bound](https://doi.org/10.1073/pnas.34.5.204) for a quadratic character summed over a squarefree polynomial. The manipulations, upper/lower bounds, and finite computation are not Lean-certified.

## 1. Representation tests

Write the target as \((x,y,z)\). If it is the sum of three points of \(C\), translate the three parameters by \(-x/3\); the centered power sums of orders two and three are \(Y=y-x^2/3\) and \(Z=z-xy+2x^3/9\). The three centered parameters must be the roots, with multiplicity, of
\[
T^3-\frac{Y}{2}T-\frac{Z}{3}.
\]
A necessary condition is that the discriminant \(Y^3/2-3Z^2\) be a square (zero allowed). For \(-C-C-C\), replace \((x,y,z)\) by \((-x,-y,-z)\).

For \(C+C-C\), write the target as \(C(a)+C(b)-C(d)\) with \(s=a+b\) and \(m=ab\). Then \(d=s-x\) and \(m=sx-(x^2+y)/2\). Substitution into the third coordinate gives
\[
z=x^3+\frac32\,s(y-x^2).
\]
If \(w=y-x^2\ne0\), this determines \(s\). The last requirement is exactly that \(s^2-4m\) be a square; after multiplication by the square \((3w/2)^2\) this is the test
\[
H(x,y,z)=(z+2x^3-3xy)^2+\frac92(y-x^2)^3
\quad\text{is a square}.
\]
For \(C-C-C\) again negate the target. Translations just replace \((x,y,z)\) by \((x-A,y-B,z-D)\), where \((A,B,D)\) is the sum of the three shifts.

Normalize each test to a **monic** quadratic in \(z\), keeping its leading multiplier \(\lambda=-3\) in the two pure-sign cases and \(\lambda=1\) in the two mixed-sign cases. Each monic form is
\[
Q(x,y,z)=(z-\phi(x,y))^2+c_0(y-\psi(x))^3,
\]
where the coefficient \(c_0\) is respectively \(-1/6,+1/6,+9/2,-9/2\) for \(+++,\;---,\;++-,\;+--\). Translations do not change these constants. They are distinct for primes \(p>13\). In mixed cases the test is required only away from their exceptional slice \(y=\psi(x)\).

## 2. A uniform counting fact

For any \(m\) distinct monic tests above, exclude the \((x,y)\) with an exceptional slice, a repeated root of a test as a polynomial in \(z\), or a collision of roots between two tests. There are \(O(m^2p)\) excluded pairs with an absolute implicit constant. Indeed, \(y-\psi(x)\) is a prime polynomial over \(\overline{\mathbb F}_p[x,y]\) and occurs to an odd power in the discriminant of the quadratic. So each form is irreducible in \(\overline{\mathbb F}_p(x,y)[z]\), and distinct monic forms are coprime. Each corresponding nonzero pair resultant, or individual discriminant, has bounded degree in \((x,y)\); the elementary polynomial zero bound over \(\mathbb F_p^2\) applies. This is uniform even if the shifts depend on \(p\).

On each remaining slice the quadratic character of each original test is \(\chi(\lambda_i Q_i)\). The number of \(z\) for which **all** are \(-1\) is
\[
\frac{p}{2^m}+O(m\sqrt p).
\]
To see this, expand \(2^{-m}\prod_{i=1}^m(1-\chi(\lambda_iQ_i))\). Away from the at most \(2m\) roots it is the exact indicator. Every nonempty product of the \(Q_i\) is squarefree with \(2|J|\) roots, so Weil bounds its character sum by \((2|J|-1)\sqrt p\). The expansion averages those errors; it does not multiply the error by \(2^m\). The leading multipliers contribute only constant signs. An identical monic form can be deduplicated: equality forces the same coefficient of \(y^3\) after completing the square in \(z\), hence the same sign type and leading multiplier.

## 3. Lower bound

With \(K\) curves there are at most \(\binom{K+2}{3}\) unordered triples of curve labels, including repeated labels, and hence at most \(m=\binom{K+2}{3}\) tests before deduplication. If \(K\le (3-\eta)^{1/3}(\log_2p)^{1/3}\) for any fixed \(0<\eta<3\), then the actual \(m\) is at most \((1/2-\eta/12)\log_2p\) for large \(p\). The exceptional slice count is \(o(p^2)\), and on every remaining slice \(p/2^m\) dominates \(m\sqrt p\). There is a \(z\) with all tests nonsquare, so that target is missed by every triple. Let \(\eta\) decrease to zero.

In particular, for a bounded number of curves a positive fraction of \(V\) is missed, not merely an exceptional point or axis.

## 4. Upper bound

Take \(k\) positive copies with vertical shifts \(a_i=3^i\) for \(0\le i<k\). When \(k=O((\log p)^{1/3})\), their \(m=k(k+1)/2\) pair sums \(d_j\) (including repeated indices) are distinct modulo \(p\): their ternary representations distinguish them, and \(2\cdot3^{k-1}<p\) eventually. Now take \(\ell\) independent uniform translations of \(-C\).

For a fixed target and one uniform negative shift, subtract that shift to get a uniform \((x,y,z)\). It is representable using two positive copies and this negative copy if any of \(H(x,y,z-d_j)\) is square, provided \(y\ne x^2\). The corresponding \(m\) monic quadratics are distinct, as their linear coefficients in \(z\) differ. The counting fact gives a probability of missing of at most
\[
2^{-m}+O(m/\sqrt p+m^2/p)\ \le\ 2^{1-m}
\]
for large \(p\) because \(m=O((\log p)^{2/3})\). The bound is uniform over the target. With independent negative shifts the failure probability for one target is at most \(2^{-\ell(m-1)}\), so the union bound is \(p^3\,2^{-\ell(m-1)}\). Choose total \(K\) just above \((81/2)^{1/3}(\log_2p)^{1/3}\) with fixed arbitrarily small relative slack, \(k\) nearest \(2K/3\) and \(\ell=K-k\). Then \(\ell(m-1)= (2/27+o(1))K^3>3\log_2p\). Positive probability of complete coverage proves existence. Equivalently, averaging gives a deterministic, inefficient greedy choice of negative translates that shrinks the uncovered set by at least the same factor at each step.

## 5. Optimal energy within the class

Two distinct same-sign translates meet in at most one point: comparing first coordinates fixes the parameter difference, and the second then fixes a parameter unless the difference is zero; that case forces identical shifts for any intersection. Opposite-sign translates meet in at most two points, because the first coordinate fixes the parameter sum and the second fixes its sum of squares. Thus any \(J\) distinct curves have union of size at least \(Jp-2\binom J2\).

For a covering union select \(J\asymp(\log p)^{1/3}\) distinct curves using the lower bound. The full union therefore has size \(\gg p(\log p)^{1/3}\). Cauchy–Schwarz on its ordered triple counts gives
\[
E_3(B)=\sum_{v\in V} r_{3,B}(v)^2\ge |B|^6/p^3\gg p^3(\log p)^2.
\]
Conversely, the three power sums determine an unordered multiset of three parameters by Newton identities (characteristic greater than three), so \(E_3(C)\le6p^3\). Reflection and translation preserve this energy. Fourier \(L^6\) Minkowski on \(V\) bounds the sixth root of the energy of the sum of the curve indicators by \(K(6p^3)^{1/6}\). The sum of the indicators dominates the indicator of the union, and the energy is monotone for nonnegative weights. The upper construction then gives \(E_3(B)=O(p^3(\log p)^2)\), matching the lower order.

## 6. Extension: the same sharp-order theorem for every fixed \(r\ge3\)

For \(\Gamma_r=\{(t,t^2,\ldots,t^r):t\in\mathbb F_p\}\), let \(K_r(p)\) be the least number of translates of \(\Gamma_r\) or \(-\Gamma_r\) whose union \(B\) has \(rB=\mathbb F_p^r\). Then, for each fixed \(r\ge3\),
\[
 K_r(p)=\Theta_r((\log p)^{1/r}),\qquad
 \min_{rB=\mathbb F_p^r} E_r(B)=\Theta_r(p^r(\log p)^2)
\]
where the minimum is restricted to this signed-translate family. In fact, the upper-bound construction in this general version uses only positive copies. The cubic proof above is elementary apart from the one-variable character sum; the general proof uses the geometry of covers of the projective line. The related shifted-polynomial method appears, for example, in [Kurlberg–Rosenzweig](https://arxiv.org/abs/1802.01215); we give the needed error with the growing number of shifts.

### Lower bound: signed moment maps and distinct discriminants

Work with \(p\) sufficiently large in terms of fixed \(r\), and write \(X=(X_1,\ldots,X_r)\) for the target after subtracting the sum of the translations. For a pattern with \(a\) plus signs and \(b=r-a\) minus signs, use the polynomials
\[
P(T)=\prod_{i=1}^{a}(1-t_iT),\qquad Q(T)=\prod_{j=1}^{b}(1-u_jT).
\]
The signed moments give
\[
P(T)/Q(T)\equiv H(T):=\exp\!\left(-\sum_{j=1}^r X_jT^j/j\right)
                       \pmod {T^{r+1}}.
\]
All truncated operations make sense because \(p>r\). Conversely, this congruence recovers the moments by taking logarithms. To solve it, write \(Q=1+\sum_{j=1}^b q_jT^j\), then set the coefficients of \(T^{a+1},\ldots,T^{a+b}\) in \(HQ\) to zero. The coefficient matrix has entries \(H_{a+i-j}\) for \(1\le i,j\le b\), so its determinant \(D\) depends only on \(X_1,\ldots,X_{r-1}\) (use \(D=1\) if \(b=0\)). It is not identically zero: for any coprime \(P,Q\) of exact degrees \(a,b\) with constant terms 1, an alternative solution \(P',Q'\) would have \(PQ'-P'Q\equiv0\bmod T^{r+1}\). Its degree is at most \(r\), hence it is zero, and the degree bounds and normalization force the same pair. Thus on \(D\ne0\) these linear equations uniquely determine \(P,Q\). The rational inverse and the polynomial moment map are inverse on their corresponding determinant-open sets in target space and coefficient space.

For this sign pattern choose \(P\) if \(a\ge2\), otherwise choose \(Q\) (which has degree at least two). Use the discriminant of its reciprocal monic polynomial, \(T^a P(1/T)\) or \(T^bQ(1/T)\), as the necessary square test. The discriminant divisor in monic coefficient space is absolutely irreducible and reduced. Its irreducibility follows by parametrizing a polynomial with one prescribed double root as \((T-z)^2G(T)\); it is generically reduced since deforming to \(((T-z)^2-v)G(T)\) makes the discriminant a nonzero multiple of \(v\) to first order when the other roots are simple and distinct from \(z\). It meets the determinant-open set: choose generic nonzero roots with exactly that double root and no common root across the two signs. Therefore its image has exactly one horizontal prime divisor with odd multiplicity, in fact multiplicity one; any further numerator or denominator factors outside the determinant-open set are vertical, because \(D\) does not involve \(X_r\). Here horizontal means a hypersurface dominating the projection onto the first \(r-1\) coordinates.

To verify horizontality and distinguish these divisors across the different tests, parametrize the generic double-root image as
\[
V+\sum_{i=1}^{r-1}w_i(t_i,t_i^2,\ldots,t_i^r).
\]
Here \(V\) is the total shift, the \(t_i\) are distinct, and the weights consist of one \(+2\) or \(-2\) and the remaining \(+1\)'s and \(-1\)'s determined by the pattern and the chosen discriminant. The Jacobian in the first \(r-1\) coordinates is full rank by the weighted Vandermonde determinant, proving dominance. At a general smooth point its tangent hyperplane has normal \((n_1,\ldots,n_r)\), and the polynomial \(\sum_{j=1}^r j n_j T^{j-1}\) has precisely the \(r-1\) distinct \(t_i\) as roots. Thus if two such hypersurfaces coincide, their generic parameter multisets coincide. Some permutation must then give a polynomial identity between the two weighted parametrizations: there are finitely many permutations, and their closed equality sets cover a dense open in an irreducible parameter space. The first coordinate gives equality of the corresponding weights, and all coordinates then give equality of the shifts. The weight multiset identifies the sign pattern and discriminant choice. This proves distinctness except for repeated copies of the same test.

The equations of the divisors, determinants, leading coefficients and resultants have degrees bounded in terms of \(r\). After fixing the first \(r-1\) coordinates outside \(O_r(m^2p^{r-2})\) exceptional fibers, the \(m\) distinct horizontal factors specialize to squarefree pairwise coprime nonconstant univariate polynomials in the last coordinate. Indeed each factor is separable as a polynomial over the rational function field in the first coordinates for sufficiently large \(p\), since its positive degree is bounded by a constant smaller than \(p\). Exclude its leading coefficient and discriminant, all pair resultants, and vertical factors. The vertical factors and cleared denominators are now nonzero constants, whose quadratic-character signs are retained in the test. Weil and the same character expansion as in Section 2 give \(p/2^m+O_r(m\sqrt p)\) last coordinates where all the tests are nonsquares. Every unordered \(r\)-tuple of labels gives at most one test, so \(m\le\binom{K+r-1}{r}\). The lower bound follows when \(K\le (r!/2-\eta)^{1/r}(\log_2 p)^{1/r}\) for any fixed \(0<\eta<r!/2\).

### Upper bound: completely split shifted polynomials

Take \(k\) fixed vertical translations of the positive curve with shifts \(1,r,\ldots,r^{k-1}\) in coordinate \(r\). Their \((r-1)\)-fold sums allowing repeats are distinct in \(\mathbb F_p\) for \(k=O_r((\log p)^{1/r})\): no base-\(r\) digit can reach \(r\), and the sums are less than \(p\) eventually. Write \(m=\binom{k+r-2}{r-1}\) for their number. Also take \(\ell\) independent uniform translates of the positive curve. For a fixed target subtract one of these uniform shifts. Newton identities turn the uniform moments into a uniform monic degree-\(r\) polynomial. Subtracting a fixed vertical sum affects only the constant term, by a fixed nonzero scalar times the shift. Hence representation reduces to at least one split polynomial among \(f(T)+z+d_j\), where \(f\) is uniform monic degree \(r\) with zero constant term, \(z\) is uniform and independent, and the \(d_j\) are distinct.

Except for an \(O_r(m^2/p)\) fraction of \(f\), the critical points of \(f\) are simple, its critical values are distinct, and the shifted finite branch sets \(\{-f(t)-d_j:f'(t)=0\}\) are pairwise disjoint. The failure conditions are bounded-degree polynomial equations in the coefficients of \(f\). They are nonidentities: \(T^r-T\) has simple distinct critical points and values for \(p>r\), and rescaling it to \(s^r f(T/s)\) scales the critical values by \(s^r\), so over the algebraic closure one can avoid the finitely many forbidden differences for given shifts. The polynomial zero bound gives the exceptional fraction.

Fix a good \(f\). For any subset \(I\) of \(j\) shifts, the geometrical Galois group of the compositum of the splitting fields in variable \(z\) is \(S_r^j\). Here are the details:
- The single-shift polynomial is irreducible over \(\overline{\mathbb F}_p(z)\) since \(z=-f(T)-d_i\) is a separable degree-\(r\) map of projective lines. Its group is transitive. At a simple finite critical value inertia is a transposition.
- Finite inertia generates the single-shift group as a normal subgroup: the quotient would give a tame cover of the projective line ramified only over infinity, impossible in degree greater than one by Riemann–Hurwitz. Tameness follows because \(p>r\) and the group order divides \(r!\). A transitive group generated by transpositions is \(S_r\).
- The full compositum embeds in \(S_r^j\) with surjective coordinate projections. Disjoint finite branch sets give a transposition supported in each individual coordinate; its conjugates give that entire coordinate subgroup. Thus the geometric group is the full product. The arithmetic group embeds in the same product, so it agrees and the constant field is \(\mathbb F_p\).

The resulting geometrically connected smooth projective Galois cover has degree \(D=(r!)^j\) and genus \(O_r(jD)\) by tame Riemann–Hurwitz. Apply the Hasse–Weil point bound and remove the fibers above branch values and infinity, at cost \(O_r(jD)\) points. A remaining \(z\) contributes \(D\) rational points precisely when all its \(j\) polynomials split distinctly, and zero otherwise: the unramified Frobenius element must be the identity in every factor. Thus the number of simultaneous splits is \(p/D+O_r(j\sqrt p+j)\). For uniform \(z\), inclusion–exclusion then gives
\[
\Pr(\text{no distinct split})\le
(1-1/r!)^m+O_r(2^m m/\sqrt p).
\]
Add the exceptional fraction in \(f\). When \(m=O_r((\log p)^{1-1/r})\), the errors are smaller than the main term, so the resulting miss probability for a single uniform shift is at most \(\exp(-c_r m)\) for some fixed \(c_r>0\). With \(\ell\) independent shifts it is at most \(\exp(-c_r\ell m)\). Taking \(k,\ell\) both a sufficiently large \(r\)-dependent constant times \((\log p)^{1/r}\) makes the union bound over \(p^r\) targets less than 1. This proves the upper bound.

### Energy

The pairwise intersection bound from Section 5 uses only the first two coordinates, so applies for every \(r\). The lower bound on the number of needed curves implies any covering union has at least \(\gg_r p(\log p)^{1/r}\) points (retain just that order of distinct curves, even if the full family is large). Cauchy–Schwarz gives \(E_r(B)\ge |B|^{2r}/p^r\). In the other direction Newton identities give \(E_r(\Gamma_r)\le r!p^r\); Fourier \(L^{2r}\) Minkowski with \(K=O_r((\log p)^{1/r})\) gives \(E_r(B)=O_r(p^r(\log p)^2)\). The orders match.

## 7. Exact sanity checks and next target

The reproducibility bundle contains `finite_check.py` and its complete output. I checked 14 primes from 17 through 71. At every prime, direct ordered triple enumeration confirmed the mixed-sign discriminant test off its exceptional slice and the pure-sign necessary condition. A seeded search using three fixed positive vertical shifts and two to four negative shifts supplied a full cover at each of these primes; direct integer triple counts independently verified all target residues and the printed energies. These are example covers, not minimality results, and they do not prove the asymptotic theorem.

| Prime | Shifts in verified cover | Missed targets from the unshifted signed pair |
| ---: | ---: | ---: |
| 17 | 5 | 1,128 |
| 31 | 6 | 5,870 |
| 53 | 6 | 28,418 |
| 71 | 6 | 64,470 |

Reproduce using Python and NumPy:
```sh
python3 finite_check.py > rerun.json
cmp rerun.json finite_checks.json
```

**Most promising next step:** change the finite block family, not just its translations. A solution still needs a three-basis of the relevant finite groups with \(O(p)\) points and \(O(p^3)\) energy, or a different construction entirely. The higher-order theorem rules out using whole signed translates at this scale; it does not bound the energy of sets formed by taking small subsets of a growing number of translates. No contact, posting, or priority claim was made.


## 8. Another low-energy family that leaves a coverage problem

The independent ruled-surface approach gives additional freedom outside the signed-translate family. For \(p>2r\), take an arbitrary function \(b:\mathbb F_p\to\mathbb F_p^{r+1}\) and set
\[
A_b=\bigl\{(t,t^2,\ldots,t^{r-1},\, b(t)+s(1,t,\ldots,t^r)):
                                \ t,s\in\mathbb F_p\bigr\}\ \subset\mathbb F_p^{2r}.
\]
Then \(E_r(A_b)=O_r(p^{2r})\), **uniformly in every offset \(b\)**. This energy bound does not imply \(rA_b=\mathbb F_p^{2r}\).

For the bound, partition the \(2r\) parameter positions of an energy equation into equality classes of their \(t\)'s. There are only \(O_r(1)\) patterns. If there are \(d\le r\) distinct \(t\)'s, after \(O(p^d)\) choices of them the linear system in the \(2r\) variables \(s\) has rank \(d\) by Vandermonde, so there are at most \(p^{2r-d}\) choices of \(s\). If \(d>r\), attach to each distinct \(t\) its signed multiplicity \(w\) across the two sides. Not all \(w\)'s can be zero, because zero weights require at least two positions each. The signed moments of orders 0 through \(r-1\) vanish; if there were at most \(r\) nonzero \(w\)'s, the Vandermonde equations would force all to vanish. Choose \(r-1\) of the nonzero-weight distinct parameters and fix the other \(d-r+1\). The \(r-1\) moment equations in those chosen variables have a nonsingular weighted Vandermonde Jacobian at every distinct solution. Bézout bounds the number of these isolated solutions by \((r-1)!\). There are thus \(O_r(p^{r+1})\) admissible choices of all \(t\)'s, and the linear system in the \(s\)'s now has rank \(r+1\), leaving at most \(p^{r-1}\) solutions each. This proves the bound. The remaining job is to cover each target by a suitable affine hyperplane of last-coordinate values after choosing the first-coordinate \(t\)-tuple; no such uniform covering choice of the offsets was established.
