# Erdős #1192: obstruction to critical recursive constructions

Internal research note. This excludes a construction class, not an arbitrary basis. No priority claim.

Let \(r\ge2\), let \(G\) be a finite abelian group, and let \(\mu\) be a probability measure. For \(\chi\in\widehat G\) write \(\widehat\mu(\chi)=\sum_x\mu(x)\overline{\chi(x)}\). Put
\[
\mathcal E_r(\mu)=|G|\sum_x|\mu^{*r}(x)|^2
=\sum_{\chi\in\widehat G}|\widehat\mu(\chi)|^{2r}.
\]
For a uniform measure on \(N\) points inside a group of order \(N^r\), this equals the number of ordered equalities of two \(r\)-sums divided by \(N^r\).

## Shell lemma

Suppose \(G\) has a chain of quotients \(G_t\) of sizes \(N_t^r\), \(1=N_0<N_1<\cdots<N_T\), each earlier quotient factoring through the later ones. Suppose the projected measure is uniform on \(N_t\) points at each level. Then
\[
\mathcal E_r(\mu)\ \ge\ 1+\sum_{t=1}^T
\frac{(1-(N_{t-1}/N_t)^{r-1})^r}{(1-(N_{t-1}/N_t)^r)^{r-1}}.
\]
In particular if the ratios are at least two this is at least \(1+2^{-r}T\).

Indeed the dual groups are nested, and Parseval gives
\(\sum_{\chi\in\widehat G_t}|\widehat\mu(\chi)|^2=N_t^{r-1}\).
Subtract the preceding equality and apply Hölder to the resulting shell of \(N_t^r-N_{t-1}^r\) frequencies. The shells are disjoint. This proves the assertion.

The uniformity may even be relaxed: if every projected support has size at most \(C N_t\), and \(N_t/N_{t-1}\ge2\), then \(\mathcal E_r(\mu)\gg_r T/C^r\). In fact set \(a_t=(\sum_{\chi\in\widehat G_t\setminus\widehat G_{t-1}}|\widehat\mu(\chi)|^{2r})^{1/r}\) with \(a_0=1\). By Parseval and Cauchy followed by shellwise Hölder,
\[
1/C\le N_t^{1-r}\sum_{\chi\in\widehat G_t}|\widehat\mu(\chi)|^2
\le\sum_{j=0}^t2^{-(r-1)(t-j)}a_j.
\]
Summing over \(t\) and applying Hölder to \(\sum a_j\) proves it. More generally, if \(C_t\) varies, convolution by the summable geometric kernel is bounded on \(\ell^r\), yielding \(\mathcal E_r(\mu)\gg_r\sum_t C_t^{-r}\).

Thus even variable branching, nonlinear offsets and selective killing of old collisions cannot rescue a deeply nested critical filtration. For example, a Vandermonde construction in \(\prod_j\mathbb F_{p_j}^r\) with one symbol \(x_j\in\mathbb F_{p_j}\) per stage and output \(x_j(1,s,\ldots,s^{r-1})\) with slope \(s\) and additional offset depending on the past has this obstruction, even though disjoint slope pools for \(r\) families guarantee mixed coverage. With distinct primes, CRT identifies the ambient group with \((\mathbb Z/N_T)^r\); it does not remove the shell bound.

## A caution on latent tags

If \(B_i=\{(s,L_i(s)):s\in S_i\}\subset U\times V\), with \(|S_i|=m\), suppose the aggregate \(\sum_iL_i(s_i)\) is determined by \(\sum_i s_i\). Then the mixed sumset has at most \(|U|\) elements. For \(E_r(B_i)\) counting unnormalized pure equalities,
\[
\left(\prod_{i=1}^r E_r(B_i)\right)^{1/r}\ge m^{2r}/|U|.
\]
Indeed Cauchy gives this as a lower bound on mixed collision count; Parseval and Hölder upper-bound that count by the geometric mean displayed. In particular if \(|U|=m^r/M\), some pure graph has at least \(M m^r\) collisions. This lemma alone does not rule out coupling the tags to later coordinates.

A stronger variant applies to independent shifts. Assume \(\sum_{j\ne i} S_j\) contains at least \(\alpha |U|\) points. For any fixed character \(\chi\) on \(V\), let \(g\) be the uniform probability on \(S_i\) multiplied by the phase \(\chi(L_i(s))\), and let \(h\) be the uniform probability on the complementary sumset multiplied by its aggregate phase. The latter is well-defined by fixing any one \(s_i\) and using the hypothesis. All terms in \(g*h\) at a fixed sum have the same phase, so \(\|g*h\|_1=1\). Parseval and Cauchy give
\[
1\le\sum_{\psi\in\widehat U}|\widehat g(\psi)|^2|\widehat h(\psi)|^2
\le \alpha^{-1}\max_{\psi\in\widehat U}|\widehat g(\psi)|^2.
\]
Thus if the \(i\)-th word is \((s,L_i(s)+X_i)\) with \(s\) uniform in \(S_i\) and \(X_i\) independent in \(V\), then its normalized energy is at least \(\alpha^r\mathcal E_r(\mathcal L(X_i))\), by summing over \(\chi\) the contribution from this maximizing \(\psi\). Independent latent shifts with dense complementary sums do not hide a critical filtration of \(X_i\).

The surviving design space requires substantial entropy surplus at most quotient scales and a nontrivial mechanism turning that surplus into full mixed coverage without accumulating pure energy. There is no implication that such designs are impossible.
