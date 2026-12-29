# Exact Taylor data for a single observed solution

This note concerns exact derivatives at **one regular point**. The derivative through order $J$ means the $J+1$ numbers $y(x_0),y'(x_0),\ldots,y^{(J)}(x_0)$. Taylor coefficients divided by factorials convey the same information. The counts are unrelated to a grid of $J+1$ ordinary function samples.

## 1. A sharp generic count for the linear inverse

Keep the hypotheses of Theorem 4 in [THEORY.md](THEORY.md). Thus $y$ is a generic solution of an order-$m$ word $L$, with distinct positive monic quadratic fields and real nonzero scalar labels. In particular its smallest rational-coefficient annihilator has order $m$, and $L[1]$ is a nonzero constant. Suppose the trial order $m\ge1$ is given.

Consider the vector space of trial operators

$$
H=\sum_{j=0}^m H_j(x)D^j,\quad H_0\text{ constant},\quad \deg H_j\le m+j \ (1\le j\le m).
$$

The full envelope has dimension $N_{\rm free}=1+3m(m+1)/2$. The constrained envelope imposes a common multiplier for the $m$ highest allowed coefficients,

$$
[x^{m+j}]H_j=\eta\,\frac{m!}{j!}\binom{m-1}{j-1},\qquad 1\le j\le m.
$$

These are the unsigned Lah coefficients. To verify the constraint for $L$, the highest degree comes only from using the leading $x^2D$ part of each factor. In the expansion of $(x^2 D)^m$ the top coefficients obey $a_{m+1,j}=(m+j)a_{m,j}+a_{m,j-1}$ with $a_{1,1}=1$ and missing entries zero. The displayed formula obeys precisely this recursion. Tying the entries costs $m-1$ linear dimensions. Both envelopes contain the original word and allow overall scaling.

**Theorem 1.** For each such fixed $y$, at every regular point outside a discrete exceptional set, a Taylor jet through the following order suffices to recover $L$ up to overall scale by the indicated linear system.

| Linear search | Highest needed derivative of y |
|---|---:|
| Full polynomial envelope | $3m(m+1)/2 + m - 1$ |
| Tied leading coefficients | $3m(m+1)/2$ |

These numbers are minimal for the consecutive Taylor residual equations in the stated linear spaces. The result does not assert minimality for a nonlinear search restricted to completely factored operators.

**Proof.** In either envelope of dimension $N$, the map $H\mapsto H[y]$ has kernel precisely the line spanned by $L$. By Theorem 4 every annihilator of order at most $m$ is zero or a rational left multiple of $L$. Since $H_0$ is constant and $L[1]$ is a nonzero constant, that multiple is constant. Thus the analytic residual space has dimension $d=N-1$.

Choose a basis of $d$ residual functions. Their Wronskian is not identically zero. For a direct proof, at any regular point make constant invertible column operations to obtain distinct initial Taylor orders $\nu_1<\cdots<\nu_d$. Such elimination is possible since a nonzero analytic germ has a finite first nonzero term. In the Wronskian the coefficient at order $\sum_i\nu_i-d(d-1)/2$ is the product of the nonzero leading coefficients times the Vandermonde determinant of the $\nu_i$. Indeed differentiating the leading powers gives monic falling factorial polynomials of consecutive degrees in the $\nu_i$. The coefficient is nonzero. This proves the Wronskian claim and also works for complex-valued functions.

The Wronskian is analytic, so it vanishes only on a discrete set in the regular interval. Elsewhere the equations

$$
D^\ell(H[y])(x_0)=0,\qquad 0\le\ell<d,
$$

kill the entire residual and hence recover the annihilator line. By the product rule they use the derivatives of $y$ through $J=m+d-1$. A shorter consecutive residual list has fewer than $d$ linear equations on $N$ unknowns and cannot yield a single line. Substituting $N=N_{\rm free}$ or $N=N_{\rm free}-m+1$ proves the table.

**Operational check.** At a fixed chosen point, compute the exact rank of the residual matrix. A nullspace of dimension one certifies recovery at the asserted model order when membership is known. If its dimension is larger, higher derivatives can be added. An exceptional basepoint is not evidence of a shorter true word. Conversely a one-dimensional nullspace for an arbitrary finite table does not establish that the underlying function satisfies the proposed equation.

## 2. A finite guarantee at an arbitrary regular point

The next bound allows exceptional points and does not require a generic state to control the vanishing of a trial residual.

**Theorem 2.** Let $L=\sum_{j=0}^m A_j D^j$ have polynomial coefficients with $\deg A_j\le m+j$ and $\deg A_m=2m$. Let $x_0$ be regular, so $P(x_0)\ne0$ for $P=A_m$. If $L[y]=0$ and $H$ is any trial operator with $\deg H_j\le m+j$, then either $H[y]$ vanishes identically as a germ or its order of vanishing at $x_0$ is at most

$$
B=m^3+2m^2+m-1.
$$

Consequently the exact jet of $y$ through order $J_{\rm safe}=B+m=m^3+2m^2+2m-1$ distinguishes all true annihilators in either envelope from false ones. Under the assumptions of Theorem 1 this identifies the unique word at any regular basepoint after normalization and algebraic factor recovery.

**Proof.** Let $v=(y,y',\ldots,y^{(m-1)})^T$ and use the polynomial companion system $P v'=C v$, where $C$ has $P$ on its superdiagonal and last row $(-A_0,\ldots,-A_{m-1})$. Put $g=P H[y]$. Its order of vanishing is the same as that of $H[y]$. The original differential equation gives

$$
g=R_0 v,\qquad (R_0)_j=P H_j-H_m A_j,\quad 0\le j<m.
$$

Define polynomial rows by

$$
R_{k+1}=P R_k'-kP'R_k+R_k C.
$$

Differentiation yields $P^k g^{(k)}=R_k v$. Induction on the companion matrix entries gives

$$
\deg (R_k)_j\le 3m+j+(2m-1)k.
\tag{1}
$$

Indeed the derivative and $P'$ terms increase degree by at most $2m-1$. In column $j\ge1$ the superdiagonal term is $P(R_k)_{j-1}$, which also obeys (1). The last-row term has degree bounded by $3m+(m-1)+(2m-1)k +m+j$, equal to the desired next bound.

Let $r$ be the dimension of the analytic germs $P H[\widetilde y]$ as $\widetilde y$ ranges over all local solutions of $L$. If $g$ is nonzero, $1\le r\le m$. Choose a fundamental solution matrix $\Phi$ of the companion system with $v$ as its first column and with the first $r$ scalar residuals a basis of this residual space. Choose its remaining columns in the residual kernel. This is ordinary basis extension in the $m$-dimensional solution space. The matrix $\Phi$ and its inverse are analytic at $x_0$.

Stack the rows $R_0,\ldots,R_{r-1}$ into an $r$-by-$m$ polynomial matrix $E$. Then $E\Phi$ has only its first $r$ columns nonzero, and their determinant is the Wronskian of the residual basis times the unit $P^{r(r-1)/2}$. It is not identically zero by the analytic Wronskian argument in Theorem 1. Right multiplication by $\Phi$ preserves the minimum vanishing order of the nonzero $r$-by-$r$ minors. Indeed the determinant expansion for products expresses each new minor as an analytic linear combination of the old minors, and multiplication by $\Phi^{-1}$ gives the reverse inequality.

Thus the vanishing order of that Wronskian is at most the degree of a nonzero polynomial minor of $E$. By (1) every such degree is bounded by

$$
\sum_{k=0}^{r-1}(3m+(2m-1)k)+\sum_{j=m-r}^{m-1}j
\ \le\ m^3+2m^2.
$$

The last inequality follows by extending both sums to $m$ terms. If $g$ has order $\nu$, its Wronskian column has entries of order at least $\nu-(r-1)$. Expansion along the column therefore gives $\nu\le m^3+2m^2+r-1\le B$. This proves the dichotomy. Vanishing of the derivatives of $H[y]$ through order $B$ can be tested from the derivatives of $y$ through $B+m$, proving the jet statement.

## 3. Counts and limits

| Order m | Generic, tied | Generic, free | Safe at any regular point |
|---:|---:|---:|---:|
| 1 | 3 | 3 | 4 |
| 2 | 9 | 10 | 19 |
| 3 | 18 | 20 | 50 |
| 4 | 30 | 33 | 103 |
| 5 | 45 | 49 | 184 |

The last column is an upper bound, without a claim of sharpness. All numbers denote highest derivatives, starting with function value at order zero. For example the generic tied order-four calculation uses 31 Taylor coefficients. All rank and zero tests in this note are exact. Differentiating noisy samples, choosing a truncation tolerance and inferring order outside a prescribed model class need separate analyses.

## 4. Blind order search and the additional derivative

The known-order budget in Section 1 is dangerous for a blind search. Fitting $N_h-1$ homogeneous equations at a trial order $h$ always leaves a nonzero coefficient vector in a space of dimension $N_h$, even at an incorrect order. One additional equation resolves this issue generically.

**Corollary 3.** Under the hypotheses of Theorem 1, test $h=1,2,\ldots$ in the tied envelope using $N_h=2+3h(h+1)/2-h$ residual equations of consecutive orders starting at zero. At a generic basepoint the first rank drop from full column rank occurs at $h=m$. The needed derivative order of $y$ at termination is

$$
J_{\rm blind}=\frac{3m(m+1)}2+1.
$$

**Proof.** For $h<m$ the map $H\mapsto H[y]$ is injective on the trial envelope by the minimum rational-coefficient order. Its $N_h$ basis residuals are analytic and independent. Their Wronskian is nonzero outside a discrete set, proving full column rank there. At $h=m$ the first $N_m-1$ residual equations already have rank $N_m-1$ at a generic basepoint by Theorem 1, and the true coefficient vector also satisfies the added equation. Excluding the finite union of discrete exceptional sets proves the claim. The last residual derivative has order $N_m-1$, so the highest observed derivative is $m+N_m-1$ as stated.

This is a generic identification procedure under the exact model hypothesis. At an arbitrary fixed basepoint, a spurious candidate for a lower order can accidentally satisfy a finite residual prefix. Additional residual checks are useful. Theorem 2 provides a longer sufficient bound if an upper bound on the true order and the relevant degree limits are available.

## 5. Exact experiment at a fixed point

Run the script [jet_test.py](jet_test.py) with Python and SymPy. It uses the independent factorization routine in [exact_chain.py](exact_chain.py). The results are in [results/jets.csv](results/jets.csv). There is one observed scalar and the basepoint is always zero.

**Generator.** Seed 702913 determines eight words at each length 2 through 5. Each center is selected without replacement from the integers between $-4$ and $4$. Widths are positive integers from 1 through 4. Scalar labels and main-panel initial states are nonzero integers of absolute value at most 4. For $p_i=(x-c_i)^2+s_i^2$ let $u_{i,k}=u_i^{(k)}(0)$, $u_{0,k}=0$ and $u_{i,-1}=0$. Exact rational state derivatives follow from differentiating the triangular system,

$$
(c_i^2+s_i^2)u_{i,k+1}
=(\lambda_i+2c_i k)u_{i,k}+u_{i-1,k}-k(k-1)u_{i,k-1}.
$$

Only $y^{(k)}(0)=u_{m,k}$ is passed to the inverse. Each generator produces the same total derivative list length. Each trial receives only its prescribed prefix, with a common search ceiling of five. The estimator does not read the word, its length or the initial state.

**Inverse.** Build the residual matrices directly from

$$
D^\ell [x^j D^i y](0)=
\begin{cases}
\dfrac{\ell!}{(\ell-j)!}y^{(i+\ell-j)}(0),& \ell\ge j,\\
0,&\ell<j.
\end{cases}
$$

The $m$ highest-degree columns at trial order $m$ are tied as in Section 1. Each row is multiplied by a nonzero rational number to clear denominators and remove common integer content. At trial $h$ the first $N_h-1$ rows fit a candidate line. If that nullspace has dimension other than one, the implementation abstains. If the extra row is nonzero on this line, the entire $N_h$-column matrix has full rank and the order is excluded. Otherwise normalize the tied leading entry to one and require the integer coefficient and integer factor class of this experiment. Recover the word by exact indicial factorization and recompose. The output is accepted only on coefficient agreement. The next eight derivative identities use no data included in either fitting or deciding the candidate order.

| True order | Main cases | Highest derivative for fit | Order check | Highest held-out derivative | Exact words |
|---:|---:|---:|---:|---:|---:|
| 2 | 8 | 9 | 10 | 18 | 8 |
| 3 | 8 | 18 | 19 | 27 | 8 |
| 4 | 8 | 30 | 31 | 39 | 8 |
| 5 | 8 | 45 | 46 | 54 | 8 |

All 80 lower-order trials in the main panel were excluded by exact full rank. All 32 generating words were recovered in their original order and all 256 held-out residuals were zero. The experiment uses exact rational derivatives and a narrow family of checkable integer factorizations. It does not test the numerical differentiation of sampled values.

**Degenerate observations.** In a second panel, take the first word at each order and set the first triangular state to zero initially. It remains identically zero. All four such trials recovered the suffix of length $m-1$, with 32 additional held-out zero residuals. In four further trials set the entire initial state to zero. All four observations were identically zero and the solver abstained at the first trial by rank deficiency. These controls illustrate the gap between the length of the history and what is identifiable from one output.
