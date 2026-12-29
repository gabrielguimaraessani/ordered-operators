# Recovering repeated fields and testing the rational neural profiles

The word convention and general algebra are in [THEORY.md](THEORY.md). This supplement specializes the result for real positive quadratic fields, then changes the scalar field explicitly to analyze the frozen neural examples. Derivative products and recurrences on an equally spaced grid are different objects here.

## 1. Exact inverses for positive quadratics

Let $T_j=p_jD-\lambda_j$, $p_j=(x-a_j)^2+b_j^2$, $b_j>0$, $\lambda_j\in\mathbb R$, and $L=T_1\cdots T_m=\sum A_kD^k$. Index one means the leftmost factor. An overall scalar is removed by making $A_m$ monic. The product rule yields
$$
A_m=\prod_j p_j,\qquad \frac{A_{m-1}}{A_m}
=\sum_{j=1}^m\frac{(j-1)p'_j-\lambda_j}{p_j}.
$$
For distinct quadratics, if $\alpha_j=a_j+\mathrm i b_j$, the residue of the ratio at $\alpha_j$ is $j-1+\mathrm i\lambda_j/(2b_j)$. Its real part gives the position, and its imaginary part gives the shift. This avoids a search through all permutations. Real positive quadratics allow the following stronger statement.

**Proposition I.** With repetitions permitted, for **every** choice of the real scalar shifts, including zero, the exact normalized operator determines the word up to permutations within contiguous runs of an identical field.

**Proof.** Factor the leading polynomial over the reals. Each positive monic quadratic is irreducible. For one such field $q=(x-a)^2+b^2$ of multiplicity $d$, put $\alpha=a+\mathrm i b$, $v=m-d$ and $t=x-\alpha$. Define the indicial polynomial as the coefficient of $t^{z-v}$ in the formal action on $t^z$,
$$
I_\alpha(z)=\sum_{k=v}^m ([t^{k-v}] A_k(\alpha+t))\,(z)_{\underline{k}},
\quad (z)_{\underline{k}}=\prod_{h=0}^{k-1}(z-h).
$$
Each non-$q$ factor lowers the formal exponent by one and contributes its nonzero value $p_j(\alpha)$ times the current exponent. Each $q$ factor preserves the formal exponent, contributing $2\mathrm i b$ times that exponent minus $\lambda_j$. Terms of higher order cannot affect the coefficient sought. Reading the product from the right gives
$$
I_\alpha(z)=\left(\prod_{p_j\ne q}p_j(\alpha)\right)
(z)_{\underline v}\prod_{p_j=q}\big[2\mathrm i b(z-N_j)-\lambda_j\big],
\qquad N_j=\#\{\ell>j:p_\ell\ne q\}.
$$
After removing the falling factorial exactly once, each surviving root $z$ gives the integer $N_j=\Re z$ and the shift $\lambda_j=-2b\,\Im z$. Sort the roots by increasing real part. For the occurrence with zero-based rank $h$ from the right, there are $N_j$ other fields and $h$ copies of $q$ to its right. Its position is $m-N_j-h$. Ties occur exactly within a single contiguous run of $q$. There the factors commute as polynomials in $qD$, so any ordering gives the same product. Repeating the process for each field proves the claim. For a proposed arbitrary operator, verify positions and full recomposition.

Within a run of length $\ell$ with shift multiplicities $n_s$, the number of distinct lists is $\ell!/\prod_s n_s!$. Multiply over the runs. The experiment exact_chain.py tests exact integer center, width and shift data and uses Gaussian rational roots. In 252 cases of orders 2–10, 12, 16 and 20, all canonical words recomposed correctly, 138 were unique and 114 had commuting alternatives. This specialized implementation does not solve general inexact polynomial factorization.

The shifted multiplication principle for indicial polynomials has established antecedents. See §5 of [Abramov and Ryabenko, 2025](https://journals.rcsi.science/0132-3474/article/download/287079/264547). The direct position formula here exploits the real shifts and nonreal roots of this family.

## 2. Real shifts cannot annihilate a rational profile with a nonreal pole

Let $f$ have a pole of order $h>0$ at $\alpha\notin\mathbb R$. For a nonzero real polynomial $p$ of degree at most two and real $\lambda$, if $p(\alpha)\ne0$, then $(pD-\lambda)f$ has a pole of order $h+1$ there. If $p(\alpha)=0$, $p$ is a real multiple of $(x-\alpha)(x-\bar\alpha)$. Its derivative at $\alpha$ is nonzero purely imaginary. The original leading Laurent coefficient is multiplied by $-hp'(\alpha)-\lambda\ne0$. In either case the pole survives. By induction, **no finite product of the given real first-order factors** annihilates such a profile.

This obstruction concerns first-order factors with real constant shifts. Complex shifts in conjugate pairs give real second-order operators, to which the obstruction does not apply.

## 3. Complete shortest products for the common rational family

Write
$$
q=x^2+4,\quad H=qD,\quad S_d=\{P/q^d:\deg P<2d\},\quad d\ge2 .
$$
We work over the complex span, equivalently testing the real basis. Allow real nonzero fields of degree at most two, normalized up to constant multiples, and **complex constant shifts**. A whole bank is annihilated when every member is annihilated.

**Proposition II.** Every shortest product in this class annihilating $S_d$ has order $2d+1$ and, up to constant scale, has the form
$$
(s(x)D)\prod_{k=1}^{d}\big(H^2+16k^2\big),
$$
where $s$ is any nonzero real polynomial of degree at most two. The $2d$ right factors $H\pm4\mathrm i k$ may be permuted freely. For the span obtained by subtracting each profile's angular mean, the shortest order is $2d$.

**Proof.** Put $w=(x-2\mathrm i)/(x+2\mathrm i)$. Then $H w=4\mathrm i w$ and $V_d=S_d+\mathbb C=\mathrm{span}\{w^k:|k|\le d\}$. To see this, put the displayed powers over denominator $q^d$ and use their distinct eigenvalues and the dimension $2d+1$. Each $w^k-1$ belongs to $S_d$ by its limit at infinity. This proves existence of the displayed annihilator because the right part kills all nonconstant modes and the left derivative kills constants.

At each of the two roots of $q$ the family $S_d$ contains functions of all leading Laurent orders $-d,\ldots,d-1$, by taking numerators $(x-\alpha)^j$ with $0\le j<2d$. Each is necessarily a root of the local indicial polynomial. Indeed the leading Laurent term is the only possible contribution to the lowest formal output order. In the preceding formula, valid also with complex shifts and real fields of degree below two, only occurrences of $q$ can contribute negative roots. The two indicial roots for a single such occurrence at the two poles sum to $2N_j\ge0$. Hence at least $2d$ occurrences of $q$ are needed. If all factors are of this form the operator is a polynomial in $H$. Acting on $w^k-1$ for $0<|k|\le d$ forces roots at both zero and every $4\mathrm i k$. This requires degree at least $2d+1$ and determines the polynomial at equality.

It remains to consider exactly $2d$ copies of $q$ and one different field $s$ in a minimal product. Each copy of $q$ must supply a negative root at one of the poles. If $s$ is rightmost, every $N_j=1$ at the copies of $q$, so the companion root is at least 3. The only universal root is zero. The required exponent 1 is missing since $d\ge2$. Thus a copy of $q$ is rightmost and has $N_j=0$. Its shift is one of the nonzero $4\mathrm i k$ above. It kills the corresponding $w^k$. Since the product kills $w^k-1$, it also kills 1 and hence all $V_d$. Two operators of order $2d+1$ with the same leading coefficient killing this many independent functions are equal by the ordinary order bound applied to their difference. Compare with the displayed product using the same $s$.

If $s$ occurs at position $j$, set $\Sigma$ equal to the sum of all shifts on $q$. Equality of the next-to-leading ratios gives
$$
(j-1)(q s'-s q')-\lambda_s q-\Sigma s=0 .
$$
Evaluating at the two roots of $q$, where $s$ is nonzero, gives $j=1$ and $\Sigma=0$ since the slopes are opposite. Then $\lambda_s=0$. Now all $N_j=0$ at the copies of $q$, so the negative-root requirements fix the $2d$ shifts to be precisely the listed pairs. This proves the classification.

The angular mean is the coefficient of $w^0$ on the unit circle. Its removal projects $S_d$ bijectively onto the $2d$-dimensional span of the nonconstant modes since $S_d$ contains no nonzero constants. The right-hand product alone kills this span. The dimension gives the matching lower bound among all ordinary differential operators. Outside the specified factor class an operator of order $2d$ already annihilates the uncentered $S_d$, namely $f\mapsto D^{2d}(q^d f)$. Thus the minimal-order claim for uncentered functions depends on the allowed expressions.

## 4. What was actually verified on the frozen models

Each file contains a rational student distilled from a tanh teacher on Digits. Its coordinate was $t=x/2$ and its scalar functions were trained in the basis $t^j/(1+t^2)^4$ for $0\le j<8$. The corresponding numerators in $x$ are obtained by multiplying coefficient $j$ by $2^{8-j}$. The script neural.py converts every FP32 coefficient exactly to a binary rational, then clears the denominators per vector. This interprets stored coefficients as exact numbers and does not model floating-point evaluation roundoff.

For each of the 20 models, the first eight numerator vectors already have rank eight. Each bank therefore spans $S_4$. All 1,472 individual profiles have nonzero angular mean and nine independent cyclic vectors $f,Hf,\ldots,H^8f$. Thus the least polynomial in the **fixed** operator $H$ has degree nine on each profile and degree eight after centering. The same is true for shortest products on each **full bank** in the wider class of Proposition II. An individual profile's minimum length across all mixed fields is a different question. The checks additionally verify the basis identities for $d=1,\ldots,8$. No latency or memory gain follows from these operator orders.
