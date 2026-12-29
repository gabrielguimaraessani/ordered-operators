# What can a set of sampled solutions identify?

## Question and model

This is a synthetic inverse problem. We observe functions from one homogeneous differential equation on a common scalar grid. A channel is a distinct solution. Independent neurons in an arbitrary network need not be such channels. The objective is recovery of the **expanded coefficients** before any attempt to split them into factors.

Let $D=d/dx$ and use the written order

$$
L=(p_1D-\lambda_1)\cdots(p_mD-\lambda_m)=\sum_{k=0}^m A_k(x)D^k.
$$

The rightmost factor acts first. Each $p_i=(x-\mu_i)^2+s_i^2$ is monic with $s_i>0$. All centers are distinct and all constants $\lambda_i$ are real and nonzero. If a factor $pD-\lambda$ is added on the left, its update is

$$
\widetilde A_k = p(A_k'+A_{k-1})-\lambda A_k
$$

with missing coefficients set to zero. Induction gives $A_0=(-1)^m\prod_i\lambda_i$ and $\deg A_k\le m+k$ for $k\ge1$. There are $1+3m(m+1)/2$ scalar coefficients in this linear envelope before fixing scale.

### A uniqueness statement at the level of functions

A full fundamental family has $m$ linearly independent solutions. At every regular real point the Wronskian matrix of derivatives of orders $0,\ldots,m-1$ is invertible by uniqueness for the initial-value problem. The matrix with one additional column of $m$th derivatives has a one-dimensional kernel, spanned by the coefficient vector at that point. Consequently any second annihilator of order at most $m$ on the entire family must be pointwise proportional to $L$. Both zeroth coefficients are constants and the true one is nonzero, so the proportionality is a single constant. If the alternative zeroth coefficient vanishes, it must be the zero operator. The convention $[x^{2m}]A_m=1$ fixes scale. This argument uses entire functions on an interval. It does not prove uniqueness on the finite grid or uniqueness of a factorization.

### A linear constraint from the highest powers

The highest possible power of each differentiated term comes only from the leading parts of all factors. It therefore matches the corresponding term in $(x^2D)^m$. Writing $a_{m,k}=[x^{m+k}]A_k$, the update gives $a_{m+1,k}=(m+k)a_{m,k}+a_{m,k-1}$ with $a_{1,1}=1$. Substitution yields the unsigned Lah numbers

$$
a_{m,k}=\frac{m!}{k!}\binom{m-1}{k-1},\qquad k=1,\ldots,m.
$$

In the constrained fit these $m$ entries share a single unknown multiplier. This removes $m-1$ free coefficients without knowing centers, scales, constants or factor order. The unconstrained fit serves as the baseline.

## Method

Choose $N=257$ Gauss–Legendre abscissae on $[-1,1]$. For a trial order $m$ and $j=0,\ldots,55$, use normalized symmetric Jacobi tests

$$
\phi_j(x)=\frac{j!}{2^m(j+m)!}(1-x^2)^m P_j^{(m,m)}(x).
$$

The first $m-1$ derivatives and the function vanish at both endpoints. Repeated integration by parts makes the constraint linear in unknown coefficients. For a response $y_a$ its row indexed by $(j,a)$ has columns

$$
H_{(j,a),(k,\ell)}
=(-1)^k\int_{-1}^1 y_a(x) D^k [x^\ell\phi_j(x)]\,dx,
$$

where $(k,\ell)=(0,0)$ or $1\le k\le m$ and $0\le\ell\le m+k$. The fit uses no observed derivatives. The analytic test derivatives follow directly by differentiating Rodrigues' formula,

$$
\phi_j^{(r)}(x)=
\frac{(-1)^r(j+r)!}{2^{m-r}(j+m)!}
(1-x^2)^{m-r}P_{j+r}^{(m-r,m-r)}(x).
$$

The script checks the integration-by-parts implementation on four monomials for each trial order. For the constrained fit use $HT$ where $T$ implements the Lah identities. Normalize each column of the resulting matrix to unit norm, take the right singular vector of smallest singular value, undo column normalization, restore the full coefficient vector and set the leading coefficient to one. Dividing by a small estimated leading coefficient can magnify errors.

With exact moments for **all** test indices, these equations would be sufficient for the differential identity as well as necessary. The Jacobi polynomials span the polynomials, which approximate continuous functions uniformly on this interval. Orthogonality of the continuous equation residual to every polynomial under the positive interior weight $(1-x^2)^m$ forces it to vanish. A finite number of quadrature moments cannot certify the infinite condition.

## Design and diagnostics

For each order 2, 3 and 4 the script draws 20 products. Centers start on an equally spaced grid from −0.58 to 0.58, receive independent uniform perturbations of radius 0.095, and are randomly permuted. Scales are uniform on [0.16, 0.36]. The ratio $|\lambda_i|/s_i$ is uniform on [0.4, 1.35] with independent random signs. The triangular system

$$
u_i'=(\lambda_i u_i+u_{i-1})/p_i,\quad u_0=0,\quad y=u_m
$$

is integrated for $m$ initial state vectors forming the identity at zero. The mapping of initial states to response functions is injective because applying the successive right factors to $y$ recovers every state. A random orthogonal mixing and separate rescaling of the outputs to unit grid RMS preserve independence. We compare the first mixed channel alone with all $m$ channels. Numerical integration uses binary64 DOP853, relative tolerance $3\times10^{-14}$, absolute tolerance $3\times10^{-15}$ and maximum step 0.022. Zero added noise still includes integration, quadrature and floating-point errors.

The same Gaussian error array is scaled by 0, $10^{-8}$, $10^{-5}$ or $10^{-3}$ and paired across the two methods and channel counts. There are 480 fits per method on 60 products. Repeated settings on the same product are dependent. Seed 95107 fixes the design. These tests provide no population-level guarantee.

- **Known order.** The reported relative coefficient error is the Euclidean distance from the true expanded vector divided by its norm after both are made monic. The column `leading` restricts this metric to $A_m$. No factor parameters are used by the linear estimator.
- **Blind order.** Independently test orders 1 through 4 in ascending order. Choose the first with $\sigma_{\min}/\sigma_{\max}<10^{-9}$ and $\sigma_{\text{second smallest}}/\sigma_{\min}>100$. Zero means abstention. This deliberately conservative numerical diagnostic is not a test of exact order. A successful fixed-order fit need not be accepted by it.
- **Held-out residual.** At 79 fresh interior locations and 42 fresh exterior locations with $1.04<|x|<1.35$, evaluate $\|\sum_k A_k y^{(k)}\|_F/(\sum_k\|A_k y^{(k)}\|_F^2)^{1/2}$. Only for scoring, the clean derivative jets are obtained by differentiating the triangular equations on the numerical states. For every product the true coefficients give relative residual below $10^{-10}$. The column `outside_all` tests the fitted operator on the entire fundamental family, including unseen channels for single-channel fits. This quantity measures differential-equation fit, not forecast error from integrating the recovered equation.

## Results

Median relative error of expanded coefficients at the **supplied** order, 20 products per row. Counts refer to errors strictly below 1%.

| Order | Channels | Noise RMS | Baseline median | Constrained median | Counts baseline / constrained |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 3.04e−10 | 1.41e−10 | 20 / 20 |
| 3 | 1 | 0 | 1.65e−6 | 2.52e−7 | 20 / 20 |
| 4 | 1 | 0 | 1.61 | 0.0107 | 4 / 10 |
| 4 | 4 | 0 | 6.39e−8 | 4.64e−8 | 20 / 20 |
| 4 | 4 | 1e−8 | 0.000433 | 0.000170 | 20 / 20 |
| 2 | 2 | 1e−5 | 0.000266 | 0.000147 | 20 / 20 |
| 3 | 3 | 1e−5 | 0.0174 | 0.00631 | 6 / 14 |
| 4 | 4 | 1e−5 | 1.35 | 1.13 | 0 / 0 |

With full channels and no added noise both blind-order rules succeeded on all 60 products. At order four with one channel and no added noise, the unconstrained rule abstained in 19 cases and selected a wrong order once. The constrained rule succeeded once, abstained 18 times and selected a wrong order once. With four channels at noise $10^{-8}$ both blind rules abstained in every fourth-order case, despite accurate fixed-order fits. At noise $10^{-5}$ or greater both rules abstained for every order. The added constraints improve many medians, but cannot make an ill-conditioned inverse problem reliable by themselves.

A small test residual does not imply stable recovery of individual coefficients. At order four with a single channel and no added noise, the baseline median exterior residual was $1.36\times10^{-5}$ even though its median coefficient error exceeded 100%.

## Reproduction

Run `python weak_probe.py` with NumPy and SciPy installed. The baseline files are [individual fits](results/probe.csv), [summary](results/probe_summary.csv) and [coefficient arrays](results/probe_coefficients.csv). The constrained files are [individual fits](results/probe_lah.csv), [summary](results/probe_lah_summary.csv) and [coefficient arrays](results/probe_lah_coefficients.csv). In the array files the field `factors` lists $[c,b,1,\lambda]$ for $p(x)=c+bx+x^2$ in written order. `truth` and `estimate` are lists indexed by derivative order, each containing powers of x in ascending order. The script reuses the random design across methods and checks both the test moments and the highest-power identities before fitting.
