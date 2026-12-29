# How many ordinary scalar samples identify an ordered product?

Exploratory mathematical note, 27 December 2026. The proof in Sections 1–5 is analytic and independent of the computer-assisted example in Section 6. Claims of priority would require a separate literature review.

## 1. Statements and quantifiers

Set $D=d/dx$. Let $\Theta_m$ consist of the ordered real parameters
$$
p_i=x^2+b_i x+c_i,\quad c_i>b_i^2/4,\quad
T_i=p_iD-\lambda_i,\qquad
\theta=((c_i,b_i,\lambda_i)_{i=1}^m,(u_i(0))_{i=1}^m).
$$
All $4m$ coordinates are free within the displayed open conditions. No compact bounds are imposed. We include coincident fields and zero shifts in this parameter space. Define
$$
u_0=0,\qquad p_i u_i'=\lambda_i u_i+u_{i-1},\quad y_\theta=u_m,\quad
L_\theta=T_1\cdots T_m .
$$
Thus $L_\theta y_\theta=0$. The rightmost factor acts first. The scalar response is real analytic jointly in $x$ and $\theta$ on the real domain by analytic dependence for linear ODEs. This also follows from the uniformly converging iterated integral series on compact paths in small complex neighborhoods where the denominators do not vanish. For distinct finite real nodes $X=(x_1,\ldots,x_n)$ write $E_X(\theta)=(y_\theta(x_j))_j$. All almost-everywhere statements use Lebesgue measure. In particular no fixed finite precision or stable reconstruction is implicit.

**Theorem S.** Write $r=4m$.

1. For **every** fixed design of $r$ distinct nodes, the evaluation Jacobian is nonsingular at almost every parameter. These $r$ values suffice locally. With fewer nodes a generic fiber has positive local dimension.
2. For $m\ge2$ and **every** fixed design of $r$ distinct nodes there is a nonempty open set of data with at least $m!$ different scalar functions from $\Theta_m$ interpolating each datum. All these realizations may be taken with pairwise distinct fields within each word, nonzero shifts, locally nonsingular evaluation maps and unique shortest words. The statement is a lower bound for the number of solutions on some open data sets.
3. For **each fixed target function** and almost every design of $r+1$ nodes in any open real interval, no different response of order at most $m$ matches that target. For almost every target parameter this also identifies its ordered parameters. Moreover, one may prescribe **any** first $r$ distinct nodes, then for almost every target parameter, almost every single additional node distinguishes the target from every alternative of order at most $m$.
4. A stronger quantifier costs more in our proof. Almost every common design of $8m$ nodes separates **all pairs of distinct functions** of orders at most $m$ simultaneously. This is an upper bound only.

Thus $4m+1$ is sharp for global identification for almost every target and design when $m\ge2$. Even the best fixed selection of $4m$ distinct locations fails on a nonempty open subset of targets. This is a result for ordinary nonadaptive exact measurements. It leaves open uniform optimality, bounded parameter boxes, stability, and the cost of finding all interpolants. For $m=1$, four points suffice globally for a nonzero response. Indeed nonzero one-stage functions have a constant sign. Agreement at four points implies three zeros of the derivative of the difference of their log absolute values. That derivative is $\lambda/p-\mu/q$ with numerator of degree at most two. It must vanish identically, giving equality of responses and, for nonzero shifts, equality of normalized parameters.

## 2. Local sensitivity and minimality

Theorem 4 in [THEORY.md](THEORY.md) gives rational minimal order $m$ for each fixed distinct positive field word with nonzero real shifts, outside finitely many proper state subspaces. If a tangent vector produces $\delta y\equiv0$, differentiation gives $(\delta L)y=0$. Minimality implies $\delta L=h(x)L$, including $h=0$. The constant coefficient $A_0=(-1)^m\prod_i\lambda_i\ne0$ and its variation are constants, so $h$ is constant. Monicity of the leading coefficient forces $h=0$.

For pairwise distinct fields, $\delta A_m=\delta\prod p_i=0$ reduced modulo $p_j$ implies $\delta p_j=0$ since the fields are coprime and $\deg\delta p_j\le1$. Then the variation of the next coefficient divided by the leading one gives $\sum_j\delta\lambda_j/p_j=0$. The same reduction gives $\delta\lambda_j=0$. The triangular relation $u_{i-1}=T_i u_i$ recovers all states from $y$, hence all their variations vanish. The $r$ partial derivatives of the output with respect to the parameters are therefore independent analytic functions. For such a fixed target, $r$ generic evaluations have full rank by analyticity and independence. The corresponding Wronskian is nonzero away from a discrete set, so a jet through derivative $r-1$ at a generic point also suffices **locally**. Section 3 strengthens the design quantifier.

A useful open condition is the following. Define the finite vector space $\mathcal H_m$ of differential operators of order at most $m$ with constant zeroth coefficient and with coefficients of $D^k$ of degree at most $m+k$ for $k\ge1$. It contains every product under consideration by the product rule. For a solution of rational minimal order $m$ with $A_0\ne0$, the map $B\mapsto B[y]$ on this space has one-dimensional kernel, by the same proportionality argument. A finite matrix of evaluations of these residual functions has rank $\dim\mathcal H_m-1$, since independent functions admit an invertible evaluation matrix. This rank lower bound persists on a parameter neighborhood by a nonzero minor. A kernel vector always exists there. It follows that in this neighborhood there is a unique normalized product operator at the true order and no lower-order product for the same response. The property holds almost everywhere since a nonzero analytic minor has a null zero set on the connected domain. With distinct fields the top-coefficient formula identifies the entire word, and the initial states follow.

## 3. A common response with factorially many regular preimages

Consider first $p_i=q=1+x^2$ for all $i$. Choose pairwise distinct nonzero real shifts $\lambda_1,\ldots,\lambda_m$. Set $H=qD$ and
$$
y_*(x)=\sum_{j=1}^m \exp(\lambda_j\arctan x).
$$
Each summand is an eigenfunction of $H$. Each of the $m!$ assignments of the shifts to positions gives the same operator and solution. For each ordering fix the initial state by successively applying the rightmost factors to $y_*$. These are distinct points of the full parameter space. The response has rational minimal order $m$. Its continuations obtained by winding $k=0,\ldots,m-1$ times around $\mathrm i$ multiply each summand by $\exp(k\pi\lambda_j)$. The resulting Vandermonde matrix is nonsingular and the summands are independent. A rational annihilator must kill all continued branches, giving the claimed lower bound.

We need regularity **at the coincident fields** in the full parameter space. If $\delta y=0$ identically then $\delta L=0$ by Section 2. Put $w=(x-\mathrm i)/(x+\mathrm i)$, so $H w=2\mathrm i w$ as functions. For each position write
$$
\delta T_j=(d_{j,0}+d_{j,+}w+d_{j,-}w^{-1})H-\delta\lambda_j .
$$
Indeed $\delta p_j/q$ has that Laurent form with conjugate coefficients at the two nonconstant powers, since $\delta p_j$ is real affine. Moving multiplication by $w$ to the left across $H$ shifts $H$ by $2\mathrm i$. In the expansion of $\delta L$ with all powers of $H$ on the right, the coefficient polynomial of $w$ must be zero, that is,
$$
\sum_{j=1}^m d_{j,+}
\prod_{i<j}(z+2\mathrm i-\lambda_i)\ z\
\prod_{i>j}(z-\lambda_i)=0 .
$$
This separation is valid because the powers of $H$ are independent over left rational coefficients by their leading derivative terms, and $1,w,w^{-1}$ are independent over the constants. Evaluate the identity successively at $z=\lambda_m,\lambda_{m-1},\ldots,\lambda_1$. At each step just one remaining term can be nonzero, with nonzero multiplier. Hence all $d_{j,+}=0$, and by conjugation all $d_{j,-}=0$. Then $\delta p_j/q$ is constant and the degree restriction forces $\delta p_j=0$. The remaining polynomial variation in $H$ evaluated at the distinct shifts forces all $\delta\lambda_j=0$. As before the state variations vanish. Thus every one of the $m!$ parameter points has $r$ independent sensitivity functions.

For each ordering their Wronskian is analytic and not identically zero. One elementary proof uses a constant change of basis to obtain strictly increasing leading Taylor orders. The leading Wronskian coefficient then has the nonzero Vandermonde factor in those orders, as in [JETS.md](JETS.md). Choose a common regular point $\alpha$ for this finite list of Wronskians. Fix any distinct real $t_1,\ldots,t_r$. For the sensitivity functions $g_k$ of any ordering,
$$
\det[g_k(\alpha+\epsilon t_j)]_{j,k=1}^r
=\epsilon^{r(r-1)/2}\,
\frac{\prod_{a<b}(t_b-t_a)\,W(g_1,\ldots,g_r)(\alpha)}
{\prod_{\ell=0}^{r-1}\ell!}
+O(\epsilon^{r(r-1)/2+1}).
$$
This follows by Taylor expansion and the vanishing of determinants with repeated degree columns. One sufficiently small $\epsilon>0$ works for all orderings. Pull the equations back by $x=\alpha+\epsilon t$. The transformed variables are
$$
\widetilde p_i(t)=p_i(\alpha+\epsilon t)/\epsilon^2,\qquad
\widetilde\lambda_i=\lambda_i/\epsilon,\qquad
\widetilde u_i(t)=\epsilon^{i-m}u_i(\alpha+\epsilon t).
$$
The fields remain monic positive quadratics. This is a diffeomorphism on the parameter family because propagation of initial states between two regular points is invertible. The output becomes $y(\alpha+\epsilon t)$ and minimality persists under the affine change. Thus for the **prescribed** nodes $t_j$ we have $m!$ regular parameter points above one data vector. In particular the analytic Jacobian determinant is not identically zero, so it is nonzero almost everywhere on $\Theta_m$. Any smaller design can be completed to $r$ nodes, and then has full row rank almost everywhere. The submersion theorem gives the claim for fewer measurements.

## 4. Perturbing the common data separates the functions

Take disjoint small open neighborhoods of the $m!$ regular parameter points on which $E_X$ is invertible, the shifts stay nonzero and the residual rank condition from Section 2 holds. Their images have an open intersection around the common data vector. On each inverse branch remove the data for which any two of the fields coincide. This is a relatively closed set with empty interior, since the inverse is a local diffeomorphism and field equality imposes two independent coefficient conditions. Removing this finite union leaves a nonempty open set.

For data there, all branch parameters represent different **functions**. If two functions were identical then the residual rank condition would give the same normalized operator. Distinct positive fields would give the same ordered factors by Corollary 1 of THEORY.md. Successive right application would then give the same states, contradicting disjointness. The same argument excludes any shorter word. This perturbation is essential. The equal-field center alone would exhibit only a notational ambiguity. The argument provides no lower bound on the radius of the resulting data neighborhood.

## 5. Why one more generic measurement suffices

First fix a target analytic function $f$. For each candidate order $k\le m$, allow all candidate parameters $\eta\in\Theta_k$ giving $y_\eta\not\equiv f$. At a collision with $n$ nodes, every zero of $g(x,\eta)=y_\eta(x)-f(x)$ has a finite positive multiplicity. Stratify by the tuple of those multiplicities $(a_1,\ldots,a_n)$. At each point of a given stratum, apply the implicit function theorem to
$$
\partial_x^{a_j-1}g(x_j,\eta)=0\quad (1\le j\le n).
$$
The derivative with respect to the nodes is diagonal and nonsingular. Locally the stratum is contained in the graph of a smooth map from candidate parameters to nodes. There is a countable cover by such neighborhoods by second countability, and there are countably many tuples. For $n>4k$ the image of each smooth map from dimension $4k$ has zero $n$-dimensional measure. Taking the finite union over $k$ proves the fixed-target result. Identical responses are separately addressed by Section 2. The $r+1$ fixed-target argument was given in Section 6.10 of [Sontag (2002)](https://sontaglab.org/FTPDIR/ident-experiments.pdf).

For any prescribed first $r$ nodes, the critical values of $E_X$ have measure zero by Sard's theorem. The lower-order images are null by dimension. The preimage of these null sets in the regular domain is null by countably many local diffeomorphisms. The critical domain is itself null by Section 3. Thus for almost every target parameter every candidate at these $r$ values is regular and has order $m$. Its fiber is discrete, hence countable. For each candidate function different from the target the remaining coincidence points are isolated. A countable union of those sets is null. One additional point chosen outside it gives the claimed identification. This does not require enumerating a countably infinite set in an implementation.

For the simultaneous bound, include both parameter lists, of orders $j,k\le m$. Initial states enter linearly in the response. Scaling all initial states of both lists by the same nonzero real number preserves coincidences. For different functions at least one initial coordinate is nonzero. Normalize one such coordinate to one in finitely many charts, reducing the joint dimension to at most $4j+4k-1\le8m-1$. The preceding multiplicity argument with $8m$ nodes proves the assertion.


## 6. An explicit eight-node example with rational interval certification

The example uses finite coefficients of modest size. Run **python collision.py** with assertions enabled. The two ordered parameter vectors use the coordinate order $(c_1,b_1,\lambda_1,c_2,b_2,\lambda_2,u_1(0),u_2(0))$. Here are rounded values for orientation only.

| Point | $c_1$ | $b_1$ | $\lambda_1$ | $c_2$ | $b_2$ | $\lambda_2$ | $u_1(0)$ | $y(0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | .498557 | −1.371950 | .021519 | .143664 | −.601274 | .063622 | .951840 | .370818 |
| B center | .090894 | −.473828 | .124047 | .124198 | −.507941 | −.105650 | .881481 | .370315 |

The rational A and center B are given in [the certificate](results/collision.json). B itself is a rounded approximation. There exists an exact point $B_*$ within $10^{-25}$ of B in max norm, with
$$
E_X(A)=E_X(B_*),\quad X=(-7,-5,-3,-1,1,3,5,7)/7,\qquad
|y_A(0)-y_{B_*}(0)|>1/2000.
$$
The shifts are nonzero, both fields in each pair are distinct, and all fields stay positive on the real axis. Here is the proof underlying the code. The optional decimal search for the center is outside the certificate.

### Enclosing values and first derivatives

Use step $h=\pm1/70$ from zero out to each endpoint. Write $P_0=p(t),\ P_1=2t+b$ at a step center. For either stage $v$ with predecessor $u$ the Taylor recursion, with factorials already divided out, is
$$
P_0(n+1)v_{n+1}=(\lambda-nP_1)v_n-(n-1)v_{n-1}+u_n,\qquad v_{-1}=0.
$$
Take $u=0$ at the first stage. Differentiate this recurrence with respect to all eight parameters. For a field's own $c,b,\lambda$ the extra numerator terms are respectively $-(n+1)v_{n+1}$, $-t(n+1)v_{n+1}-nv_n$, and $v_n$. Initial state derivatives are the corresponding identity columns. The code uses outward rounding with integer endpoints in units of $10^{-90}$, Horner evaluation to degree $N=96$, and the following analytic tail.

At the two rational centers each $c-b^2/4>.026$, so both poles of each field have distance greater than $.16$ from the real line. On the complex disk of radius $R=.06$ about each step center we have $|1/p|<100$, $|z|\le1.06$, $|\lambda|<.13$. In the enlarged linear system comprising the states and the first parameter sensitivities divided by 1000, the maximum absolute row sum of the matrix is less than 150. Indeed the base bound is 113, and differentiating a denominator adds at most $1.06\cdot1.13\cdot10^4/1000$ or differentiating a shift adds at most $.1$. Along each radius growth is bounded by $\exp(150R)=e^9$. Restoring the original scale, the disk bound is $10^8 H$, with $H$ the maximum absolute endpoint of the entering state and sensitivities. Cauchy's coefficient bound and $|h|/R=5/21<1/4$ justify adding a symmetric error of at most
$$
10^8 H\,4^{-(N+1)}(4/3)
$$
rounded upward, at every step for every coordinate. The propagated intervals enclose both the values and their actual first derivatives at the fixed centers.

### Existence in the small box

Let $F=E_X$ and let $C$ be the exact rational inverse of the midpoint of the interval Jacobian at B. Its maximum row-sum norm is at most $M=1838$. Write $e$ for the maximum row sum of entry radii. At A and B the midpoint inverses have norm bounds 15024 and 1838, respectively, and each times its corresponding uncertainty is below .001.

For any real parameter in the closed box of radius $r_0=10^{-25}$ about B, take a complex parameter polydisk of radius .001. For real $|x|\le1$ one has $|p|>.02$, $|\lambda|<.14$, and initial states of modulus less than 1. This uses the denominator margin at B and variation at most $2(.001+r_0)$. Along either direction to $|x|=t\le1$, variation of constants bounds the states by $e^{7t}$ and $(1+50t)e^{7t}$, respectively, hence by $10^5$. Analytic dependence and Cauchy's estimate give a bound $2\cdot10^{11}$ for every second parameter derivative of every output value. The Jacobian in row-sum norm therefore varies by at most $64\cdot2\cdot10^{11}r_0$ from the center on the real box.

Consider $G(v)=v-C(F(v)-F(A))$. The exact rational checks give
$$
\|F(B)-F(A)\|_\infty<3.08\cdot10^{-46},\qquad
\sup_v\|DG(v)\|_\infty\le M(e+64\cdot2\cdot10^{11}r_0)<2.36\cdot10^{-9}.
$$
In particular $\|G(B)-B\|_\infty<r_0/2$ and the Lipschitz bound is below $1/2$. The map preserves the closed box and has a unique fixed point in it by contraction. As $C$ is invertible this gives exact sample equality. The check on the last initial state gives the strict gap at zero for the whole box. Both sample Jacobians at A and $B_*$ are nonsingular by the inverse defect bound, so the ambiguity persists under sufficiently small changes of the data and the nodes. The plot uses the numerical center B. Its largest displayed gap is a numerical illustration. The exact gap at zero is certified separately.

### Certified gap away from the origin and a worst-case error bound

From $22/70$ an extra step of size $1/1400$ reaches $x_*=63/200=.315$. It uses the same valid tail bound. The complex parameter estimate above also bounds each first parameter derivative by $10^8$ throughout the real box. The difference at the two centers is enclosed by intervals, then enlarged by $8\cdot10^8 r_0$ for the uncertainty in B. The resulting rational endpoints in collision.json verify
$$
0.02537028 < y_{B_*}(x_*)-y_A(x_*) < 0.02537029.
$$
Any deterministic reconstruction rule seeing only the eight exact input-output pairs must return the same prediction for both targets. By the triangle inequality, for at least one target its absolute error at this test input exceeds $0.01268514$. That also lower bounds its worst-case uniform error on $[-1,1]$ over this particular pair. This is a lower bound for these data in these output units. It is not a prediction of the typical distortion on a neural network. The exact certificate requires the integer arithmetic and analytic bounds above, not numerical equality of the plotted curves.
