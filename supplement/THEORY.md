# Identifying the order of first-order differential factors

This note gives direct algebraic arguments for the indicated class. The statements concern exact operators with a prescribed normalization. Numerical recovery, sampling design and minimum complexity for a single observed trajectory are separate questions.

## 1. The model and its unavoidable ambiguities

Let $D=d/dx$, with the rule $D a=a D+a'$ for a coefficient function $a$. Work over $\mathbb K=\mathbb R$ or $\mathbb C$. Write

$$
L=T_1T_2\cdots T_m=\sum_{k=0}^m A_k(x)D^k,\qquad
T_i=p_i(x)D-\lambda_i,\quad 0\ne p_i\in\mathbb K[x],\quad
\deg p_i\le 2,\quad \lambda_i\in\mathbb K.
$$

Position 1 is leftmost. Position $m$ acts **first** on a function. All word statements use this convention. Multiplying a factor by a nonzero constant multiplies both $p_i$ and $\lambda_i$ by that constant. Normalize each $p_i$ to monic and retain the product of the leading coefficients as a single outside scalar. Below the outside scalar is removed, so $A_m$ is monic. This normalization applies also to constant $p_i$, which become 1.

The order of this operator is exactly $m$ since $A_m=\prod_i p_i\ne0$. If a nonzero function $f$ lies in its kernel, a shorter word can still annihilate $f$. For instance $f(x)=x$ is annihilated by $xD-1$ and by $D^2$, and arbitrary factors can be prefixed to either operator. There is no uniqueness of an unrestricted generating history from one observation.

Even a **full** solution space determines only the leading-normalized operator. Indeed, if $m$ functions have a nonsingular matrix of derivatives of orders $0,\ldots,m-1$ on an interval, solving the $m$ annihilation equations determines the coefficients $A_k/A_m$ there uniquely. No common annihilator of smaller order can exist on that interval, because it would give a nontrivial dependence of those derivative columns. However, multiplying all coefficients by a function does not change the local equation away from its zeros and poles. For example, $D$ and $(1+x^2)D$ have the same kernel, and both already obey our scalar normalization. Polynomial reconstruction from a solution space needs a primitive-coefficients hypothesis, or other information fixing the leading multiplier. If the original coefficients have a nonconstant common factor, clearing denominators in the recovered ratios and taking a primitive tuple can discard that factor. The results below assume $L$ itself is given up to **constant** scale.

### Two factors and the role of refitting

For monic $p,q$ and scalars $a,b$ one has

$$
(pD-a)(qD-b)=pq D^2+(pq'-bp-aq)D+ab.
$$

The commutator is $(pq'-qp')D$. Two fixed factors commute exactly when the fields are proportional, by differentiation of $p/q$. With monic normalization, exactly equal fields commute, including any adjacent run of them.

Exchanging the fields while **changing the two scalars** is a different operation. If $p,q$ are linearly independent, equality to $(qD-b')(pD-a')$ holds precisely when

$$
pq'-qp'=\beta p+\alpha q,\qquad
b'=b-\beta,\qquad a'=a-\alpha,\qquad
a\beta+b\alpha=\alpha\beta.
$$

These are the equalities of the first-order and constant coefficients. If $p=q$, the coefficients determine the sum and product of $a,b$ and hence their unordered pair. A different partition of the roots of $pq$ can also be considered and must be verified separately.

For $T(u,a)=(x-u)D-a$ and $u\ne v$ the exact identity

$$
T(u,a)T(v,a+1)=T(v,a)T(u,a+1)
$$

follows by substitution. In particular $x(x-1)D^2+(1-2x)D+2$ admits two such descriptions. More generally, with distinct $u_i$ and $\lambda_i=c+i-1$ all $m!$ assignments of the affine fields to positions give exactly the same operator. Adjacent transpositions generate these permutations. Thus noncommutation of fixed factors by itself does not prove identifiability.

## 2. Recovery from the top two coefficients

Repeated application of the product rule gives

$$
A_m=\prod_i p_i,\qquad
\frac{A_{m-1}}{A_m}=\sum_{i=1}^m
\frac{(i-1)p_i'-\lambda_i}{p_i}.
\tag{1}
$$

In the second identity, either one derivative is replaced by the scalar term or one derivative hits a later leading coefficient. There are $i-1$ choices of a derivative to hit $p_i$. Equivalently, multiply the length-$m-1$ expression on the right by $p_mD-\lambda_m$ and use $D^{m-1}p_m=p_mD^{m-1}+(m-1)p_m'D^{m-2}+\cdots$.

**Corollary 1.** Suppose $A_m$ has degree $2m$ and factors over the reals as $m$ distinct irreducible monic quadratics. Among real words of length $m$, the top two coefficients determine every field, its position and its scalar. In fact the degree forces every field to be quadratic and real irreducibility leaves only one partition of the roots. In the unique partial fraction expansion, the numerator $B_q$ over $q=x^2+b_q x+c_q$ gives

$$
i=1+\tfrac12[x]B_q,\qquad
\lambda_i=(i-1)b_q-B_q(0).
$$

A zero numerator is allowed and determines position 1 with zero scalar. For an arbitrary trial operator one must verify that the recovered positions form a permutation and that the full product is correct. In the class of asserted factorizations uniqueness uses no lower coefficient.

**Split quadratics.** More generally assume $\deg A_m=2m$ with distinct roots over $\mathbb C$. For a root $u$ write $\rho(u)=A_{m-1}(u)/A_m'(u)$. Any proposed quadratic $p_i=(x-u)(x-v)$ requires

$$
\rho(u)+\rho(v)=2(i-1),\qquad
\lambda_i=(i-1-\rho(u))(u-v).
\tag{2}
$$

This follows by residues in (1). For real fields, a real pair or a complex-conjugate pair is required. Enumerate partitions into pairs satisfying (2) with distinct valid positions, then check the complete operator. Every valid word occurs among these candidates. In particular a unique admissible pairing suffices for uniqueness when a word is known to exist. For fixed fields and generic independent scalars no spurious pair sum is an allowed integer, since a cross-pair equality cuts out a proper affine condition on the scalars. Section 3 extends this observation to shared roots, affine factors and complex scalars.

## 3. Generic recovery with repeated or overlapping simple supports

A field $p(x)=a+bx+cx^2$ has projective zero divisor given by $aZ^2+bXZ+cX^2$ in coordinates $[X:Z]$. In the chart $t=1/x$ its local expression is $-(at^2+bt+c)d/dt$. In particular a nonconstant affine field has one finite simple zero and a simple zero at infinity. By **simple support** we mean a field with two distinct projective zeros. Its unordered endpoint set is denoted by $U_i$. Different fields may have one or both endpoints in common. For each endpoint $u\in U_i$ let $\kappa_i(u)$ denote the derivative at the zero of the local vector field coefficient. This number is independent of a regular choice of local coordinate. The two endpoint slopes are opposite and nonzero. For a monic quadratic they are $u-v$ and $v-u$, and for a monic affine field they are $1$ at the finite zero and $-1$ at infinity.

**Theorem 2.** Fix any word of normalized simple supports, allowing overlaps and repetitions. For generic scalars the exact operator determines the ordered factors up to permutations of adjacent runs of identical supports. Generic here excludes a finite union of proper affine conditions for the given supports. The conclusion holds even if competing factorizations are allowed to use a double projective zero. At exceptional scalars, the pairing and removal procedure below lists every factorization with simple supports after full-product verification. Section 5 also covers exceptional double-zero competitors.

### Indicial data in the two coordinate charts

Factor the homogeneous leading coefficient of degree $2m$. At a projective root $u$ let $r_u$ be its multiplicity, including $r_\infty=2m-\deg A_m$ if infinity occurs. In the asserted simple-support model $r_u\le m$. Work in $t=x-u$ at a finite root or $t=1/x$ at infinity. Let $I_u(z)$ be the polynomial coefficient of $t^{z-m+r_u}$ in $L[t^z]$, with $z$ formal. This is computable in local coefficients using $D_t^k t^z=z(z-1)\cdots(z-k+1)t^{z-k}$. If infinity occurs, the leading local coefficient is $(-t^2)^m A_m(1/t)$.

For every incidence $u\in U_i$ put

$$
d_i(u)=\#\{j>i:\ u\notin U_j\},\qquad
z_i(u)=d_i(u)+\frac{\lambda_i}{\kappa_i(u)}.
$$

The zeros of $I_u$, counted with multiplicities, consist of the universal list $0,1,\ldots,m-r_u-1$ together with the $r_u$ numbers $z_i(u)$. An empty universal list removes nothing. To see this, act on the formal power from right to left. A factor not vanishing at $u$ lowers the exponent by one and contributes the current exponent times a nonzero constant. The nonvanishing factors see the universal list in order. A simple vanishing factor instead leaves the exponent unchanged and contributes $\kappa_i(u)(z-d_i(u))-\lambda_i$. All remaining terms have strictly higher powers of $t$. Products of these nonzero polynomials in formal $z$ cannot cancel at the lowest power. This also proves the asserted local valuation.

Strip just the universal list, retaining all other occurrences even when roots coincide. The remaining exponents are visible as multisets at their endpoints.

### Pairing and removal

Pair the remaining $2m$ incidences across **distinct** projective endpoints. The necessary test for a pair at $u,v$ is that the two exponents sum to an integer in $\{0,\ldots,2m-2\}$. Require the putative field and scalar to belong to the chosen coefficient field. For real factorizations this entails conjugate pairing at nonreal endpoints. A true pair satisfies the stronger identity

$$
z_i(u)+z_i(v)=d_i(u)+d_i(v)
=\sum_{j>i}\left(2-|U_i\cap U_j|\right).
\tag{3}
$$

The scalars cancel by the opposite slopes. Every test involving incidences from two different factors imposes one of finitely many proper affine conditions on the scalars. Indeed at least one independently variable scalar has a nonzero coefficient. Thus away from these conditions only the true pairs can match, even when the same support is repeated. For real parameters a complex affine equation is interpreted as its real and imaginary parts. A nonconstant complex affine function cannot take a specified constant value identically on all real tuples.

For each perfect matching satisfying the sum test, perform the following deterministic steps.

1. Collect all pairs with current sum zero. For a true word these form **exactly the final run of equal supports**, since every summand in (3) is nonnegative and is zero precisely for equal supports. Reject a nonempty candidate if there is no zero sum or these pairs do not all have the same support.
2. Recover their monic fields from the paired endpoints. For each such pair the remaining $d_i$ values are both zero. Set $\lambda_i=\kappa_i(u)z_i(u)$ and check the other endpoint gives the same number. The factors in this run commute.
3. Delete that run of length $b$. For each remaining endpoint occurrence $w$ outside the deleted support, subtract $b$ from its current exponent. Leave exponents at either deleted endpoint unchanged. This exactly removes the contributions of those right factors from the remaining $d_i$ values.
4. Repeat until empty and multiply the recovered runs in the original order. Reject candidates whose coefficients fail to match.

The genuine word passes every step. With unique pairing, these steps prove uniqueness up to the stated commuting permutations. If pairings are ambiguous, the final check makes enumeration exact. This argument uses scalar resonances only as exclusions for a sufficient uniqueness statement. A resonance need not lead to two different verified operators.

### Excluding double-zero competitors generically

At each endpoint additionally exclude $\lambda_i/\kappa_i(u)$ equal to any integer shifted by $-d_i(u)$ that could occur in a competing word. It is enough to exclude $z_i(u)$ from the integers between $-m$ and $m$, a finite list. Indeed in a length-$m$ word the integer changes in local exponent per factor are between $-1$ and $1$.

To justify this exclusion, suppose a competing word has double projective zeros at $u$. A double vanishing field with nonzero scalar contributes leading multiplier $-\lambda$ and changes the exponent by zero, whereas a double zero with zero scalar changes it by $+1$. A simple zero changes it by zero, and a nonincident field by $-1$. Relative to the predicted exponent $z-m+r_u$, every double zero with nonzero scalar lowers the lowest exponent by one. The product of the leading polynomials in formal $z$ is nonzero. Therefore no such competitor can have even one double zero with nonzero scalar at $u$.

If there are $b>0$ double zeros there and all have zero scalar, there are $r_u-2b$ simple incidences and $m-r_u+b$ nonincident factors. Each double and each nonincident factor supplies an integer root of $I_u$ in the above range. There are at least $m-r_u+2b$ integer roots with multiplicity. Even after stripping $m-r_u$ universal roots, at least $2b$ integer roots must remain. The generic exclusions on the original word preclude this. Since a competing field can only vanish at a zero of the same homogeneous leading coefficient, the argument covers all endpoints and proves Theorem 2.

## 4. Exact affine classification for two and three factors

Here restrict *both* words to monic affine fields $x-u_i$ with distinct finite roots, ordered according to the first word. Write $\rho_i=i-1-\lambda_i$. By (1), $\rho_i$ is the residue attached to $u_i$ and is independent of which candidate order is being considered. In any proposed permutation the scalar at position $j$ for root $u_i$ must be $j-1-\rho_i$.

**Proposition 3.** For $m=2$ or $3$, the possible orders for a fixed affine operator are exactly the permutations within contiguous blocks of equal residues, with the scalars determined by position as above. For arbitrary $m$ the same classification holds for generic ordered tuples of roots, with no restriction on the scalars. It also holds for every strictly monotone list of real roots in the first word.

**Proof.** Divide on the left by $A_m$ and move the polynomial multipliers to the left using $Dg=g(D+g'/g)$ as an operator identity. This gives

$$
A_m^{-1}L=(D+a_1)\cdots(D+a_m),\qquad
a_i=-\frac{\lambda_i}{x-u_i}+\sum_{j>i}\frac1{x-u_j}.
$$

The coefficient of $D^{m-2}$ is $\sum_{i<j} a_i a_j+\sum_i(i-1)a_i'$. The diagonal double poles in the expansion vanish, because $A_{m-2}/A_m$ has at most simple poles. For two different roots $u_i,u_j$ with $i<j$, the coefficient on the cross product $1/((x-u_i)(x-u_j))$ is $\rho_i\rho_j-\rho_i$. Indeed the sums of the two residue columns of the functions $a_k$ are $\rho_i,\rho_j$, while their column dot product is $(i-1)-\lambda_i=\rho_i$. The derivative terms involve only diagonal double poles. Hence

$$
\frac{A_{m-2}}{A_m}=
\sum_{i<j}\frac{\rho_i\rho_j-\rho_i}{(x-u_i)(x-u_j)}.
\tag{4}
$$

For another order, draw an undirected graph on the original indices. Place an edge on $i<j$ precisely when their order is inverted. Subtract (4) for the second word from (4) for the first. Each inverted pair then contributes $(\rho_j-\rho_i)/((x-u_i)(x-u_j))$. Taking residues of the zero difference shows that the vector $\rho$ lies in the kernel of the graph Laplacian with edge weights $w_{ij}=1/(u_i-u_j)$ for $i<j$, extended symmetrically. Equivalently at every vertex $i$,

$$
\sum_{j\ {\rm adjacent\ to}\ i}w_{ij}(\rho_i-\rho_j)=0.
$$

On a connected component with weights of one real sign, this forces constant residues by the sum-of-squares identity for the Laplacian. One may apply it to the real and imaginary parts separately. Monotone real roots ensure that sign condition. Thus, for each graph, the minor obtained by deleting one row and column from each connected block is a nonzero rational function in the roots. Outside the union of its zero sets for the finitely many inversion graphs, the same conclusion holds.

For $m\le3$ the weights need no sign condition. A tree reduces by eliminating leaves, whose equation forces equality along their only edge. The only remaining connected case is a triangle. Its two-by-two principal minor equals

$$
w_{12}w_{13}+w_{12}w_{23}+w_{13}w_{23}
=\frac{2}{(u_1-u_2)(u_2-u_3)}\ne0.
$$

Consequently any inversion must involve two equal residues. Sorting the new permutation back to the first by adjacent inversions only exchanges equal-residue labels. Such exchanges occur only within contiguous equal-residue blocks. Conversely each exchange in such a block is exactly the two-factor identity in Section 1, with successive scalars differing by one. This completes the classification under the hypotheses stated. Exceptional root configurations at larger $m$ can be handled by verification rather than extrapolating this argument.

## 5. A complete finite fallback for a supplied operator

There is also a finite algebraic search applicable when $p_i$ is constant, has a double root, or the generic pairing conditions fail. The search concerns exact scalar parameters over a field of characteristic zero with the required polynomial factorizations available.

At order $m>0$, every monic rightmost field $q$ must be a monic divisor of $A_m$ of degree at most two. Include $q=1$. For each such divisor define rational functions in $x$ depending polynomially on an indeterminate $b$,

$$
R_0=1,\qquad R_{k+1}=R_k'+(b/q)R_k,\qquad
F_q(x,b)=\sum_{k=0}^m A_k(x)R_k(x,b).
$$

A right factor $qD-b$ requires $F_q(x,b)$ to vanish identically in $x$. To see this, take a nonvanishing local solution of $qf'=bf$ away from the roots of $q$. Then $R_k=f^{(k)}/f$ and $F_q=Lf/f$. Equivalently, in the differential operators over the rational function field, right division gives $L=B(qD-b)+R$ with order-zero remainder $R$. Applying this identity to $f$ gives $R=F_q$. Right division is unique by cancellation of the leading derivative at each step.

For fixed $q$, $F_q$ has degree exactly $m$ in $b$ over $\mathbb K(x)$, with leading coefficient $A_m/q^m$. There are at most $m$ constant roots. They can be found by clearing denominators, equating the coefficients of powers of $x$ to zero and taking the common roots of those univariate polynomials in $b$. Keep only roots in the permitted scalar field. For each accepted root divide on the right and reject any quotient with a nonpolynomial coefficient. That rejection is sound because any prefix formed from the stipulated factors has polynomial coefficients.

Repeat on every surviving quotient until order zero. Accept only the prescribed residual constant and check the original product. The number of branches is finite because the degree of the operator drops at every step and the monic divisors and scalar candidates at a step are finite. Every valid word occurs in the search by successive right division. Conversely a verified leaf is a valid word. This proves completeness, not an efficiency bound. Factoring polynomials and testing exact identities can be costly, and numerical root clusters need a separate error analysis.

## 6. Boundaries of these results

- Unique composition for an exact operator does not imply a unique annihilator of a sampled trajectory.
- A primitive polynomial operator reconstructed from the entire solution space can lose a common polynomial multiplier. Claims about the original word must state how this multiplier was fixed.
- Theorem 2 assumes simple projective supports for the original word and generic scalars. Its pairing algorithm by itself is not a complete search for exceptional competitors with double zeros. Section 5 supplies that fallback.
- Proposition 3 is a classification within the affine family. Splitting and reassigning roots to quadratic or constant fields is a different candidate class.
- All exact root and integer tests here are structural statements. Rounding a fitted coefficient to a nearby resonant value can alter the number of decompositions.

## 7. When one exact scalar solution actually suffices

The nonuniqueness example in Section 1 concerns arbitrary observations. An additional result applies to the positive quadratic regime used in the weak-equation experiments. This result uses an **exact analytic germ** or the exact function on an open interval. It does not supply an algorithm for continuing noisy data around complex singularities.

**Theorem 4.** Suppose the $p_i=(x-c_i)^2+s_i^2$ are pairwise distinct monic real quadratics with $s_i>0$, and every $\lambda_i$ is real and nonzero. For the fixed word $L$, outside a finite union of proper linear subspaces of its real initial-state space, a scalar solution $y$ has all of the following properties.

1. No nonzero rational-coefficient differential operator of order below $m$ annihilates $y$.
2. Every rational-coefficient annihilator of order $m$ is a rational left multiple $r(x)L$, where $r(x)$ is a nonzero scalar function.
3. Among annihilating words of minimum length in the real factor class, with coefficients normalized as in Section 1, the word is unique.

The genericity here is in the initial state of the observation, for **each** indicated word. In particular a random state with a density in the real state space satisfies the conclusion almost surely.

**Proof.** Choose a regular real basepoint $x_0$. Write the equivalent triangular system

$$
u_0=0,\qquad p_i u_i'=\lambda_i u_i+u_{i-1}
\quad (1\le i\le m),\qquad y=u_m.
$$

Arbitrary values of $u_1,\ldots,u_m$ at $x_0$ determine a unique solution germ. The map to the scalar germ is injective, since $u_{m-1}=T_m y$ and earlier states follow recursively. The same correspondence works over the complex numbers.

For each $i$ choose a loop based at $x_0$ going to a small neighborhood of the upper root $\alpha_i=c_i+\mathrm i s_i$, making one positive circuit of that root alone, then returning along the reverse path. Avoid all roots along the path. The coefficients of the triangular system are analytic away from these finitely many roots, so solutions continue along the loop by ordinary local analytic existence and uniqueness. Denote the resulting linear map on the initial states by $M_i$. The matrices are lower triangular since the first $j$ equations depend only on the first $j$ states. The first $i-1$ states return unchanged, since their subsystem is analytic throughout the small disk around $\alpha_i$. Equivalently the first $i-1$ rows of $M_i-I$ vanish.

On the initial vector $e_i$, all preceding states are zero. The $i$th scalar equation is then homogeneous and its multiplier around the loop is

$$
\exp\left(2\pi\mathrm i\,\frac{\lambda_i}{p_i'(\alpha_i)}\right)
=\exp(\pi\lambda_i/s_i)\ne1.
$$

This follows by integrating $\lambda_i/p_i$ around the circle, or by partial fractions. Therefore the $i$th row of $M_i-I$ gives a nonzero linear functional, which is nonzero at the real vector $e_i$. Its kernel restricted to real states is a proper real linear subspace. For any initial vector $v$ outside the union of these $m$ exceptional subspaces, the columns $(M_i-I)v$ are triangular with nonzero diagonal and hence independent over $\mathbb C$. By injectivity, the $m$ corresponding scalar branch differences are independent solution germs of $L$.

Every rational-coefficient annihilator of $y$ annihilates each continued branch and each difference, because after clearing denominators its coefficients are single-valued polynomials. Identities of analytic germs continue around all these loops. A nonzero differential operator of order $k$ has at most $k$ independent solution germs at an ordinary point, by uniqueness from initial derivatives. One may move the basepoint slightly to avoid a leading-coefficient zero of the competing operator without losing independence. Thus $k\ge m$. At order $m$, subtract the rational left multiple of $L$ matching the leading coefficient. The difference has lower order and annihilates all these same germs, hence vanishes identically. This proves the first two claims.

For a product of the stated first-order factors the order-zero coefficient is the constant $L[1]=(-1)^m\prod_i\lambda_i$, which is nonzero here. A competing word has a constant order-zero coefficient as well, so $r(x)L[1]$ constant forces $r$ constant and nonzero. The monic leading coefficients fix $r=1$. In particular the polynomial coefficient tuple of $L$ is primitive, and the common-multiplier ambiguity of Section 1 has been resolved under this hypothesis. Corollary 1 identifies the entire word among real factorizations. This establishes claim 3.

**Repetitions with distinct scalar labels.** The first two claims and the conclusion that the minimal normalized word determines a unique expanded operator extend to repeated positive quadratics, provided equal quadratics have pairwise different nonzero real scalars. To prove this, use one loop for each distinct field $q$. Its lower triangular continuation matrix $M_q$ has diagonal $\exp(\pi\lambda_i/s_i)$ at occurrences of that field and 1 elsewhere. This follows from the same calculation on $e_i$ for each diagonal entry. Choose positive integers $n_q$ such that all $n_{p_i}\lambda_i/s_i$ are distinct. Within a field this is automatic, and when successive fields are assigned, only finitely many integers are forbidden. The continuation matrix $M$ of the composed loops repeated $n_q$ times in a fixed order has distinct diagonal entries and is diagonalizable over $\mathbb C$. For a generic real vector $v$ every eigenbasis coordinate is nonzero, since each such coordinate is a nonzero complex linear functional and cannot vanish on all real vectors. The vectors $v,Mv,\ldots,M^{m-1}v$ are independent by the Vandermonde determinant. Their corresponding branches now give the same proof. This argument recovers the operator. Any remaining factor-order question for repeated supports must be addressed by the factorization results.

**Limits.** Initial states with $u_1(x_0)=0$ already yield a proper subfamily annihilated by $T_2\cdots T_m$ when $m>1$. Other nongeneric states may or may not have a shorter annihilator. The theorem does not provide a finite sample count, a conditioning bound, or uniqueness of a longer training history. An analytic identifiability result and a numerically stable reconstruction result have different hypotheses.
