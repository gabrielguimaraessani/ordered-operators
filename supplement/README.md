# Identifying ordered differential operators

**Supplementary research record. 27 December 2026.** Distributed as part of the [primary preprint](../main.pdf), version 1.0.0 (29 December 2026), under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). This package studies the inverse problem of recovering a chain of transformations from scalar responses. It includes analytical proofs, two reproducible computer-assisted existence arguments, exact algebra tests, noisy fits on synthetic systems and a separate analysis of previously trained neural profiles. No priority claim or independent peer review is implied.

## Start with the result you need

- [Five-page overview](ordered-operators.pdf) and [example figure](results/ambiguity.png).
- [SAMPLING.md](SAMPLING.md) proves the sharp generic sample count and the factorial multiplicity at one fewer point, then verifies an explicit two-stage counterexample by interval arithmetic.
- [SIX.md](SIX.md) constructs six distinct order-three responses at one exact set of twelve data. Moving the extra probe from 0 to 0.95 increases the minimum pairwise gap by a certified factor greater than 22 among these six.
- [INVERSION.md](INVERSION.md) proves recovery for repeated positive quadratic fields, the obstruction from nonreal poles and the classification of shortest products on the rational banks. [THEORY.md](THEORY.md) treats the wider algebraic model, including affine counterexamples, a finite exact fallback and generic minimality of the scalar response.
- [JETS.md](JETS.md) gives bounds and exact tests for recovering the unknown order from Taylor derivatives. [WEAK.md](WEAK.md) explains the linear moment fits on scalar samples and deliberately includes failures.

The ordinary-sample model uses $T_i=p_iD-\lambda_i$, $p_i=x^2+b_ix+c_i>0$ for real $x$, real constant shifts and arbitrary initial states. The order is $m$. With $r=4m$ there are $r$ real parameters. Each fixed set of $r$ distinct nodes identifies parameters locally almost everywhere. At $m\ge2$ every such design also admits an open set of data having at least $m!$ distinct response functions. One more generic node resolves the ambiguity for almost every target. These statements do not give an efficient global solver. They refer to exact data with an order bound. The inverse problem in the rational banks uses a different factor class.

## Verification

Tested on Python 3.12.16. Use a clean virtual environment, install requirements.txt and keep assertions enabled. The two interval checks require only Python and SymPy. The second reads frozen CSVs, which need not be generated again. The short validation below checks recorded summaries as well.

~~~sh
python -m pip install -r requirements.txt
python -B collision.py
python -B certify_six.py
python -B check.py
~~~

To rebuild every panel, figure and the report, run the following command from this directory. It rewrites outputs, so verify the archive manifest first if desired. The PDF renderer uses Open Sans and DejaVu Sans under /usr/share/fonts/truetype on Linux. These font files are unnecessary for the computations. The bundled report can be read directly.

~~~sh
sha256sum -c SHA256SUMS
sh replay.sh
~~~

The individual commands are listed in replay.sh. Optional **python collision.py --prepare** repeats a decimal search for the second two-stage center. It replaces the saved center and then runs the same rational verifier. The three-stage search in six.py uses Python Decimal to generate both the targets and proposed parameters. The proof in certify_six.py treats those decimal strings as exact rationals. It establishes existence in each box without relying on Newton convergence. The algebraic checks reject unsupported cases rather than relying on rounded estimates. Floating-point optimizer paths, plots and PDF metadata can vary across machines.

## What each experiment sees

| Script | Input to reconstruction | Output |
|---|---|---|
| exact_chain.py | Exact polynomial coefficients of an expanded operator | Canonical word, recomposition, multiplicity |
| jet_test.py | One exact Taylor sequence | Order, coefficients, integer word and extra residual identities |
| neural.py | Stored FP32 basis coefficients in 20 files | Exact span and cyclic order in the fixed angular field |
| weak_probe.py | Samples at 257 nodes, one or all solution channels | Expanded coefficients at a supplied order, plus a separate blind diagnostic |
| recover.py | Same grid, all channels and order | Factor estimates, one-stage-at-a-time fits and local refinement |
| joint.py | Same grid, all channels and order | Multi-start joint fitting of all factors |
| joint.py --single | Same order, first solution channel only | Single-output version of the joint fit |

The files data/base_*.npz are the frozen rational students from the earlier neural response study. They came from four tanh teachers on Digits at widths 32, 48, 64, 96 and 128. Only the coefficient array Q is used in this audit. Both interval examples and all noisy trajectory fits are synthetic. No neural output was assumed to be a full independent set of solutions to an arbitrary ODE.

## Estimators and diagnostics

The noisy trials use the same 20 systems per order 2, 3 and 4 and paired Gaussian errors. Each clean response channel has unit root mean square on the grid. The noise parameter is the standard deviation added to each value. In the fit files, parameters are center, positive width and shift, in written order from left to right. This is related to the proof coordinates by $p=(x-a)^2+s^2=x^2-2ax+a^2+s^2$. The two linear baselines fit polynomial coefficients by integration by parts. The constrained baseline ties the leading coefficients as in WEAK.md. Both decode factors by residues, rejecting inconsistent positions. The sequential alternative estimates a rightmost kernel vector in the current solution span, then applies that factor through formal adjoints and reduces the dimension. This heuristic is sensitive to rank and conditioning.

For joint fitting, let $Y$ contain the sampled responses. For a trial word form the matrix $W$ whose 24 columns are quadrature weights times $L^*\phi_j$ on the grid, with $\phi_j=(1-x^2)^m P_j(x)$ and $P_j$ Legendre polynomials. Each adjoint acts by $T^*\phi=-(p\phi)'-\lambda\phi$. Use a thin QR factorization $W=QR$ when the columns have full rank. The joint objective is
$$
\min_{\widehat Y:W^T\widehat Y=0}\|Y-\widehat Y\|_F=\|Q^TY\|_F .
$$
Indeed orthogonal projection gives the nearest feasible array $(I-QQ^T)Y$. This is a distance to the finite quadrature constraints. It does not measure the exact distance to the manifold of ODE solutions.

We supply the least-squares solver with $R^{-T}(dW)^T(I-QQ^T)Y$ for changes of $Q^TY$. The omitted in-plane basis rotation has a skew-symmetric generator and is orthogonal to the residual in the Frobenius inner product. This derivative yields the exact scalar gradient and an approximate Gauss–Newton matrix. The script checks directional derivatives of the objective. Initializations include any accepted linear estimates and, with full channels, a sequential estimate, then random starts up to ten in total. Bounds for each triplet are $[-2,2]\times[.04,2]\times[-2,2]$. Each start receives up to 72 function evaluations. This is a local optimizer with restarts. It offers no proof of global optimality.

A fit succeeds if the minimum-cost matching of estimated and true parameter triplets preserves position and the written-order relative Frobenius error is below 1%. A rejected estimate is counted as a failure. The exterior test refits only the linear initial-state weights on the training samples for the recovered word, then compares predicted outputs with clean responses at 42 fresh locations with $1.04<|x|<1.35$. The 79 additional interior locations are separate from the grid. Test predictions do not guide the choice of a start. The coefficient diagnostics in WEAK.md use a different scoring target.

| Noise SD 0.00001 | Joint, one channel | Linear constrained, all | Joint, all channels |
|---|---:|---:|---:|
| Order 2 | 19/20 | 20/20 | 20/20 |
| Order 3 | 3/20 | 14/20 | 19/20 |
| Order 4 | 0/20 | 0/20 | 8/20 |

See [results/joint_summary.csv](results/joint_summary.csv), [results/single_summary.csv](results/single_summary.csv) and [results/recovery_summary.csv](results/recovery_summary.csv). At order four and noise 0.001, all-channel joint fitting recovered zero of twenty parameter lists to tolerance, while the median exterior response error was 0.172%. A small median error does not certify a uniform loss bound, extrapolation farther away or CPU gains. The single-channel and full-channel experiments also differ in available initializations.

## Established context and the scope of the derivations

- E. D. Sontag, [For Differential Equations with r Parameters, 2r+1 Experiments Are Enough for Identification](https://sontaglab.org/FTPDIR/ident-experiments.pdf), Journal of Nonlinear Science 12, 553–583 (2002). Section 6.10 explicitly gives the generic $r+1$ fixed-target argument. Our application uses $r=4m$. The model-specific questions are the lower bound for **every** fixed $4m$-node design, the $m!$ distinct-function construction, and regularity after fixing the first $4m$ nodes.
- D. Batenkov, [Moment inversion problem for piecewise D-finite functions](https://arxiv.org/abs/0901.4665) (2009). Relevant to reconstruction of polynomial-coefficient differential equations by moments. Our numerical score uses a finite orthogonal projection.
- S. A. Abramov and A. A. Ryabenko, [Programming and Computer Software 51(1), 41–47 (2025)](https://journals.rcsi.science/0132-3474/article/view/287079), DOI [10.1134/S0361768824700609](https://doi.org/10.1134/S0361768824700609). Section 5 treats shifted indicial polynomials of products. INVERSION.md derives the particular real-part position rule used here.

A publication assessment should check the priority of the specific lower bound and the reconstruction classification independently. No claim is made that the analytic upper bound, weak equations, QR projection or indicial multiplication is new.
