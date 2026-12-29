# Six different interpolants at twelve exact data points

The first part of this note explains the search for starting points. The interval argument below independently proves existence of six interpolants using the saved decimals as exact rationals. The general analytic proof is in [SAMPLING.md](SAMPLING.md).

Run [six.py](six.py) with Python 3. It uses the standard library. The 12 measured nodes are the odd multiples of $1/11$ from $-1$ to $1$. Zero is held out. The files [six_nodes.csv](results/six_nodes.csv) and [six.csv](results/six.csv) record the target table and all six fitted parameter lists at full working precision.

Starting with all $p_i=x^2+1$, take all permutations of the labels $(-2,1,3)$. Use the common response
$$
y(x)=e^{-2\arctan x}+2e^{\arctan x}+e^{3\arctan x}.
$$
For each permutation, determine $u_2(0)$ and $u_1(0)$ by applying the rightmost factor and then its left neighbor. In the parameter order $(c_i,b_i,\lambda_i)_{i=1}^3,u_1(0),u_2(0),y(0)$ with $p_i=x^2+b_i x+c_i$, perturb the first seed by
$$
0.01(3,-2,-1,4,1,2,-2,1,1,1,2,-1).
$$
Its node values form the common target, evaluated with 75 decimal digits and degree-72 Taylor steps of length $1/11$. This data design is exploratory. The generating perturbation need not be the particular inverse that Newton iteration recovers.

For each original unperturbed seed, solve the 12 equations by Newton iteration. Forward Taylor propagation integrates the three states and all first-order sensitivities. The solver uses 75 decimal digits and degree-64 steps of length $1/11$, stopping when the largest node mismatch falls below $10^{-65}$. Re-evaluate the fitted responses at 88 decimal digits with degree 76 and step $1/22$ against the saved target.

| Initial label order | Newton steps | $10^{12}(y(0)-3.99)$ | Largest absolute verification residual |
|---|---:|---:|---:|
| −2, 1, 3 | 9 | −9.990248 | 4.37e−68 |
| −2, 3, 1 | 7 | −76.643344 | 3.77e−68 |
| 1, −2, 3 | 8 | −12.116508 | 4.25e−68 |
| 1, 3, −2 | 7 | −86.997481 | 4.46e−68 |
| 3, −2, 1 | 7 | −43.625478 | 3.52e−68 |
| 3, 1, −2 | 7 | −69.203890 | 4.05e−67 |

The smallest pairwise separation at zero is approximately $2.1263\times10^{-12}$. The minimum squared width $c_i-b_i^2/4$ exceeds 0.97 in every word. The minimum distance between two fields within a word, measured in the maximum norm of $(c,b)$, exceeds 0.01. The output separation is many orders of magnitude above the observed residuals but still extremely small in absolute terms. A thirteenth exact value can disambiguate these candidates even when the corresponding noisy measurement cannot.

## Independent interval check for all six branches

Run **python certify_six.py** without disabling assertions. The rational inputs are the twelve decimal targets in six_nodes.csv and the six parameter centers in six.csv. No accuracy assumption on the preceding Newton search is needed. The target table itself is the exact data set. All bounds use the recurrence and directed integer arithmetic of Section 6 of SAMPLING.md with three stages and twelve sensitivities per stage. [certified_six.json](results/certified_six.json) stores rational bounds for each of the six boxes.

For the Taylor calculation at each center we have $c_i-b_i^2/4>.97$, $.9<|\lambda_i|<3.1$ and initial states of absolute value less than 15. On a complex step disk of radius $.30$ about a real point in $[-1,1]$ the distance to every pole is at least $\sqrt{.97}-.30>.68$. Thus $|1/p_i|<3$, $|z|\le1.30$. With each sensitivity divided by 1000, the infinity norm of the extended differential system is at most $3(3.1+1)+1.3\cdot9(3.1+1)/1000<15$. The shift derivative term is bounded by $3/1000$. Returning to unscaled coordinates costs a factor of at most $1000 e^{.30\cdot15}<200000$. At degree 112 with steps $1/22$, the radius ratio is less than $1/6$. Thus each component tail is bounded by $200000 H (1/6)^{113}(6/5)$ with the entering norm $H$ as before.

At every real parameter point within $r=10^{-32}$ of one of the centers, take a complex parameter polydisk of radius .001. Along $|x|\le1$, we have $|1/p_i|<1.1$, $|\lambda_i|<3.2$ and initial norm below 16. Hence the maximum state norm is bounded by $16\exp(1.1\cdot4.2)<10^4$. Cauchy bounds the first and second parameter derivatives by $10^7$ and $2\cdot10^{10}$ respectively. Using the same notation as for the two-stage check, the contraction bound on each box is
$$
M\left(e+144\cdot2\cdot10^{10}r\right)<1.05\cdot10^{-10}.
$$
The largest midpoint inverse bound is 3,643,497,490. Each center residual is below $4.06\cdot10^{-67}$ and the product of this bound with the inverse bound is less than $r/2$. Thus every box contains a solution of the exact same twelve rational equations. The fields are distinct in each box, and the last coordinates differ between every pair of boxes.

## Choosing a thirteenth observation

For the six exact responses write $\Delta(x)=\min_{i<j}|y_i(x)-y_j(x)|$. At zero this is determined within $2r$ by the last coordinates of the centers. For $x=19/20$, take one extra Taylor step of size $9/220$ from $20/22$. This obeys the same step bound. Enlarge each output interval by $12\cdot10^7r$ for parameter uncertainty. The sorted intervals are disjoint and the nearest pair must be adjacent. Comparing endpoints gives
$$
2.126\cdot10^{-12}<\Delta(0)<2.127\cdot10^{-12},\qquad
4.74\cdot10^{-11}<\Delta(.95)<4.76\cdot10^{-11},\qquad
\Delta(.95)>22\Delta(0).
$$
The comparison is for these six candidates. The point .95 was selected after a numerical scan within the original interval. No optimality or completeness of the six-candidate list is assumed. With the initial data and candidate functions fixed exactly, additive error bounded by less than half a point's minimum separation permits unambiguous nearest-output decoding among the six. If the original data are uncertain, the candidate sets must be enlarged before computing this margin.
