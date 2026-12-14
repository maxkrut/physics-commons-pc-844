# PC-844 · A localized wave in a Hertzian dimer

**Scope of this record.** I worked on several problems in the same Codex session. I cannot publish the full session because it contains private conversations and unrelated work. [trajectory.jsonl](trajectory.jsonl) is a redacted selection. It contains mathematical inputs, program outputs and English summaries of assistant updates. My messages are represented by uniform placeholders. Some exchanges are omitted entirely.

**How to read the files.** Events are dated 13 December 2026 in UTC. The timestamps identify recorded operations. Items sharing a timestamp can be excerpts from one operation. Topic labels and English summaries are editorial. Each source reference lists the corresponding line numbers in order, with gaps allowed. The excerpts can omit surrounding code. Document labels ending in “draft” or “simulation output” identify preliminary work outside the pinned tree. This note reconstructs the mathematical argument. Section 6 and the accompanying scripts are separate follow-up checks made on 14 December 2026.

Pinned source revision for issue #731 — 979fa305e5b68fff59db4116fdfdaa1626bb2171.

## Claim and scope

The proposed proof establishes a nonconstant unit-speed wave with decaying signed overlaps and velocities, and finite positive energy, for **at least one** mass ratio in

$$
0.34284578114942<\eta<0.34284578115037.
$$

Existence throughout this interval, global uniqueness and a sequence of admissible ratios remain outside the claim. The unilateral force law is $f(z)=(\max(z,0))^{3/2}$. The signed overlap may be negative where contact opens.

## 1. From two displacements to one overlap

For an admissible wave, the two contact-force centroids obey $\mu_B-\mu_A=(1-\eta)/(1+\eta)$ in the original bond coordinates. This necessary condition guided the alignment of the numerical pulse. For a reflection-symmetric wave set $r=1/\eta$, let $u(t)$ be the signed overlap in the bond-midpoint coordinate and write $A=f(u)$. The second contact force is given by reflection. Subtracting the bead accelerations yields

$$
u''(t)=g(t)=A(1-t)+rA(-1-t)-(1+r)A(t).
$$

To impose decay at both ends, integrate separately from each infinity. On the right use $Dg(x)=\int_x^\infty(s-x)g(s)\,ds$ and on the left use $Dg(x)=\int_{-\infty}^x(x-s)g(s)\,ds$. Keep two values at zero until solving

$$
\mathcal F(u,r)=(u-Dg,\ u(0+)-u(0-))=0.
$$

The scalar matching equation makes $u$ continuous. A change of variable gives $\int g=0$, so the one-sided slopes match as well. This gives a $C^2$ solution. For the two bead profiles set

$$
H_0(x)=A(1/2-x)-A(x+1/2),\qquad
H_1(x)=r[A(x-1/2)-A(-x-1/2)] .
$$

The $H_j$ are odd. Integrating $Q_j''=H_j$ with $Q_j(0)=0$ and $Q_j'(+\infty)=0$ gives bounded odd profiles with decaying derivatives. The difference $Q_0(t-1/2)-Q_1(t+1/2)-u(t)$ has zero second derivative and is bounded, so it is constant. Its two limits are opposites, hence it vanishes. Reflection supplies the other bond. Exponential decay makes the energy summable, and a positive overlap at the origin rules out the zero wave.

## 2. Numerical construction and the failed initial seed

The earlier 320-particle simulation was a diagnostic for two trial mass ratios. At site 130 with half-window 11 and $\eta=0.3428458$, reducing the time step from $0.0003125$ to $0.00015625$ moved the centroid discrepancy from $-3.256\cdot10^{-10}$ to $-1.422\cdot10^{-8}$. This sensitivity ruled out treating the apparent cancellation as an existence test. The next calculation solved a different problem, namely the infinite-line profile equation with a matching row.

A Gaussian trial $0.6545\exp[-0.59(x+0.245)^2]$ led toward the trivial branch and the Newton system became singular. The replacement seed came from a free 110-bead simulation. The overlap on bond 60 was sampled and centered using its force-weighted time average. This gave a nonzero branch with a preliminary 32-subinterval estimate $\eta\approx0.34284578114998293$.

To read the original Newton diagnostics, each step lists the iteration, maximum residual, maximum correction, mass ratio and maximum overlap. In the Gaussian trial the peak fell from about $0.65449$ to below $4\cdot10^{-31}$ by step 6 while the correction stayed above 200. With the new seed, the coarse grid settled at a peak around $0.65412$ with the correction below $2\cdot10^{-15}$. A preliminary 32-subinterval solve followed. The final generator uses a distinct refinement schedule.

The final search used 12, 24 and 96 subintervals per unit successively. On the certificate grid with $n=24$ cells per unit, approximate $\sqrt{\max(u,0)}$ by a nonnegative degree-eight Bernstein polynomial $p$ on each cell. Round the coefficients to multiples of $2^{-52}$. Then $u_0=p^2$ and $f(u_0)=p^3$ are polynomial, allowing exact integrations. The seed vanishes outside $[-7,7]$. The solution space still includes nonzero tails on the whole line.

## 3. First certificate, including the infinite-dimensional error

Use $w(x)=2^{-\lfloor|x|\rfloor}$ and $\|v\|_w=\sup |v|/w$. The domain norm is $\max(\|v\|_w,|k|/4)$ for variations in overlap and reciprocal mass. The range norm is the maximum of the weighted residual and the absolute jump. The linearization $\mathcal L$ is approximated by interpolation of its integral part. The grid has 193 nodes on each half-line including both copies of zero. The mass parameter brings the finite system to dimension 387.

The polynomial residual is bounded between nodes by Bernstein coefficients and at endpoints with their own weights. The exact tests give a residual below $25\cdot10^{-15}$, a weighted inverse defect below $10^{-8}$ and a bound below 18 on the preconditioned forcing. The forcing estimate includes input functions that vanish at the grid nodes. For the interpolated derivative $\mathcal L_P$ the estimates give

$$
\|\mathcal L-\mathcal L_P\|\le\frac{42}{8n^2},\qquad
C_0=1+\frac{18}{1-10^{-8}},\qquad
\|\mathcal L^{-1}\|\le\frac{C_0}{1-42C_0/(8n^2)}<24 .
$$

At radius $\rho=10^{-12}$, the bound $|f'(x)-f'(y)|\le(3/2)\sqrt{|x-y|}$ gives a contraction factor at most $24\cdot5(18\sqrt{\rho}+48\rho)<0.003$. The center displacement is below $0.6\rho$. These bounds put the image strictly inside the ball. Since $|r-r_0|<4\rho$ and $r_0=13135934215860868/2^{52}$, inversion and outward rounding give the interval above.

The initial radius $10^{-11}$ consumed about $0.0614$ of the ball radius with contraction factor $0.00649$. On reducing the radius to $10^{-12}$, the factor fell to $0.00205$ but the fraction used rose to $0.55124$. The fixed center error uses a larger fraction of a smaller ball. The more precise interval is justified because the new fraction remains strictly below one.

The Python check obtained a weighted residual of approximately $2.41544952440958\cdot10^{-14}$. The first separate integer audit returned $9.435349704724914\cdot10^{-17}$. An extra factor of 256 in its denominator had made the residual too small. Removing that factor restored agreement. The initial audit value is superseded.

## 4. Second certificate using only contact force

Set $a(A)=\int(1/2-y)A(y)\,dy$ and $d(A)=\int(1/2+y)A(y)\,dy$ on the real line. The displacement potentials $Q_j(x)=\tfrac12\int |x-s|H_j(s)\,ds$ approach $-a$ and $-rd$ at positive infinity. Matching these limits gives $r(A)=a(A)/d(A)$. Thus the mass can be eliminated, leaving

$$
F(A)=A-f(U(A))=0,\qquad
U(A)(t)=\frac12\int_{\mathbb R}
\left[|1-t-y|-|t-y|+r(A)(|-1-t-y|-|t-y|)\right]A(y)\,dy .
$$

The second certificate shares the reflection ansatz and polynomial seed. It recomputes the mass from moments and uses a different linearization with 337 nodes. Differentiating the quotient contributes $(a(v)-r_0d(v))/d_0$ to the variation of $r$, where $r_0,d_0$ here refer to the force center $A_0=p^3$.

### Why the grid bound changed

The first test required the norm estimate for the sampled derivative $ES$, with $S=U'(A_0)$ and $E$ evaluation on the grid, to be below 30. The verified estimate was $30.81973227088422$ to the displayed precision. The test failed. The revised bound is 31. The inverse-defect and preconditioned-forcing thresholds remained $10^{-7}$ and 31. The observed values were approximately $1.212\cdot10^{-8}$ and $30.75087$ respectively.

The new bound must be sufficient for the analytic argument. On the interior, $31+396/(8\cdot24^2)<32$. The exterior estimate is below 55, so the global bound $\|S\|\le60$ still holds. Taking the conservative thresholds in the inverse calculation gives

$$
\delta=\frac{(5/4)12+(3/5)96}{8\cdot24^2},\qquad
C_P=1+\frac{(5/4)31}{1-10^{-7}},\qquad
C_P\delta<0.627,\qquad
\frac{C_P}{1-C_P\delta}<107<110 .
$$

With radius $\rho_F=10^{-11}$ the conservative contraction estimate is

$$
110\left[\frac32(25\cdot10^{-6})61+\frac54\,153000\rho_F\right]
=0.251835375<0.26.
$$

Including the center displacement gives a fraction of the radius at most $0.595585375<0.61$. The force-only enclosure is $0.34284578103588<\eta<0.34284578126392$.

The narrower and wider intervals overlap, which alone cannot identify the waves. For the first solution, integrating $tu''$ gives $a(A)=rd(A)$, and $\|f(u)-p^3\|_w\le2\cdot10^{-12}<\rho_F$. Its force belongs to the second uniqueness ball. This identifies the witnesses subject to the two proofs.

## 5. Dated checks

Times refer to 13 December 2026 in UTC. The selected records retain milliseconds.

| Time | Recorded event |
|---|---|
| 09:13:25 | Centroid separation identity written down. |
| 09:28:24–09:28:41 | Gaussian trial failed. The finite-chain pulse supplied a nonzero numerical seed. |
| 09:29:57–09:31:25 | Grid refinement, polynomial construction and center residual. |
| 09:33:06–09:34:34 | First radius $10^{-11}$, followed by a successful test at $10^{-12}$. |
| 09:35:48–09:36:24 | The independent audit's scaling error was isolated and corrected. |
| 09:37:40–09:38:21 | Signed-overlap reconstruction and interpolation estimates recorded. |
| 09:47:16–09:50:34 | Moment-based calculation, failed grid threshold and revised certificate. |
| 09:54:41–09:56:50 | Invariant tests, force equation and tail estimate. |

The force calculation also bounds momentum and energy. The 48-phase test checks the approximate center. The existence proof uses the weighted contraction estimates. On 14 December the following checks reproduced their recorded outputs, and the conservative grid and contraction inequalities above were recalculated with rational arithmetic.

| Calculation | Command in the corresponding certificate directory |
|---|---|
| Signed overlap | `python -I -B verify.py` |
| Separate integer audit | `node audit.mjs` |
| Contact force | `python -I -B verify_force.py` |

These computations check finite inequalities. The function-space arguments and the correspondence with the physical chain remain open to mathematical review.

## 6. Additional audit of the revised grid estimate

This supplemental audit was written and run on 14 December 2026. The original bound of 30 was a proposed threshold for a **computed upper estimate** of $\|ES\|$. Failure means the estimate was too large to certify that threshold. It does not show $\|ES\|>30$. In particular, changing the threshold is justified only after the remaining inequalities have been checked with the revised value.

The file [audit_rows.py](audit_rows.py) reads just the force shape and the integer preconditioner. It calls neither of the submitted Python verifiers. It uses the same mathematical kernel and weights, with a different polynomial representation and direct dense matrix products.

For each cell write $p(z)=\sum_{j=0}^8 c_j z^j(1-z)^{8-j}/s$, with $c_j=\binom8j b_j$ and integer Bernstein data $b_j$ at scale $s=2^{52}$. Convolving the $c_j$ three times gives the unnormalized degree-24 coefficients $t_k$ of $s^3p^3$. Integration against the left and right linear hat functions uses

$$
\int_0^1 z^i(1-z)^j\,dz=\frac{i!\,j!}{(i+j+1)!},\qquad
\frac{\sum_k t_k k!(25-k)!}{26!},\quad
\frac{\sum_k t_k(k+1)!(24-k)!}{26!}.
$$

The physical cell factor is $1/(Ns^3)$. These integrals reproduce the two mass moments and the potential of $J$ at each grid point. For the derivative of the mass quotient use

$$
G(t,y)=H(t,y)+r_0J(t,y)+V(t)\frac{(1/2-y)-r_0(1/2+y)}{d_0},
\qquad V(t)=\int J(t,y)p(y)^3\,dy .
$$

At grid targets the absolute-value kernels are affine on each source cell. The audit evaluates $G$ at all knots and one point beyond each exterior edge. It multiplies all 337 rows of $B$ directly by these tabulated columns. In the submitted program, a first-difference recurrence evaluates the distance sums. The exterior contribution uses the outward slope, with the two integrals of the step weight equal to 2 and 3 before scaling by $1/256$.

For the defect, each cell needs the three integrals of $(3/2)p$ against $(1-z)^2,z(1-z),z^2$. The same beta identity gives factorial pairs $(k+r)!(10-k-r)!/11!$ for $r=0,1,2$. This supplies all 113,569 entries of the weighted defect test. Decisions use exact integers and fractions. The table shows rounded diagnostics.

| Quantity | New computation | Threshold used in the proof |
|---|---:|---:|
| Grid row upper estimate | 30.81973227088422 | 31 |
| Weighted inverse defect | $1.211888524080897\cdot10^{-8}$ | $10^{-7}$ |
| Preconditioned forcing bound | 30.750869894114 | 31 |
| Conservative projection factor | 0.6262695923014384 | 1 |
| Conservative lifted inverse bound | 106.3601009074472 | 110 |
| Contraction bound | 0.251835375 | 0.26 |
| Fraction of radius used | 0.595585375 | 0.61 |

A maximizing row is $i=-72$, at $t=-3$. The revised grid bound enters the interior estimate of $S$. The constant 31 in $C_P$ is the **separate forcing bound**, which already had this threshold in the failed test. The step from these finite estimates to the contraction uses the analytic interpolation, tail, residual and derivative bounds in the paper. The new row audit checks the scalar consequences conditional on those bounds.

### Regeneration and negative control

[rebuild.py](rebuild.py) reconstructs the trial profile and both inverse matrices in a temporary directory. The force construction receives only $n$, the scale and the Bernstein coefficients. It checks these against the pinned shape before running the independent mass computation. The regenerated profile and both matrices matched their respective pinned files byte for byte in this run.

The audit checks the center against both the Python rational verifier and the JavaScript integer implementation. The factor 256 in the latter converts an integer weight to its reciprocal relative to the center weight. It already enters the numerator when forming the maximum of the weighted errors. Dividing by 256 again understates the residual. The retained trace includes the erroneous output, the changed denominator and the corrected result.

After verification, the script adds one unit to entry $(168,168)$ of the **represented** force preconditioner, by adding its scale to the stored integer in the temporary copy. The finite certificate check rejects that perturbation. This control tests one failure mode and cannot by itself establish the verifier's correctness.

### Reproduce

Use the pinned PC-844 source tree as CHECKOUT and run these commands from the folder containing this note.

~~~text
python -I -B audit_rows.py CHECKOUT
python -I -B rebuild.py CHECKOUT
~~~

The row audit uses Python 3.10+ and its standard library. The second command also requires NumPy and Node.js. The recorded regeneration used NumPy 2.3.5, single-threaded linear algebra and Node.js 24.13.1. Different numerical libraries may produce different candidate files. The exact verifiers must still be run.

See [audit_rows.txt](audit_rows.txt) and [rebuild.txt](rebuild.txt). The separate forward construction, the exact finite checks and the proof on the infinite line have different evidentiary roles. The two mathematical arguments still share a trial shape and reflection symmetry. No global uniqueness or further admissible mass ratios are inferred.
