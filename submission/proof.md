# A localized unilateral Hertzian dimer wave at a certified mass ratio

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

Proposed computer-assisted proof for [Physics Commons PC-844, proposed by Walter Lehn](https://github.com/OpenRSI-Foundation/physics-commons/issues/88). A mathematical argument with a finite certificate, prepared for independent review.

## Claim and scope

For **some** mass ratio in the open interval
$$
0.34284578114942<\eta<0.34284578115037
$$
there is a nonconstant unit-speed pair of $C^2$ profiles with the vanishing overlaps, vanishing velocities and finite positive energy required in the question. The assertion is existential. The endpoints are exact decimals. There is no assertion of existence at either endpoint, for every mass in the interval, or for a sequence of ratios.

The method solves for a single signed overlap and the reciprocal mass simultaneously. A reflection relates the two types of contact. The two integrations used to recover the overlap are performed separately towards each infinity. The mass enforces matching at zero. Only the **center of the validation ball** has compact support. The contraction is on a space of functions defined on the whole line.

The proof below uses the finite inequalities in §4. They can be checked with [verify.py](../verify.py) on [profile.json](../profile.json) and [inverse.json](../inverse.json). A [second implementation](../audit.mjs) uses integer polynomial expansions. No simulation accuracy, floating-point inverse, nondegeneracy conjecture or unverified limiting discretization is assumed.

## 1. Reduction and reconstruction

Let $r=1/\eta$ and $f(a)=(a_+)^{3/2}$. Seek a signed function $u$ of the bond midpoint $t$ with $A=f(u)$. We require
$$
g(u,r)(t)= A(1-t)+r A(-1-t)-(1+r)A(t),\qquad u''=g(u,r). \tag{1}
$$
Introduce the outward integrations
$$
(Dg)(x)=
\begin{cases}
\int_x^\infty (s-x)g(s)\,ds & x\ge0 \text{ on the right copy},\\
\int_{-\infty}^x (x-s)g(s)\,ds & x\le0 \text{ on the left copy}.
\end{cases}
$$
Set $Ju=u(0+)-u(0-)$. Solve
$$
\mathcal F(u,r)=(u-Dg(u,r),Ju)=(0,0). \tag{2}
$$

The functions we use decay exponentially and are continuous separately on the two closed half-lines. Individual values at a duplicated point may be chosen either way inside an integral. At a zero of (2) we have continuity by $Ju=0$. Also $\int_{\mathbb R}g=0$ by change of variable in (1). Thus the left derivative $\int_{-\infty}^0 g$ equals the right derivative $-\int_0^\infty g$. Since $g$ is now continuous, $u$ is $C^2$ and satisfies (1) everywhere.

To see sufficiency, put
$$
H_0(x)=A(1/2-x)-A(x+1/2),\qquad
H_1(x)=r[A(x-1/2)-A(-x-1/2)].
$$
Both are odd, continuous and exponentially decaying. Set
$$
Q_j'(x)=-\int_x^\infty H_j(s)\,ds,\qquad
Q_j(x)=\int_0^x Q_j'(s)\,ds .
$$
The derivatives are even and decay exponentially at both ends since $\int H_j=0$. Hence $Q_j$ are odd, bounded and $C^2$. Direct subtraction gives
$$
[Q_0(t-1/2)-Q_1(t+1/2)]''=g(u,r)(t).
$$
The bracket minus $u$ is bounded affine, hence constant. Its limits at the two ends are negatives of one another by oddness of the profiles and decay of $u$. The constant therefore vanishes. Reflection gives the second overlap as well.
$$
 Q_0(x)-Q_1(x+1)=u(x+1/2),\qquad
 Q_1(x)-Q_0(x+1)=u(-x-1/2).
$$
Substituting these identities into the two equations of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/88) gives exactly $Q_j''=H_j$ with masses $1,1/r$, including the two incoming contacts. The positive part is retained throughout. Positivity of every signed difference is unnecessary.

Both velocity squares and contact energies are summable on the lattice at fixed time by exponential decay. Total energy is constant: integrate the ordinary local energy balance on each finite segment, then send the endpoints to infinity. The boundary powers, products of a velocity and a contact force, vanish uniformly on bounded time intervals. A solution with $u(0)>0$ has positive energy since a bond midpoint passes through zero at some time. Thus (2), $r>1$ and $u(0)>0$ suffice.

## 2. Norms and approximate solution

Use $w(x)=2^{-\lfloor|x|\rfloor}$. Let $X$ be the Banach space of functions continuous separately on both closed half-lines with $\|a\|_w=\sup |a(x)|/w(x)<\infty$. Completeness follows by uniform convergence on compact subsets and passage of the weighted bounds to the limit. Use domain norm $\|(v,k)\|_d=\max(\|v\|_w,|k|/4)$ and range norm $\|(a,b)\|_e=\max(\|a\|_w,|b|)$. The integration operator also takes bounded piecewise continuous weighted inputs. We will use
$$
 w(\pm1-x)\le2w(x),\qquad
 \|Dg\|_w\le\frac{2}{(\log2)^2}\|g\|_w<5\|g\|_w .
$$
Indeed along each outward ray the weight ratio at distance $z\ge0$ is at most $2\cdot 2^{-z}$. The scalar function $f$ is $C^1$, with $f'(a)=\tfrac32\sqrt{a_+}$ and $|f'(a)-f'(b)|\le\tfrac32\sqrt{|a-b|}$. These bounds justify the Fréchet derivatives of (2) by pointwise Taylor estimates in the weighted norm, even at zero.

The center is $(u_0,r_0)$ with
$$
 u_0=p^2,\qquad
 r_0=13135934215860868/2^{52},\qquad 2<r_0<3.
$$
On each half-line use outward coordinate $z=|x|$, spacing $1/n=1/24$, and $m=8n=192$ cells. In cell $i$ the first JSON file gives the nine Bernstein coefficients of $p$ of degree 8 on $nz-i\in[0,1]$, as integers divided by $2^{52}$. Side 0 is right and side 1 is left. The two values at zero are independent. The verifier checks matching coefficients at adjacent endpoints on each side, $0\le p\le1$, $p^2\le2w$, $p(0+)>1/2$, and identically zero coefficients from $z=7$ onwards. Extend by zero after the last cell. Positivity of the Bernstein basis and its partition of unity justify the coefficient bounds, using continuity and the next cell at weight jumps.

The central force $f(u_0)=p^3$ is polynomial on each cell. The certificate gives
$$
 \|\mathcal F(u_0,r_0)\|_e<25\cdot10^{-15}. \tag{3}
$$
For an explicit check, reflect and shift each polynomial as in (1), reversing Bernstein coefficients when the coordinate reverses. Integrate twice from $z=8$ inward, starting with value and slope zero. Both integrals are exact because (1) at the center is zero beyond 8. For one antiderivative of coefficients $a_j$ of degree $d$, the new coefficients satisfy $b_j=b_{j+1}-a_j/(n(d+1))$ given the right endpoint. Compare the resulting degree-26 polynomial with $p^2$ elevated to degree 26. The largest absolute coefficient bounds the absolute residual throughout a cell. Use the cell weight and also check the right endpoint with its own weight. Include $|Ju_0|$ in (3).

## 3. Lifting a finite inverse to the whole function space

Write $b_0=\tfrac32p$ and define
$$
 K v=D\big[(b_0v)(1-\cdot)+r_0(b_0v)(-1-\cdot)-(1+r_0)b_0v\big],\qquad
 V=D[p^3(-1-\cdot)-p^3].
$$
Then $\mathcal L=\mathcal F'(u_0,r_0)$ sends $(v,k)$ to $(v-Kv-kV,Jv)$. The functions $Kv,V$ vanish for $|x|\ge8$ even when $v$ is nonzero arbitrarily far away.

Let $E$ evaluate at the $m+1$ outward grid nodes on each half-line including both copies of zero. Let $I$ linearly interpolate each list, tapering to zero over one extra cell after 8 if its last entry is nonzero. The grid norm is the maximum absolute value divided by each node's weight. Both $E$ and $I$ have norm at most one since $w$ is constant on a cell up to its right endpoint, whose weight is no larger. Put $P=IE$. For unit domain data, on each open grid cell we have
$$
 |(Kv)''|\le \tfrac32(2+2r_0+1+r_0)w\le18w,\qquad
 |(kV)''|\le4(4+2)w=24w .
$$
Here $p^3\le p^2\le2w$. Possible jumps of the sources from the two copies of zero occur only at grid nodes. The linear interpolation error bound for a bounded second derivative is the squared cell width times its supremum divided by 8. This follows by comparison with the two parabolas vanishing at the endpoints. Hence for $\mathcal L_P(v,k)=(v-P(Kv+kV),Jv)$,
$$
 \|\mathcal L-\mathcal L_P\|_{d\to e}\le 42/(8n^2). \tag{4}
$$

To solve $\mathcal L_P(v,k)=(a,b)$ write $v=a+Ic$. The equivalent finite system is
$$
 M\binom{c}{k}=\binom{EKa}{b-Ja},\qquad
 M=\begin{pmatrix}\mathrm{Id}-EKI&-EV\\ JI&0\end{pmatrix}. \tag{5}
$$
Indeed $c=E(Kv+kV)$ for any solution, and substitution proves the converse. There are 386 grid entries and one parameter. Use norm $*$ on these 387 entries with weights $w_i=w(x_i)$ at nodes and $w_*=4$ on the parameter. Write $B$ for the supplied rational inverse candidate. The two finite checks described in §4 give
$$
 \|\mathrm{Id}-BM\|_*<10^{-8},\qquad
 \sup_{\|(a,b)\|_e\le1}\left\|B\binom{EKa}{b-Ja}\right\|_*<18 . \tag{6}
$$
The second bound takes account of **arbitrary** input functions $a$, including those vanishing at every grid node. In particular we do not approximate $a$ by its nodal interpolant.

By (6) the square matrix $M$ is invertible, and (5) gives
$$
 \|\mathcal L_P^{-1}\|_{e\to d}\le C_0=1+18/(1-10^{-8})<19.1 .
$$
By the Neumann series and (4),
$$
 \|\mathcal L^{-1}\|_{e\to d}\le C_0/(1-42C_0/(8n^2))<24 . \tag{7}
$$
The bound controls the full infinite-dimensional derivative. In particular, tails of the eventual solution have not been set to zero.

## 4. Explicit finite inequalities

The following specifies (6) without reference to how the numerical approximation was obtained. In [inverse.json](../inverse.json) each row of $B$ is given by signed integers divided by the recorded positive scale. Node order is $0+,1/n,\ldots,8,0-,-1/n,\ldots,-8$, then the scalar. Let
$$
 L_i(s)=[\sigma_i(s-x_i)]_+,\quad \sigma_i=+1\text{ on right nodes},\quad \sigma_i=-1\text{ on left nodes}.
$$
For each row $\ell$ of $B$, including the parameter row, set
$$
 H(s)=\sum_{i\text{ node}} B_{\ell i}L_i(s),\quad
 R(y)=H(1-y)+r_0 H(-1-y)-(1+r_0)H(y),\quad
 W(y)=H(-1-y)-H(y).
$$
A change of variables in the reflected terms of the integrals yields
$$
 \sum_i B_{\ell i}(EKa)_i=\int R(y)b_0(y)a(y)\,dy,\qquad
 \sum_i B_{\ell i}(EV)_i=\int W(y)p(y)^3\,dy
$$
where the sums range over nodes. All integrals have compactly supported integrands. If $\phi_j$ are the interpolating hats and $j_j$ the entries of the jump row $JI$, the entries of $\mathrm{Id}-BM$ are therefore
$$
 d_{\ell j}=\delta_{\ell j}-B_{\ell j}-B_{\ell *}j_j+
            \int R b_0\phi_j,\qquad
 d_{\ell *}=\delta_{\ell *}+\int W p^3 .
$$
For each row compute
$$
 \frac{\sum_{j\text{ node}}|d_{\ell j}|w_j+4|d_{\ell *}|}{w_\ell}.
$$
The maximum is the first quantity in (6). For the second use $|b-Ja|\le3$. On cell $[i/n,(i+1)/n]$ in either outward coordinate, let $R_0,R_1$ be the two endpoint values and $\xi=n|y|-i$. The integrand has
$|R|\le(1-\xi)|R_0|+\xi|R_1|$
because $R$ is affine on the cell. The row estimate for the second check is
$$
 \frac{3|B_{\ell *}|+\sum_{\rm cells}
 w_{\rm left}\int_{\rm cell} b_0(y)\big[(1-\xi)|R_0|+\xi|R_1|\big]\,dy}{w_\ell}.
$$
Here $w_{\rm left}$ is the weight at the smaller **outward** coordinate. All cell integrals use positive length measure.

For auditability, the Python verifier uses the following polynomial moments. With Bernstein coefficients $p_j$ of degree $k=8$, the three integrals of $p$ against $(1-\xi)^2,\xi(1-\xi),\xi^2$ on the unit cell use the respective numerators
$$
 \sum_j p_j(k+1-j)(k+2-j),\quad
 \sum_j p_j(j+1)(k+1-j),\quad
 \sum_j p_j(j+1)(j+2)
$$
over $(k+1)(k+2)(k+3)$. Include the factor $3/(2n)$ for $b_0$ and cell length. For $p^3$, cube the coefficient sequence $\binom{k}{j}p_j$ by convolution. Each new entry $c_j$ represents $c_j\xi^j(1-\xi)^{3k-j}$. Multiplication by $1-\xi$ or $\xi$ and integration gives the factors $j!(3k+1-j)!/(3k+2)!$ or $(j+1)!(3k-j)!/(3k+2)!$, respectively, before dividing by $n$.

The maxima in the two row tests are approximately $5.89323\cdot10^{-9}$ and $17.83361$. The checks against the rational thresholds in (6) use integers. The [JavaScript audit](../audit.mjs) instead expands powers of $\xi$, integrates monomials, and evaluates the hinge sums directly.

## 5. Contraction and mass interval

Take $\rho=10^{-12}$ and the closed domain ball of this radius about $z_0=(u_0,r_0)$. At any $z=(u,r)$ in the ball, $|u-u_0|\le\rho w$, $|r-r_0|\le4\rho$, $|f'(u)|\le2$ and $|f'(u)-f'(u_0)|\le\tfrac32\sqrt\rho$. We bound the change of derivative on any direction $(v,k)$ of domain norm at most one.

* At fixed $r_0$, the three terms with changed $f'$ are bounded together by $18\sqrt\rho\,w$ using the weight shifts as in §3.
* The change $r-r_0$ multiplying the difference of the reflected and unreflected $f'(u)v$ terms costs at most $4\rho\cdot2(2+1)w$.
* For the column of $k$, use $|f(u)-f(u_0)|\le2\rho w$. This contributes at most $4\cdot 2\rho(2+1)w$.

The jump row is unchanged. Applying $D$ gives
$$
 \|\mathcal F'(z)-\mathcal L\|_{d\to e}\le 5(18\sqrt\rho+48\rho).
$$
The map $\mathcal N(z)=z-\mathcal L^{-1}\mathcal F(z)$ has Lipschitz constant at most
$$
 \theta=24\cdot5(18\sqrt\rho+48\rho)<0.003 .
$$
By (3) and (7), the displacement at the center is less than $24\cdot25\cdot10^{-15}=0.6\rho$. Thus the entire ball is mapped strictly inside itself. The contraction mapping theorem gives a zero of (2) in this ball. In particular $u(0)>1/4-\rho>0$, $r>1$ and
$$
 \frac1{r_0+4\rho}<\eta=\frac1r<\frac1{r_0-4\rho}.
$$
Outward rounding gives the stated interval. Section 1 constructs the required genuine infinite-chain wave. Local uniqueness inside this particular normalized ball gives no global uniqueness assertion.

## 6. Reproduction and context

Run the following from the directory above this proof. The first command suffices for the numerical part of the certificate. The second is a separate arithmetic audit of the same analytic argument.

~~~sh
python -I -B verify.py
node audit.mjs
~~~

Both implementations use exact comparisons. The decimal diagnostics are for display. See [check output](../check_output.txt), [audit output](../audit_output.txt) and [log](../log.md). The approximation and inverse generators are optional. Their outputs are treated as untrusted inputs by the checks.

The original question and the numerical lead are [Walter Lehn's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/88) and [its follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/88#issuecomment-7387094217). Context includes [Jayaprakash, Starosvetsky and Vakakis](https://doi.org/10.1103/PhysRevE.83.036606), [Deng, Lustri and Porter](https://arxiv.org/abs/2102.07322) and [work on generalized Hertzian chains](https://arxiv.org/abs/1105.3364). No numerical observation from those sources is needed as a lemma. OpenAI Codex (GPT-6) assisted in derivation, writing and computation. This is a proposed proof for review, with human verification needed for the analytic steps and their correspondence to the supplied code.
